// partition_baseline.cpp — 传统“注释 → 拆分 CDS/IGS → 逐区双段仿射 Gotoh 全局比对 → 拼接”基线工具
// 零外部依赖 C++20，输出与 wga3 完全同口径的标准 PAF（含 =/X/I/D cg:Z:）及可选 UCSC MAF，供留出集同口径对拍。
//
// 编译：g++ -O2 -Wall -Wextra -Werror -std=c++20 -o partition_baseline partition_baseline.cpp
// 用法：./partition_baseline [--match 2 --mismatch 2 --gap-open 8 --gap-ext 2 --gap-open2 24 --gap-ext2 1 --band 512 --maf out.maf] ref.fa qry.fa regions.tsv
//
// regions.tsv 每行 6 列（支持 # 注释）：
//   kind  rStart  rEnd  qStartFwd  qEndFwd  strand(+|-)
// 注：若查询环状平移导致某分区在 query 上跨越原点，qEndFwd 可大于 Lq（程序自动按模 Lq 连续取序列，输出合法 [0, Lq) 片段）。

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include <sys/resource.h>

static constexpr int32_t NEG_INF = -1000000000;

struct Params {
    int32_t match = 3;
    int32_t mismatch = 4;
    int32_t o1 = 18;
    int32_t e1 = 3;
    int32_t o2 = 42;
    int32_t e2 = 1;
    int32_t band = 512;
    const char* mafOut = nullptr;
};

struct Region {
    std::string kind;
    int64_t rStart = 0, rEnd = 0;
    int64_t qStart = 0, qEnd = 0; // query 正链坐标（允许 qEnd > Lq 表示跨原点）
    char strand = '+';
};

struct CigarOp { char op; uint32_t len; };

static inline void pushCigar(std::vector<CigarOp>& ops, char op, uint32_t len = 1) {
    if (!ops.empty() && ops.back().op == op) ops.back().len += len;
    else ops.push_back({op, len});
}

static inline char compBase(char c) {
    switch (c) {
        case 'A': case 'a': return 'T';
        case 'T': case 't': return 'A';
        case 'C': case 'c': return 'G';
        case 'G': case 'g': return 'C';
        default: return 'N';
    }
}

static std::string revComp(const std::string& s) {
    std::string out(s.size(), 'N');
    for (size_t i = 0; i < s.size(); ++i) out[i] = compBase(s[s.size() - 1 - i]);
    return out;
}

static inline int8_t encBase(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return -1;
    }
}

static bool readSingleFasta(const char* path, std::string& name, std::string& seq) {
    std::ifstream in(path);
    if (!in) return false;
    std::string line;
    name.clear(); seq.clear();
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        if (line[0] == '>') {
            if (!name.empty()) break;
            std::istringstream iss(line.substr(1));
            iss >> name;
        } else {
            seq.append(line);
        }
    }
    return !name.empty() && !seq.empty();
}

static double peakRssMB() {
    if (FILE* f = fopen("/proc/self/status", "r")) {
        char buf[256];
        while (fgets(buf, sizeof buf, f)) {
            unsigned long kb = 0;
            if (sscanf(buf, "VmHWM: %lu kB", &kb) == 1) {
                fclose(f);
                return (double)kb / 1024.0;
            }
        }
        fclose(f);
    }
    struct rusage ru{};
    getrusage(RUSAGE_SELF, &ru);
    return (double)ru.ru_maxrss / 1024.0;
}

// 带状双段仿射 Gotoh 全局比对（ksw2 罚分 min(O1+k*E1, O2+k*E2)）
// 带中心沿主对角线比例 j_center = i * n / m，半宽 W >= |m - n| + band
struct GlobalAln {
    int32_t score = 0;
    int32_t matches = 0;
    int32_t alen = 0;
    std::vector<CigarOp> cigar;
};

static GlobalAln alignGlobalTwoPiece(const std::string& aStr, const std::string& bStr, const Params& p) {
    const int32_t m = (int32_t)aStr.size();
    const int32_t n = (int32_t)bStr.size();
    GlobalAln res;
    if (m == 0 && n == 0) return res;
    if (m == 0) {
        pushCigar(res.cigar, 'I', (uint32_t)n);
        res.alen = n;
        res.score = -std::min(p.o1 + n * p.e1, p.o2 + n * p.e2);
        return res;
    }
    if (n == 0) {
        pushCigar(res.cigar, 'D', (uint32_t)m);
        res.alen = m;
        res.score = -std::min(p.o1 + m * p.e1, p.o2 + m * p.e2);
        return res;
    }

    std::vector<int8_t> a((size_t)m), b((size_t)n);
    for (int32_t i = 0; i < m; ++i) a[(size_t)i] = encBase(aStr[(size_t)i]);
    for (int32_t j = 0; j < n; ++j) b[(size_t)j] = encBase(bStr[(size_t)j]);

    const int32_t W = std::min<int32_t>(std::max(m, n), std::abs(m - n) + p.band);
    const int32_t stride = 2 * W + 1;
    // 每行存储 j in [jLo(i), jHi(i)]，offset = j - jLo(i)
    std::vector<int32_t> jLo((size_t)(m + 1)), jHi((size_t)(m + 1));
    for (int32_t i = 0; i <= m; ++i) {
        const int32_t jc = (int32_t)((int64_t)i * n / m);
        jLo[(size_t)i] = std::max<int32_t>(0, jc - W);
        jHi[(size_t)i] = std::min<int32_t>(n, jc + W);
    }

    // 回溯字节：bits 0..2 = H 来源 (0:diag, 1:E1, 2:F1, 3:E2, 4:F2)
    // bit 3 = E1 ext (1) vs open (0)
    // bit 4 = F1 ext (1) vs open (0)
    // bit 5 = E2 ext (1) vs open (0)
    // bit 6 = F2 ext (1) vs open (0)
    std::vector<uint8_t> tb((size_t)(m + 1) * (size_t)stride, 0);

    std::vector<int32_t> prevH((size_t)stride, NEG_INF), curH((size_t)stride, NEG_INF);
    std::vector<int32_t> prevF1((size_t)stride, NEG_INF), curF1((size_t)stride, NEG_INF);
    std::vector<int32_t> prevF2((size_t)stride, NEG_INF), curF2((size_t)stride, NEG_INF);

    const int32_t q1 = p.o1 + p.e1;
    const int32_t q2 = p.o2 + p.e2;

    // 初始化第 0 行（纯插入）
    for (int32_t j = jLo[0]; j <= jHi[0]; ++j) {
        const int32_t off = j - jLo[0];
        if (j == 0) {
            curH[(size_t)off] = 0;
        } else {
            const int32_t c1 = -(p.o1 + j * p.e1);
            const int32_t c2 = -(p.o2 + j * p.e2);
            if (c1 >= c2) {
                curH[(size_t)off] = c1;
                tb[(size_t)off] = (uint8_t)(1 | ((j > 1 ? 1 : 0) << 3));
            } else {
                curH[(size_t)off] = c2;
                tb[(size_t)off] = (uint8_t)(3 | ((j > 1 ? 1 : 0) << 5));
            }
        }
    }

    for (int32_t i = 1; i <= m; ++i) {
        prevH.swap(curH);
        prevF1.swap(curF1);
        prevF2.swap(curF2);
        std::fill(curH.begin(), curH.end(), NEG_INF);
        std::fill(curF1.begin(), curF1.end(), NEG_INF);
        std::fill(curF2.begin(), curF2.end(), NEG_INF);

        const int32_t lo = jLo[(size_t)i], hi = jHi[(size_t)i];
        const int32_t plo = jLo[(size_t)(i - 1)], phi = jHi[(size_t)(i - 1)];
        uint8_t* tbRow = tb.data() + (size_t)i * (size_t)stride;

        int32_t curE1 = NEG_INF, curE2 = NEG_INF;
        const int8_t ai = a[(size_t)(i - 1)];

        for (int32_t j = lo; j <= hi; ++j) {
            const int32_t off = j - lo;
            uint8_t code = 0;

            // F1, F2 (Deletion: consumes a[i-1], comes from row i-1, col j)
            int32_t f1 = NEG_INF, f2 = NEG_INF;
            if (j >= plo && j <= phi) {
                const int32_t poff = j - plo;
                const int32_t oF1 = prevH[(size_t)poff] - q1;
                const int32_t eF1 = prevF1[(size_t)poff] - p.e1;
                if (eF1 > oF1) { f1 = eF1; code |= (1u << 4); } else { f1 = oF1; }

                const int32_t oF2 = prevH[(size_t)poff] - q2;
                const int32_t eF2 = prevF2[(size_t)poff] - p.e2;
                if (eF2 > oF2) { f2 = eF2; code |= (1u << 6); } else { f2 = oF2; }
            }
            curF1[(size_t)off] = f1;
            curF2[(size_t)off] = f2;

            // E1, E2 (Insertion: consumes b[j-1], comes from row i, col j-1)
            int32_t e1 = NEG_INF, e2 = NEG_INF;
            if (j > lo) {
                const int32_t oE1 = curH[(size_t)(off - 1)] - q1;
                const int32_t exE1 = curE1 - p.e1;
                if (exE1 > oE1) { e1 = exE1; code |= (1u << 3); } else { e1 = oE1; }

                const int32_t oE2 = curH[(size_t)(off - 1)] - q2;
                const int32_t exE2 = curE2 - p.e2;
                if (exE2 > oE2) { e2 = exE2; code |= (1u << 5); } else { e2 = oE2; }
            }
            curE1 = e1;
            curE2 = e2;

            // Diagonal match/mismatch
            int32_t h = NEG_INF;
            uint8_t src = 0;
            if (j > 0 && (j - 1) >= plo && (j - 1) <= phi) {
                const int8_t bj = b[(size_t)(j - 1)];
                const int32_t sub = (ai >= 0 && ai == bj) ? p.match : -p.mismatch;
                h = prevH[(size_t)((j - 1) - plo)] + sub;
                src = 0;
            }
            if (e1 > h) { h = e1; src = 1; }
            if (f1 > h) { h = f1; src = 2; }
            if (e2 > h) { h = e2; src = 3; }
            if (f2 > h) { h = f2; src = 4; }

            curH[(size_t)off] = h;
            tbRow[(size_t)off] = (uint8_t)(code | src);
        }
    }

    res.score = curH[(size_t)(n - jLo[(size_t)m])];

    // 5-state traceback from (m, n) to (0, 0)
    std::vector<char> cols;
    cols.reserve((size_t)(m + n));
    int32_t i = m, j = n;
    int state = 0; // 0=H, 1=E1, 2=F1, 3=E2, 4=F2
    while (i > 0 || j > 0) {
        const uint8_t code = tb[(size_t)i * (size_t)stride + (size_t)(j - jLo[(size_t)i])];
        if (state == 0) {
            const uint8_t src = code & 7u;
            if (src == 0) {
                const bool eq = (a[(size_t)(i - 1)] >= 0 && a[(size_t)(i - 1)] == b[(size_t)(j - 1)]);
                cols.push_back(eq ? '=' : 'X');
                --i; --j;
            } else {
                state = (int)src;
            }
        } else if (state == 1) { // E1 (I)
            cols.push_back('I');
            const bool ext = ((code >> 3) & 1u) != 0;
            --j;
            if (!ext) state = 0;
        } else if (state == 2) { // F1 (D)
            cols.push_back('D');
            const bool ext = ((code >> 4) & 1u) != 0;
            --i;
            if (!ext) state = 0;
        } else if (state == 3) { // E2 (I)
            cols.push_back('I');
            const bool ext = ((code >> 5) & 1u) != 0;
            --j;
            if (!ext) state = 0;
        } else { // F2 (D)
            cols.push_back('D');
            const bool ext = ((code >> 6) & 1u) != 0;
            --i;
            if (!ext) state = 0;
        }
    }
    std::reverse(cols.begin(), cols.end());
    for (char c : cols) {
        pushCigar(res.cigar, c, 1);
        if (c == '=') ++res.matches;
        ++res.alen;
    }
    return res;
}

static std::string extractCircularSubstr(const std::string& s, int64_t start, int64_t len) {
    const int64_t L = (int64_t)s.size();
    std::string out;
    out.reserve((size_t)len);
    for (int64_t k = 0; k < len; ++k) {
        int64_t idx = (start + k) % L;
        if (idx < 0) idx += L;
        out.push_back(s[(size_t)idx]);
    }
    return out;
}

int main(int argc, char** argv) {
    Params p;
    std::vector<const char*> pos;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto need = [&]() -> const char* {
            if (i + 1 >= argc) { fprintf(stderr, "ERROR: %s needs value\n", a.c_str()); exit(2); }
            return argv[++i];
        };
        if (a == "--match") p.match = atoi(need());
        else if (a == "--mismatch") p.mismatch = atoi(need());
        else if (a == "--gap-open") p.o1 = atoi(need());
        else if (a == "--gap-ext") p.e1 = atoi(need());
        else if (a == "--gap-open2") p.o2 = atoi(need());
        else if (a == "--gap-ext2") p.e2 = atoi(need());
        else if (a == "--band") p.band = atoi(need());
        else if (a == "--maf") p.mafOut = need();
        else pos.push_back(argv[i]);
    }
    if (pos.size() != 3) {
        fprintf(stderr, "Usage: partition_baseline [opts] ref.fa qry.fa regions.tsv\n");
        return 2;
    }

    std::string rName, rSeq, qName, qSeq;
    if (!readSingleFasta(pos[0], rName, rSeq) || !readSingleFasta(pos[1], qName, qSeq)) {
        fprintf(stderr, "ERROR: failed to read FASTA inputs\n");
        return 1;
    }
    const int64_t Lr = (int64_t)rSeq.size();
    const int64_t Lq = (int64_t)qSeq.size();

    std::ifstream regIn(pos[2]);
    if (!regIn) { fprintf(stderr, "ERROR: cannot open %s\n", pos[2]); return 1; }
    std::vector<Region> regs;
    std::string line;
    while (std::getline(regIn, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream iss(line);
        Region rg;
        if (iss >> rg.kind >> rg.rStart >> rg.rEnd >> rg.qStart >> rg.qEnd >> rg.strand) {
            regs.push_back(std::move(rg));
        }
    }

    FILE* mafF = nullptr;
    if (p.mafOut) {
        mafF = fopen(p.mafOut, "w");
        if (!mafF) { fprintf(stderr, "ERROR: cannot open %s\n", p.mafOut); return 1; }
        fprintf(mafF, "##maf version=1 scoring=partition_baseline\n\n");
    }

    int emitted = 0;
    for (const auto& rg : regs) {
        const int64_t rLen = rg.rEnd - rg.rStart;
        const int64_t qLen = rg.qEnd - rg.qStart;
        if (rLen <= 0 || qLen <= 0) continue;

        const std::string subR = extractCircularSubstr(rSeq, rg.rStart, rLen);
        const std::string subQFwd = extractCircularSubstr(qSeq, rg.qStart, qLen);
        const std::string subQ = (rg.strand == '-') ? revComp(subQFwd) : subQFwd;

        GlobalAln aln = alignGlobalTwoPiece(subR, subQ, p);

        // 若该分区在 query 上跨越原点 [qStart, Lq) + [0, qEnd - Lq)，按 query 原点切分为 2 条合法 [0, Lq) PAF/MAF 片段
        auto emitSub = [&](int64_t r0, int64_t qStartFwd, int64_t qEndFwd,
                           const std::vector<CigarOp>& ops, int32_t sc) {
            int32_t m = 0, a = 0;
            int64_t rSpan = 0, qSpan = 0;
            std::string cg;
            for (const auto& c : ops) {
                cg += std::to_string(c.len) + c.op;
                if (c.op == '=') { m += (int32_t)c.len; a += (int32_t)c.len; rSpan += c.len; qSpan += c.len; }
                else if (c.op == 'X') { a += (int32_t)c.len; rSpan += c.len; qSpan += c.len; }
                else if (c.op == 'D') { a += (int32_t)c.len; rSpan += c.len; }
                else if (c.op == 'I') { a += (int32_t)c.len; qSpan += c.len; }
            }
            if (a == 0 || rSpan == 0 || qSpan == 0) return;
            const double ident = (double)m / (double)a;
            printf("%s\t%lld\t%lld\t%lld\t%c\t%s\t%lld\t%lld\t%lld\t%d\t%d\t255\ttp:A:P\tAS:i:%d\tid:f:%.4f\tdv:f:%.4f\trg:Z:%s\tcg:Z:%s\n",
                   qName.c_str(), (long long)Lq, (long long)qStartFwd, (long long)qEndFwd, rg.strand,
                   rName.c_str(), (long long)Lr, (long long)r0, (long long)(r0 + rSpan),
                   m, a, sc, ident, 1.0 - ident, rg.kind.c_str(), cg.c_str());
            if (mafF) {
                std::string rA, qA;
                rA.reserve((size_t)a); qA.reserve((size_t)a);
                const std::string qSegFwd = qSeq.substr((size_t)qStartFwd, (size_t)qSpan);
                const std::string qSeg = (rg.strand == '-') ? revComp(qSegFwd) : qSegFwd;
                int64_t ri = r0, qi = 0;
                for (const auto& c : ops) {
                    for (uint32_t k = 0; k < c.len; ++k) {
                        if (c.op == '=' || c.op == 'X') { rA.push_back(rSeq[(size_t)ri++]); qA.push_back(qSeg[(size_t)qi++]); }
                        else if (c.op == 'D') { rA.push_back(rSeq[(size_t)ri++]); qA.push_back('-'); }
                        else if (c.op == 'I') { rA.push_back('-'); qA.push_back(qSeg[(size_t)qi++]); }
                    }
                }
                const int64_t qMafStart = (rg.strand == '-') ? (Lq - qEndFwd) : qStartFwd;
                fprintf(mafF, "a score=%d\n", sc);
                fprintf(mafF, "s %s %lld %lld + %lld %s\n", rName.c_str(), (long long)r0, (long long)rSpan, (long long)Lr, rA.c_str());
                fprintf(mafF, "s %s %lld %lld %c %lld %s\n\n", qName.c_str(), (long long)qMafStart, (long long)qSpan, rg.strand, (long long)Lq, qA.c_str());
            }
            ++emitted;
        };

        if (rg.qEnd <= Lq) {
            emitSub(rg.rStart, rg.qStart, rg.qEnd, aln.cigar, aln.score);
        } else {
            // 按 query 原点（qFwd == Lq）切分为两段合法 [0, Lq) 片段
            const int64_t cutPos = (rg.strand == '+') ? (Lq - rg.qStart) : (rg.qEnd - Lq);
            std::vector<CigarOp> ops1, ops2;
            int64_t qCons = 0, rCons = 0, rCut = rg.rStart;
            bool inSecond = false;
            for (const auto& c : aln.cigar) {
                for (uint32_t k = 0; k < c.len; ++k) {
                    if (!inSecond && qCons >= cutPos) {
                        inSecond = true;
                        rCut = rg.rStart + rCons;
                    }
                    pushCigar(inSecond ? ops2 : ops1, c.op, 1);
                    if (c.op == '=' || c.op == 'X') { ++rCons; ++qCons; }
                    else if (c.op == 'D') ++rCons;
                    else if (c.op == 'I') ++qCons;
                }
            }
            if (rg.strand == '+') {
                emitSub(rg.rStart, rg.qStart, Lq, ops1, aln.score);
                emitSub(rCut, 0, rg.qEnd - Lq, ops2, aln.score);
            } else {
                // 负链：subQ 从 rg.qEnd-1 往回走到 rg.qStart，先走 [0, qEnd-Lq)，再走 [qStart, Lq)
                emitSub(rg.rStart, 0, rg.qEnd - Lq, ops1, aln.score);
                emitSub(rCut, rg.qStart, Lq, ops2, aln.score);
            }
        }
    }

    if (mafF) fclose(mafF);
    fprintf(stderr, "[baseline] regions=%zu emitted=%d rss=%.1f MB\n", regs.size(), emitted, peakRssMB());
    return 0;
}
