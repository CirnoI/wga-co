// maskfa.cpp — 用 PAF 里的比对区间把 FASTA 相应位置屏蔽成 N（自比对去重复用）
// 用法: maskfa <in.fa[.gz]> <out.fa> <blocks.paf> [--min-span 300] [--min-id 0.0] [--soft] [--drop-diag N]
// 说明:
//   - 动态完整读取任意长度 PAF 行（支持长 cg:Z: CIGAR）；
//   - 兼容标准 PAF 标签 id:f: 与旧式 id:f=，均缺失时按第 10/11 列（matches / alen）回算 identity；
//   - ref 侧和 query 侧区间都会屏蔽（自比对时两侧是同一基因组，合并成并集）。
#include <algorithm>
#include <cctype>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <unordered_map>
#include <vector>

struct Rec { std::string name; std::string seq; };

static std::vector<Rec> readFasta(const char* path) {
    std::vector<Rec> out;
    const size_t plen = strlen(path);
    const bool gz = plen > 3 && strcmp(path + plen - 3, ".gz") == 0;
    FILE* f = gz ? popen((std::string("gzip -dc '") + path + "'").c_str(), "r") : fopen(path, "rb");
    if (!f) { fprintf(stderr, "ERROR: cannot open %s\n", path); exit(1); }
    std::vector<char> buf(1 << 20);
    std::string line;
    while (fgets(buf.data(), (int)buf.size(), f)) {
        line.assign(buf.data());
        while (!line.empty() && (line.back() == '\n' || line.back() == '\r')) line.pop_back();
        if (line.empty()) continue;
        if (line[0] == '>') {
            out.emplace_back();
            size_t p = 1;
            while (p < line.size() && line[p] != ' ' && line[p] != '\t') ++p;
            out.back().name = line.substr(1, p - 1);
        } else if (!out.empty()) {
            out.back().seq += line;
        }
    }
    if (gz) pclose(f); else fclose(f);
    return out;
}

static bool readFullLine(FILE* f, std::string& out) {
    out.clear();
    char buf[16384];
    bool any = false;
    while (fgets(buf, sizeof buf, f)) {
        any = true;
        const size_t n = strlen(buf);
        out.append(buf, n);
        if (n > 0 && buf[n - 1] == '\n') break;
    }
    while (!out.empty() && (out.back() == '\n' || out.back() == '\r')) out.pop_back();
    return any;
}

static double parseIdentityFromPafLine(const std::string& line, long long nmatch, long long alen) {
    // 优先解析标准 id:f:，兼容旧式 id:f=，均缺失时按第 10/11 列回算
    const size_t n = line.size();
    for (size_t pos = 0; pos < n; ) {
        size_t next = line.find('\t', pos);
        if (next == std::string::npos) next = n;
        const size_t len = next - pos;
        if (len > 5 && line.compare(pos, 5, "id:f:") == 0) {
            return strtod(line.c_str() + pos + 5, nullptr);
        }
        if (len > 5 && line.compare(pos, 5, "id:f=") == 0) {
            return strtod(line.c_str() + pos + 5, nullptr);
        }
        pos = (next == n) ? n : next + 1;
    }
    if (alen > 0) return (double)nmatch / (double)alen;
    return 0.0;
}

int main(int argc, char** argv) {
    if (argc < 4) {
        fprintf(stderr, "usage: %s <in.fa[.gz]> <out.fa> <blocks.paf> [--min-span N] [--min-id F] [--soft] [--drop-diag N]\n", argv[0]);
        return 1;
    }
    int64_t minSpan = 300;
    double minId = 0.0;
    bool soft = false;
    int64_t dropDiag = -1;
    for (int i = 4; i < argc; ++i) {
        if (!strcmp(argv[i], "--min-span") && i + 1 < argc) minSpan = atoll(argv[++i]);
        else if (!strcmp(argv[i], "--min-id") && i + 1 < argc) minId = atof(argv[++i]);
        else if (!strcmp(argv[i], "--soft")) soft = true;
        else if (!strcmp(argv[i], "--drop-diag") && i + 1 < argc) dropDiag = atoll(argv[++i]);
    }

    std::unordered_map<std::string, std::vector<std::pair<int64_t, int64_t>>> iv;
    FILE* pf = fopen(argv[3], "r");
    if (!pf) { fprintf(stderr, "ERROR: cannot open %s\n", argv[3]); return 1; }
    std::string line;
    int64_t nBlocks = 0, nKept = 0;
    while (readFullLine(pf, line)) {
        if (line.empty() || line[0] == '#') continue;
        char qn[512], rn[512], strand[4];
        long long qlen = 0, qs = 0, qe = 0, rlen = 0, rs = 0, re = 0, nmatch = 0, alen = 0;
        const int tok = sscanf(line.c_str(), "%511s %lld %lld %lld %3s %511s %lld %lld %lld %lld %lld",
                               qn, &qlen, &qs, &qe, strand, rn, &rlen, &rs, &re, &nmatch, &alen);
        if (tok < 9) continue;
        ++nBlocks;
        const double id = parseIdentityFromPafLine(line, tok >= 11 ? nmatch : 0, tok >= 11 ? alen : 0);
        if (id < minId) continue;
        if (qe - qs < minSpan || re - rs < minSpan) continue;
        if (dropDiag >= 0 && !strcmp(qn, rn) && std::llabs(rs - qs) <= dropDiag) continue;
        ++nKept;
        iv[qn].emplace_back(qs, qe);
        iv[rn].emplace_back(rs, re);
    }
    fclose(pf);

    for (auto& kv : iv) {
        auto& v = kv.second;
        std::sort(v.begin(), v.end());
        std::vector<std::pair<int64_t, int64_t>> m;
        for (auto& p : v) {
            if (!m.empty() && p.first <= m.back().second) m.back().second = std::max(m.back().second, p.second);
            else m.push_back(p);
        }
        v.swap(m);
    }

    auto recs = readFasta(argv[1]);
    FILE* of = fopen(argv[2], "w");
    if (!of) { fprintf(stderr, "ERROR: cannot write %s\n", argv[2]); return 1; }
    int64_t totalBp = 0, maskedBp = 0;
    for (auto& r : recs) {
        auto it = iv.find(r.name);
        const int64_t len = (int64_t)r.seq.size();
        totalBp += len;
        std::vector<char> mask((size_t)len, 0);
        if (it != iv.end()) {
            for (auto& p : it->second) {
                const int64_t a = std::max<int64_t>(0, p.first);
                const int64_t b = std::min<int64_t>(len, p.second);
                for (int64_t i = a; i < b; ++i) mask[(size_t)i] = 1;
            }
        }
        for (int64_t i = 0; i < len; ++i) {
            if (mask[(size_t)i]) {
                ++maskedBp;
                r.seq[(size_t)i] = soft ? (char)tolower((unsigned char)r.seq[(size_t)i]) : 'N';
            }
        }
        fprintf(of, ">%s\n", r.name.c_str());
        for (int64_t i = 0; i < len; i += 60)
            fprintf(of, "%.*s\n", (int)std::min<int64_t>(60, len - i), r.seq.c_str() + i);
        std::string().swap(r.seq);
    }
    fclose(of);
    fprintf(stderr, "[mask] blocks=%lld kept=%lld | 基因组 %lld bp | 屏蔽 %lld bp (%.2f%%)\n",
            (long long)nBlocks, (long long)nKept, (long long)totalBp, (long long)maskedBp,
            totalBp ? 100.0 * (double)maskedBp / (double)totalBp : 0.0);
    return 0;
}
