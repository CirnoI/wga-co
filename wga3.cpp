// wga3.cpp — 细胞器基因组 9-mer seed-extension 比对器（模板兼容 14-mer 短读回贴模式）
//
// 架构（方案 A 模板隔离）：
//   1. 细胞器 / 长序列模式（K=9，默认）：
//      9-mer 按键抽样（直址表 4^9 = 262,144）+ 105 bp 双层指纹（近场左右 16 bp 有效位掩码精确配对 +
//      远场左右 32 bp 64-bit 3-mer 存在位图）→ 核心验证 + 双向仿射延伸（M1-M4 逐步落地）。
//   2. 短读回贴模式（--reads L，K=14, mod=7 模板隔离）：
//      保留 28-bit 14-mer %7 键空间、4-bit 打包 ref、分块流式扫描与 2-bit 多数票 --msa。
//
// 编译: g++ -O2 -Wall -Wextra -std=c++20 -pthread -o wga3 wga3.cpp
// 自检: ./wga3 --selftest

#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <cctype>
#include <chrono>
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <mutex>
#include <numeric>
#include <random>
#include <string>
#include <sys/mman.h>
#include <sys/resource.h>
#include <thread>
#include <type_traits>
#include <unordered_map>
#include <unordered_set>
#include <vector>

// ---------------------------------------------------------------- constants

static constexpr int      ORG_SEED_K    = 9;
static constexpr int      READ_SEED_K   = 14;
static constexpr uint32_t READ_SEED_MOD = 7;

static constexpr int      NEAR_LEN      = 16;                         // 近指纹：左右各 16 bp
static constexpr int      FAR_LEN       = 32;                         // 远指纹：再往外各 32 bp
static constexpr int      K3            = 3;
static constexpr int      K3N           = 1 << (2 * K3);              // 64 种 3-mer
static constexpr int      PAD           = NEAR_LEN + FAR_LEN;         // 48 bp
static constexpr int      ORG_CORE_LEN  = 2 * PAD + ORG_SEED_K;       // 105 bp (32+16+9+16+32)

template <int K>
static constexpr uint32_t seedMask() {
    static_assert(K >= 1 && K <= 15, "K must fit in uint32_t 2-bit encoding");
    return (1u << (2 * K)) - 1u;
}

template <int K, bool LegacyMod>
static constexpr uint32_t indexTableSize() {
    if constexpr (LegacyMod) {
        return ((1u << (2 * K)) / READ_SEED_MOD) + 1u;
    } else {
        return 1u << (2 * K);
    }
}

static inline uint32_t mix32(uint32_t x) {
    x *= 0x9e3779b1u;
    x ^= x >> 16;
    return x;
}

template <bool LegacyMod>
static inline bool seedSampled(uint32_t mer, uint32_t mod) {
    if constexpr (LegacyMod) {
        return (mer % READ_SEED_MOD) == 0u;
    } else {
        return mod <= 1u || (mix32(mer) % mod) == 0u;
    }
}

template <bool LegacyMod>
static inline uint32_t tableSlot(uint32_t mer) {
    if constexpr (LegacyMod) {
        return mer / READ_SEED_MOD;
    } else {
        return mer;
    }
}

// ---------------------------------------------------------------- base & fingerprint

static inline int rawBaseCode(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return -1;
    }
}
static int8_t g_codeTab[256];
struct CodeTabInit {
    CodeTabInit() {
        for (int i = 0; i < 256; ++i) g_codeTab[i] = (int8_t)rawBaseCode((char)i);
    }
};
static CodeTabInit g_codeTabInit;
static inline int baseCode(char c) { return g_codeTab[(unsigned char)c]; }

// 256-bit（32 B）双层指纹：近场带有效位掩码，杜绝 N 编码为 A 产生假匹配
struct Fp {
    uint64_t near64;     // 低 32 bit = 左 16 bp 2-bit 编码，高 32 bit = 右 16 bp 2-bit 编码
    uint64_t nearValid;  // 偶数位 (0x5555...) 为 1 表示对应位置为有效 ACGT，0 表示 N/界外
    uint64_t farL;       // 左远 32 bp 内 3-mer 存在位图（含 N 的 3-mer 跳过）
    uint64_t farR;       // 右远 32 bp 内 3-mer 存在位图（含 N 的 3-mer 跳过）
};

static inline void nearStats(const Fp& a, const Fp& b, int& matchCnt, int& validCnt) {
    const uint64_t x = a.near64 ^ b.near64;
    const uint64_t diff = (x | (x >> 1)) & 0x5555555555555555ull;
    const uint64_t valid = a.nearValid & b.nearValid;
    matchCnt = __builtin_popcountll((~diff) & valid);
    validCnt = __builtin_popcountll(valid);
}

static inline void nearStatsLR(const Fp& a, const Fp& b, int& mL, int& vL, int& mR, int& vR) {
    const uint64_t x = a.near64 ^ b.near64;
    const uint64_t diff = (x | (x >> 1)) & 0x5555555555555555ull;
    const uint64_t valid = a.nearValid & b.nearValid;
    const uint64_t eq = (~diff) & valid;
    mL = __builtin_popcountll(eq & 0x00000000FFFFFFFFull);
    vL = __builtin_popcountll(valid & 0x00000000FFFFFFFFull);
    mR = __builtin_popcountll(eq >> 32);
    vR = __builtin_popcountll(valid >> 32);
}

static inline int nearMatch(const Fp& a, const Fp& b) {
    int m = 0, v = 0;
    nearStats(a, b, m, v);
    return m;
}

struct CalibParams {
    double muN = 8.0, sdN = 2.6;
    double muFL = 9.0, sdFL = 2.2;
    double muFR = 9.0, sdFR = 2.2;
    double wN = 1.0, wF = 1.0;
};

static inline int fpFit(const Fp& a, const Fp& b, const CalibParams& cp) {
    const int nr = nearMatch(a, b);
    const int fl = __builtin_popcountll(a.farL & b.farL);
    const int fr = __builtin_popcountll(a.farR & b.farR);
    const double z = cp.wN * (nr - cp.muN) / cp.sdN
                   + cp.wF * ((fl - cp.muFL) / cp.sdFL + (fr - cp.muFR) / cp.sdFR);
    return (int)std::lround(100.0 * z);
}

// ---------------------------------------------------------------- CLI options

struct Opt {
    // 通用与筛选参数
    int      minFit      = 250;
    bool     minFitSet   = false;
    int      threads     = (int)std::min(16u, std::max(1u, std::thread::hardware_concurrency()));
    int      occCap      = 200;
    bool     occCapSet   = false;
    std::string occMode  = "stride";   // stride | drop（--occ-cap > 0 时生效）
    uint32_t seedMod     = 1;          // 细胞器模式按键抽样模数（1=全保留）
    int      seedTopK    = 0;          // 0=不限流
    int      minNearValid = 0;         // 近场双侧合计最少共同有效位点数
    double   wN          = 1.0;
    double   wF          = 1.0;
    double   fpr         = 0.0;        // 候选级零分布上尾概率（细胞器模式未指定 -f/--fpr 时默认 5e-3）
    bool     fprSet      = false;
    bool     legacyFdrAlias = false;
    std::string farMode  = "emp";      // raw | centered | emp（M5 标定默认 emp）
    bool     onesided    = false;
    double   onesidedAlpha = 1.41421356;
    const char* dumpCand = nullptr;    // 导出 M1 候选 TSV
    bool     candOnly    = false;      // 仅运行至 M1 候选收集（评测/标定用）
    bool     telemetry   = false;      // opt-in 阶段计时与 DP 工作量遥测

    // 拓扑控制（M3 完整启用）
    bool     circularRef = false;
    bool     circularQry = false;

    // 仿射空位延伸打分（v1.1 经 Family T 联合 indel 事件与全列 F1 标定，严格亚临界 B/A=1.33；长选项避免与 -A FILE 冲突）
    int      matchScore  = 3;
    int      mismatchPen = 4;
    int      gapOpen1    = 18;
    int      gapExt1     = 3;
    int      gapOpen2    = 42;
    int      gapExt2     = 1;
    int      zdrop       = 270;
    int      maxBand     = 512;
    int      maxBridge   = 1000;
    bool     frozenCore  = false;
    bool     rescueCore  = false;
    bool     fastCoreReject = false; // score upper bound may reject an impossible core before scoring the opposite flank
    int      coreMinScore = 60;
    double   coreMinId   = 0.55;
    int      coreMinSpan = 40;
    int      minBlockScore = 0;
    int      minBlockLen = 60;
    double   minBlockId  = 0.55;

    // 竞争归属与输出（M4 完整启用）
    std::string assignMode = "1to1";   // 1to1 | all
    bool     emitSecondary = false;
    bool     rescueRelocation = false;
    bool     rescueShortInv = false;
    bool     cigarM      = false;
    const char* mafOut   = nullptr;
    const char* msaOut   = nullptr;
    const char* anchorsOut = nullptr;

    // 旧链化参数（M0 过渡 / 兼容）
    int      maxGap      = 20000;
    int      minAnchors  = 3;
    int64_t  minSpan     = 500;
    int64_t  extLen      = 1000;
    int      lookback    = 64;
    double   driftFrac   = 0.125;
    double   gapCost     = 0.02;
    int      driftAbs    = 40;
    int      maxBlocks   = 200000;

    // 自比对
    bool     selfMode    = false;
    int64_t  selfDiag    = 500;
    unsigned padSeed     = 20261125;

    // 短读回贴模式（--reads，K=14 模板隔离）
    int      readLenOpt  = 0;
    int64_t  chunkReads  = 8000000;
    int      gapMask     = 2;
    int      topK        = 5;
    double   minReadId   = 0.70;

    bool     selftest    = false;
    const char* refPath  = nullptr;
    const char* qryPath  = nullptr;
};

// ---------------------------------------------------------------- 3-mer presence window

struct Presence3 {
    std::array<uint16_t, K3N> cnt{};
    uint64_t bits = 0;
    inline void add(int c) { if (cnt[c]++ == 0) bits |= 1ull << c; }
    inline void remove(int c) { if (--cnt[c] == 0) bits &= ~(1ull << c); }
};

// ---------------------------------------------------------------- unified seed scanning
// 契约：startLo / startHi 均为 **seed 起点半开区间 [startLo, startHi)**。
// 两遍扫描（forEachSeedPos / scanSeeds）使用完全一致的起点截断、滚动条件与过滤谓词，
// 上下文读取允许跨越工作线程分块边界，因此多线程分块不会丢失或错算任何起点。

struct ReadLayout {
    bool    enabled = false;
    int64_t stride  = 0;
    int64_t readLen = 0;
};

template <int K>
static inline bool readSeedOk(int64_t s, const ReadLayout& rl) {
    const int64_t rel = (s - PAD) % rl.stride;
    return rel + K <= rl.readLen;
}

template <int K, bool LegacyMod, class Fn>
static inline void forEachSeedPos(const std::vector<int8_t>& enc, int64_t startLo, int64_t startHi,
                                  const ReadLayout& rl, uint32_t mod, Fn&& fn) {
    const int64_t n = (int64_t)enc.size();
    if (n < 2 * PAD + K) return;
    const int64_t lo = std::max<int64_t>(startLo, PAD);
    const int64_t hi = std::min<int64_t>(startHi, n - PAD - K + 1);
    if (lo >= hi) return;

    constexpr uint32_t MASK = seedMask<K>();
    uint32_t mer = 0;
    int bad = 0;
    for (int t = 0; t < K; ++t) {
        const int b = enc[(size_t)(lo + t)];
        if (b < 0) ++bad;
        else mer = ((mer << 2) | (uint32_t)b) & MASK;
    }
    for (int64_t s = lo; s < hi; ++s) {
        if (bad == 0 && seedSampled<LegacyMod>(mer, mod) && (!rl.enabled || readSeedOk<K>(s, rl))) {
            fn(s);
        }
        if (s + 1 >= hi) break;
        const int out = enc[(size_t)s];
        const int in  = enc[(size_t)(s + K)];
        if (out < 0) --bad;
        if (in < 0) ++bad;
        else mer = ((mer << 2) | (uint32_t)in) & MASK;
    }
}

template <int K, bool LegacyMod, class Fn>
static inline void scanSeeds(const std::vector<int8_t>& enc, int64_t startLo, int64_t startHi,
                             const ReadLayout& rl, uint32_t mod, Fn&& fn) {
    const int64_t n = (int64_t)enc.size();
    if (n < 2 * PAD + K) return;
    const int64_t lo = std::max<int64_t>(startLo, PAD);
    const int64_t hi = std::min<int64_t>(startHi, n - PAD - K + 1);
    if (lo >= hi) return;

    auto code3 = [&](int64_t j) -> int {
        int c = 0;
        for (int t = 0; t < K3; ++t) {
            const int b = enc[(size_t)(j + t)];
            if (b < 0) return -1;
            c = (c << 2) | b;
        }
        return c;
    };
    // 左远窗口 3-mer 起点：[s - 48, s - 19]（30 个）；右远窗口：[s + K + 16, s + K + 45]
    auto fLlo = [](int64_t s) { return s - NEAR_LEN - FAR_LEN; };
    auto fLhi = [](int64_t s) { return s - NEAR_LEN - K3; };
    auto fRlo = [](int64_t s) { return s + K + NEAR_LEN; };
    auto fRhi = [](int64_t s) { return s + K + NEAR_LEN + FAR_LEN - K3; };

    Presence3 pl, pr;
    for (int64_t j = fLlo(lo); j <= fLhi(lo); ++j) { int c = code3(j); if (c >= 0) pl.add(c); }
    for (int64_t j = fRlo(lo); j <= fRhi(lo); ++j) { int c = code3(j); if (c >= 0) pr.add(c); }

    uint32_t nL = 0, nR = 0;
    uint32_t vL = 0, vR = 0;
    for (int t = 0; t < NEAR_LEN; ++t) {
        const int bl = enc[(size_t)(lo - NEAR_LEN + t)];
        const int br = enc[(size_t)(lo + K + t)];
        nL <<= 2; vL <<= 2;
        if (bl >= 0) { nL |= (uint32_t)bl; vL |= 1u; }
        nR <<= 2; vR <<= 2;
        if (br >= 0) { nR |= (uint32_t)br; vR |= 1u; }
    }
    constexpr uint32_t MASK = seedMask<K>();
    uint32_t mer = 0;
    int bad = 0;
    for (int t = 0; t < K; ++t) {
        const int b = enc[(size_t)(lo + t)];
        if (b < 0) ++bad;
        else mer = ((mer << 2) | (uint32_t)b) & MASK;
    }

    for (int64_t s = lo; s < hi; ++s) {
        if (bad == 0 && seedSampled<LegacyMod>(mer, mod) && (!rl.enabled || readSeedOk<K>(s, rl))) {
            Fp fp;
            fp.near64    = (uint64_t)nL | ((uint64_t)nR << 32);
            fp.nearValid = (uint64_t)vL | ((uint64_t)vR << 32);
            fp.farL      = pl.bits;
            fp.farR      = pr.bits;
            fn((uint64_t)s, mer, fp);
        }
        if (s + 1 >= hi) break;
        // 远窗口滑动
        { int c = code3(fLlo(s));     if (c >= 0) pl.remove(c); }
        { int c = code3(fLhi(s + 1)); if (c >= 0) pl.add(c); }
        { int c = code3(fRlo(s));     if (c >= 0) pr.remove(c); }
        { int c = code3(fRhi(s + 1)); if (c >= 0) pr.add(c); }
        // 近指纹与有效位掩码同步滚动
        const int lIn = enc[(size_t)s];
        nL <<= 2; vL <<= 2;
        if (lIn >= 0) { nL |= (uint32_t)lIn; vL |= 1u; }
        const int rIn = enc[(size_t)(s + K + NEAR_LEN)];
        nR <<= 2; vR <<= 2;
        if (rIn >= 0) { nR |= (uint32_t)rIn; vR |= 1u; }
        // K-mer 滚动
        const int out = enc[(size_t)s];
        const int in  = enc[(size_t)(s + K)];
        if (out < 0) --bad;
        if (in < 0) ++bad;
        else mer = ((mer << 2) | (uint32_t)in) & MASK;
    }
}

// ---------------------------------------------------------------- FASTA & Genome

static void useHugePages(void* p, size_t bytes) {
    if (!p || bytes < (size_t)(4 << 20)) return;
    const uintptr_t pg = 4096;
    const uintptr_t a = (uintptr_t)p;
    const uintptr_t start = (a + pg - 1) & ~(uintptr_t)(pg - 1);
    const size_t len = ((a + bytes) & ~(uintptr_t)(pg - 1)) - start;
    if (len) madvise((void*)start, len, MADV_HUGEPAGE);
}

struct FastaRec { std::string name; std::string seq; };

static std::vector<FastaRec> readFasta(const char* path) {
    std::vector<FastaRec> out;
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
    for (auto& r : out) for (auto& c : r.seq) c = (char)toupper((unsigned char)c);
    return out;
}

struct RecInfo { std::string name; int64_t off, len; };

struct Genome {
    std::vector<RecInfo> recs;
    bool readMode = false;
    int64_t stride = 0, readLen = 0;
    std::vector<int8_t> enc;      // 已含左右 PAD 补齐
    std::vector<uint8_t> pk;      // ref 4-bit 打包副本（短读模式）
    int64_t total = 0;
    int64_t realLen = 0;
    int64_t padLeft = PAD;
};

static void packRef(Genome& g) {
    const size_t n = g.enc.size();
    const size_t bytes = (n + 1) / 2;
    g.pk.reserve(bytes);
    useHugePages(g.pk.data(), g.pk.capacity());
    g.pk.assign(bytes, 0);
    for (size_t i = 0; i < n; ++i) {
        const int8_t b = g.enc[i];
        const uint8_t c = (b < 0) ? (uint8_t)0 : (uint8_t)(1u << b);
        if (i & 1) g.pk[i >> 1] |= (uint8_t)(c << 4);
        else g.pk[i >> 1] = (uint8_t)(g.pk[i >> 1] | c);
    }
    std::vector<int8_t>().swap(g.enc);
}

static const int8_t kOh2Base[16] = { -1, 0, 1, -1, 2, -1, -1, -1, 3, -1, -1, -1, -1, -1, -1, -1 };

static inline void decodeRef(const Genome& g, int64_t from, int n, int8_t* out) {
    int64_t i = from;
    for (int k = 0; k < n; ++k, ++i) {
        const uint8_t byte = g.pk[(size_t)(i >> 1)];
        out[k] = kOh2Base[(i & 1) ? (byte >> 4) : (byte & 0x0F)];
    }
}

static std::string makePad(unsigned seed, int len) {
    std::mt19937 rng(seed);
    const char* B = "ACGT";
    std::string s((size_t)len, 'A');
    for (auto& c : s) c = B[rng() & 3];
    return s;
}

// buildGenome：
//   useInvalidOuterPad == true  时，记录外侧用无效上下文 -1 (N)，避免人工共享 PAD 造成假端部匹配；
//   useInvalidOuterPad == false 时，保留旧式随机 padL/padR（供 --reads 兼容）。
static void buildGenome(std::vector<FastaRec>& recs, const std::string& padL, const std::string& padR,
                        int64_t gap, bool useInvalidOuterPad, Genome& g) {
    size_t seqLen = 0;
    for (auto& r : recs) seqLen += r.seq.size();
    const size_t total = seqLen + recs.size() * (size_t)gap + 2 * (size_t)PAD;
    g.enc.reserve(total);
    useHugePages(g.enc.data(), g.enc.capacity() * sizeof(int8_t));
    g.enc.resize(total);
    int8_t* dst = g.enc.data();
    if (useInvalidOuterPad) {
        for (int k = 0; k < PAD; ++k) *dst++ = -1;
    } else {
        for (char c : padL) *dst++ = (int8_t)baseCode(c);
    }
    int64_t off = 0;
    for (auto& r : recs) {
        g.recs.push_back({r.name, off, (int64_t)r.seq.size()});
        const unsigned char* src = (const unsigned char*)r.seq.data();
        for (size_t k = 0; k < r.seq.size(); ++k) *dst++ = (int8_t)g_codeTab[src[k]];
        for (int64_t k = 0; k < gap; ++k) *dst++ = -1;
        off += (int64_t)r.seq.size() + gap;
        std::string().swap(r.seq);
    }
    if (useInvalidOuterPad) {
        for (int k = 0; k < PAD; ++k) *dst++ = -1;
    } else {
        for (char c : padR) *dst++ = (int8_t)baseCode(c);
    }
    g.realLen = off;
    g.total = (int64_t)g.enc.size();
    g.padLeft = PAD;
}

// 读模式流式读入
struct ReadStream {
    FILE* f = nullptr;
    bool gz = false;
    std::vector<char> buf;
    std::string cur;
    std::string padL, padR;
    int64_t readLen = 0, stride = 0;
    std::vector<int8_t> blk;
    bool started = false;

    bool open(const char* path, const std::string& pl, const std::string& pr, int64_t rl) {
        const size_t plen = strlen(path);
        gz = plen > 3 && strcmp(path + plen - 3, ".gz") == 0;
        f = gz ? popen((std::string("gzip -dc '") + path + "'").c_str(), "r") : fopen(path, "rb");
        if (!f) return false;
        padL = pl; padR = pr; readLen = rl; stride = rl + 2 * PAD;
        buf.resize(1 << 20);
        cur.reserve((size_t)rl + 8);
        blk.resize((size_t)stride);
        for (int64_t i = 0; i < PAD; ++i) {
            blk[(size_t)i] = (int8_t)baseCode(padL[(size_t)i]);
            blk[(size_t)(stride - PAD + i)] = (int8_t)baseCode(padR[(size_t)i]);
        }
        return true;
    }
    ~ReadStream() { if (f) { if (gz) pclose(f); else fclose(f); } }

    void flushOne(Genome& g) {
        const size_t n = std::min(cur.size(), (size_t)readLen);
        int8_t* dst = blk.data() + PAD;
        const unsigned char* sb = (const unsigned char*)cur.data();
        for (size_t k = 0; k < n; ++k) dst[k] = (int8_t)g_codeTab[sb[k]];
        for (size_t k = n; k < (size_t)readLen; ++k) dst[k] = -1;
        g.enc.insert(g.enc.end(), blk.begin(), blk.end());
        cur.clear();
    }

    int64_t nextChunk(Genome& g, size_t maxReads) {
        std::vector<int8_t>().swap(g.enc);
        std::vector<RecInfo>().swap(g.recs);
        g.readMode = true; g.readLen = readLen; g.stride = stride;
        g.enc.reserve(maxReads * (size_t)stride);
        useHugePages(g.enc.data(), g.enc.capacity());
        g.recs.reserve(maxReads);
        size_t got = 0;
        bool boundary = false;
        while (!boundary && f && fgets(buf.data(), (int)buf.size(), f)) {
            char* p = buf.data();
            if (*p == '>') {
                if (started && !cur.empty()) {
                    flushOne(g);
                    ++got;
                    if (got >= maxReads) boundary = true;
                }
                started = true;
                continue;
            }
            if (!started) continue;
            for (; *p; ++p)
                if (*p != '\n' && *p != '\r') cur.push_back((char)toupper((unsigned char)*p));
        }
        if (!boundary) {
            if (started && !cur.empty()) { flushOne(g); ++got; }
            started = false;
        }
        const int64_t n = (int64_t)(g.enc.size() / (size_t)stride);
        g.recs.resize((size_t)n);
        for (int64_t i = 0; i < n; ++i) {
            g.recs[(size_t)i].off = i * stride + PAD;
            g.recs[(size_t)i].len = readLen;
        }
        g.realLen = n * stride;
        g.total = (int64_t)g.enc.size();
        g.padLeft = PAD;
        return n;
    }
};

static int locateIdx(const Genome& g, int64_t pos) {
    if (g.readMode) {
        int64_t d = pos - PAD;
        if (d < 0) return -1;
        int64_t r = d / g.stride;
        if (r >= (int64_t)g.recs.size()) return -1;
        if (d - r * g.stride >= g.readLen) return -1;
        return (int)r;
    }
    size_t lo = 0, hi = g.recs.size();
    if (hi == 0) return -1;
    while (lo + 1 < hi) {
        size_t mid = (lo + hi) / 2;
        if (g.recs[mid].off <= pos) lo = mid; else hi = mid;
    }
    const RecInfo& r = g.recs[lo];
    if (pos >= r.off && pos < r.off + r.len) return (int)lo;
    return -1;
}

// ---------------------------------------------------------------- DP helpers (N!=N fixed)

static inline bool baseEq(int8_t a, int8_t b) { return a >= 0 && a == b; }

struct NwOut { int score = 0; int matches = 0; int alen = 0; };

static NwOut nwFreeEnds(const int8_t* a, int la, const int8_t* b, int lb) {
    static thread_local std::vector<int32_t> H;
    static thread_local std::vector<uint8_t> T;
    const int W = lb + 1;
    const size_t need = (size_t)(la + 1) * (size_t)W;
    if (H.size() < need) { H.resize(need); T.resize(need); }
    for (int j = 0; j <= lb; ++j) { H[(size_t)j] = 0; T[(size_t)j] = (j ? 3 : 0); }
    for (int i = 1; i <= la; ++i) {
        H[(size_t)i * W] = 0; T[(size_t)i * W] = 2;
        const int8_t ca = a[i - 1];
        int32_t* hRow = &H[(size_t)i * W];
        int32_t* hPrev = &H[(size_t)(i - 1) * W];
        uint8_t* tRow = &T[(size_t)i * W];
        for (int j = 1; j <= lb; ++j) {
            int best = hPrev[j - 1] + (baseEq(ca, b[j - 1]) ? 2 : -1);
            uint8_t d = 1;
            int v = hPrev[j] - 2; if (v > best) { best = v; d = 2; }
            v = hRow[j - 1] - 2; if (v > best) { best = v; d = 3; }
            hRow[j] = best; tRow[j] = d;
        }
    }
    int bi = la, bj = lb, best = INT_MIN;
    for (int j = 0; j <= lb; ++j)
        if (H[(size_t)la * W + (size_t)j] > best) { best = H[(size_t)la * W + (size_t)j]; bi = la; bj = j; }
    for (int i = 0; i <= la; ++i)
        if (H[(size_t)i * W + (size_t)lb] > best) { best = H[(size_t)i * W + (size_t)lb]; bi = i; bj = lb; }
    NwOut r; r.score = best;
    int i = bi, j = bj;
    while (i > 0 && j > 0) {
        const uint8_t d = T[(size_t)i * W + (size_t)j];
        if (d == 1) { if (baseEq(a[i - 1], b[j - 1])) ++r.matches; ++r.alen; --i; --j; }
        else if (d == 2) { ++r.alen; --i; }
        else { ++r.alen; --j; }
    }
    return r;
}

static NwOut nwBandGlobal(const int8_t* a, int la, const int8_t* b, int lb, int band,
                          std::vector<uint8_t>* ops = nullptr) {
    static thread_local std::vector<int32_t> H;
    static thread_local std::vector<uint8_t> T;
    const int W = 2 * band + 1;
    const size_t need = (size_t)(la + 1) * (size_t)W;
    if (H.size() < need) { H.resize(need); T.resize(need); }
    const int32_t NEG = -1000000000;
    auto idxOf = [&](int i, int j) { return (size_t)i * (size_t)W + (size_t)(j - i + band); };
    for (int j = 0; j < W; ++j) {
        const int col = j - band;
        H[(size_t)j] = (col >= 0 && col <= lb) ? (-4 * col) : NEG;
        T[(size_t)j] = 3;
    }
    for (int i = 1; i <= la; ++i) {
        int32_t* cur = &H[(size_t)i * W];
        int32_t* prev = &H[(size_t)(i - 1) * W];
        uint8_t* tc = &T[(size_t)i * W];
        for (int k = 0; k < W; ++k) {
            const int j = i - band + k;
            if (j < 0 || j > lb) { cur[k] = NEG; tc[k] = 0; continue; }
            if (j == 0) { cur[k] = (i <= band) ? (-4 * i) : NEG; tc[k] = 2; continue; }
            int best = (prev[k] > NEG / 2) ? prev[k] + (baseEq(a[i - 1], b[j - 1]) ? 2 : -1) : NEG;
            uint8_t d = 1;
            int v = (k + 1 < W && prev[k + 1] > NEG / 2) ? prev[k + 1] - 4 : NEG;
            if (v > best) { best = v; d = 2; }
            v = (k > 0 && cur[k - 1] > NEG / 2) ? cur[k - 1] - 4 : NEG;
            if (v > best) { best = v; d = 3; }
            cur[k] = best; tc[k] = d;
        }
    }
    NwOut r;
    const int kEnd = lb - la + band;
    if (kEnd < 0 || kEnd >= W) return r;
    r.score = H[idxOf(la, lb)];
    int i = la, j = lb;
    if (ops) { ops->clear(); ops->reserve((size_t)(la + lb)); }
    while (i > 0 && j > 0) {
        const int k = j - i + band;
        if (k < 0 || k >= W) break;
        const uint8_t d = T[(size_t)i * W + (size_t)k];
        if (d == 1) { if (baseEq(a[i - 1], b[j - 1])) ++r.matches; ++r.alen; --i; --j; }
        else if (d == 2) { ++r.alen; --i; }
        else if (d == 3) { ++r.alen; --j; }
        else break;
        if (ops) ops->push_back(d);
    }
    if (ops) {
        while (i > 0) { ops->push_back(2); --i; }
        while (j > 0) { ops->push_back(3); --j; }
        std::reverse(ops->begin(), ops->end());
    }
    return r;
}

// ---------------------------------------------------------------- stats & index

static void computeMeanSdNoSort(const std::vector<int>& v, double& mean, double& sd) {
    if (v.size() < 8) return;
    double m = 0.0;
    for (int x : v) m += (double)x;
    m /= (double)v.size();
    double var = 0.0;
    for (int x : v) { const double d = (double)x - m; var += d * d; }
    var /= (double)v.size();
    mean = m;
    sd = (var > 1e-18) ? std::sqrt(var) : 1.0;
}

struct Entry {
    uint32_t key;
    uint32_t pos;
    Fp fp;
};

template <int K, bool LegacyMod>
struct SeedIndex {
    static constexpr uint32_t TABLE_N = indexTableSize<K, LegacyMod>();
    std::vector<Entry> idx;
    std::vector<uint32_t> rStart;
    std::vector<uint32_t> rCount;
    std::vector<uint32_t> rTrueCount;
    uint64_t refSeeds = 0;

    bool build(const Genome& R, int threads, uint32_t mod, int occCap, double& countMs, double& fillMs, double& sortMs,
               const std::chrono::steady_clock::time_point& T0) {
        auto ms = [&]() {
            return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - T0).count();
        };
        const int nt = std::max(1, threads);
        const int64_t validStartLo = PAD;
        const int64_t validStartHi = std::max<int64_t>(PAD, (int64_t)R.enc.size() - PAD - K + 1);
        const int64_t span = validStartHi - validStartLo;
        const ReadLayout rl{false, 0, 0};

        std::vector<int64_t> cnt((size_t)nt, 0), off((size_t)nt + 1, 0);
        {
            std::vector<std::thread> th;
            for (int t = 0; t < nt; ++t) {
                th.emplace_back([&, t] {
                    const int64_t lo = validStartLo + span * t / nt;
                    const int64_t hi = validStartLo + span * (t + 1) / nt;
                    int64_t c = 0;
                    forEachSeedPos<K, LegacyMod>(R.enc, lo, hi, rl, mod, [&](int64_t) { ++c; });
                    cnt[(size_t)t] = c;
                });
            }
            for (auto& x : th) x.join();
        }
        for (int t = 0; t < nt; ++t) off[(size_t)t + 1] = off[(size_t)t] + cnt[(size_t)t];
        refSeeds = (uint64_t)off[(size_t)nt];
        countMs = ms();
        if (refSeeds == 0) return false;

        idx.reserve((size_t)refSeeds);
        useHugePages(idx.data(), idx.capacity() * sizeof(Entry));
        idx.resize((size_t)refSeeds);
        {
            std::vector<std::thread> th;
            std::vector<int64_t> written((size_t)nt, 0);
            for (int t = 0; t < nt; ++t) {
                th.emplace_back([&, t] {
                    const int64_t lo = validStartLo + span * t / nt;
                    const int64_t hi = validStartLo + span * (t + 1) / nt;
                    size_t w = (size_t)off[(size_t)t];
                    scanSeeds<K, LegacyMod>(R.enc, lo, hi, rl, mod, [&](uint64_t s, uint32_t mer, const Fp& fp) {
                        idx[w++] = {mer, (uint32_t)(s - (uint64_t)PAD), fp};
                    });
                    written[(size_t)t] = (int64_t)w - off[(size_t)t];
                });
            }
            for (auto& x : th) x.join();
            for (int t = 0; t < nt; ++t) {
                if (written[(size_t)t] != cnt[(size_t)t]) {
                    fprintf(stderr, "FATAL: index count/fill mismatch thread=%d cnt=%lld written=%lld\n",
                            t, (long long)cnt[(size_t)t], (long long)written[(size_t)t]);
                    std::abort();
                }
            }
        }
        fillMs = ms();

        // 确定性二级排序：(key, pos)
        std::sort(idx.begin(), idx.end(), [](const Entry& a, const Entry& b) {
            if (a.key != b.key) return a.key < b.key;
            return a.pos < b.pos;
        });
        sortMs = ms();

        rStart.assign(TABLE_N, 0);
        rCount.assign(TABLE_N, 0);
        if constexpr (!LegacyMod) rTrueCount.assign(TABLE_N, 0);
        for (size_t i = 0; i < idx.size();) {
            size_t j = i;
            while (j < idx.size() && idx[j].key == idx[i].key) ++j;
            const uint32_t c = (uint32_t)(j - i);
            const uint32_t slot = tableSlot<LegacyMod>(idx[i].key);
            if (slot < TABLE_N) {
                rStart[slot] = (uint32_t)i;
                if constexpr (!LegacyMod) rTrueCount[slot] = c;
                rCount[slot] = (occCap > 0) ? std::min<uint32_t>(c, (uint32_t)occCap) : c;
            }
            i = j;
        }
        return true;
    }
};

template <int K, bool LegacyMod>
static void runBasicCalib(const Genome& Qc, const SeedIndex<K, LegacyMod>& SIdx,
                          uint32_t mod, const Opt& opt, CalibParams& cp, int& minFit) {
    std::vector<int> vn, vfl, vfr;
    uint64_t rs = 88172645463325252ull;
    const int64_t calibSpan = std::min<int64_t>(Qc.realLen, (int64_t)20000000);
    const ReadLayout rl{Qc.readMode, Qc.stride, Qc.readLen};
    scanSeeds<K, LegacyMod>(Qc.enc, PAD, PAD + calibSpan, rl, mod, [&](uint64_t, uint32_t, const Fp& fp) {
        if (vn.size() >= 200000) return;
        rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17;
        const Fp& e = SIdx.idx[(size_t)(rs % SIdx.idx.size())].fp;
        vn.push_back(nearMatch(fp, e));
        vfl.push_back(__builtin_popcountll(fp.farL & e.farL));
        vfr.push_back(__builtin_popcountll(fp.farR & e.farR));
    });
    // 重要：不原地排序分量，保持同一阴性配对的 (vn[i], vfl[i], vfr[i]) 完整配对
    computeMeanSdNoSort(vn, cp.muN, cp.sdN);
    computeMeanSdNoSort(vfl, cp.muFL, cp.sdFL);
    computeMeanSdNoSort(vfr, cp.muFR, cp.sdFR);
    fprintf(stderr, "[calib] 零假设分量: 近场 %.2f±%.2f | 远左 %.2f±%.2f | 远右 %.2f±%.2f (n=%zu)\n",
            cp.muN, cp.sdN, cp.muFL, cp.sdFL, cp.muFR, cp.sdFR, vn.size());

    if (!vn.empty()) {
        std::vector<int> sc(vn.size());
        for (size_t i = 0; i < vn.size(); ++i) {
            const double z = cp.wN * ((double)vn[i] - cp.muN) / cp.sdN
                           + cp.wF * (((double)vfl[i] - cp.muFL) / cp.sdFL
                                    + ((double)vfr[i] - cp.muFR) / cp.sdFR);
            sc[i] = (int)std::lround(100.0 * z);
        }
        std::sort(sc.begin(), sc.end());
        auto q = [&](double p) {
            const size_t i = (size_t)(std::clamp(p, 0.0, 1.0) * (double)(sc.size() - 1));
            return sc[std::min(i, sc.size() - 1)];
        };
        fprintf(stderr, "[calib] 零假设分数分位: p50=%d p99=%d p99.9=%d p99.99=%d p99.999=%d max=%d\n",
                q(0.5), q(0.99), q(0.999), q(0.9999), q(0.99999), sc.back());
        const double bucket = (double)SIdx.idx.size() / (double)SeedIndex<K, LegacyMod>::TABLE_N;
        const double effMod = LegacyMod ? (double)READ_SEED_MOD : (double)std::max<uint32_t>(1u, mod);
        const double seedsPerRead = Qc.readMode ? (double)(Qc.readLen - K + 1) / effMod : 0.0;
        fprintf(stderr, "[calib] 桶均=%.2f 读候选≈%.0f/读 %s\n", bucket, seedsPerRead * bucket,
                Qc.readMode ? "(=每读候选数；假锚点/读 = 候选×FPR)" : "");
        if (opt.fprSet && opt.fpr > 0.0) {
            const int th = q(1.0 - opt.fpr);
            const size_t geIdx = (size_t)(std::lower_bound(sc.begin(), sc.end(), th) - sc.begin());
            const double actualGe = (double)(sc.size() - geIdx) / (double)sc.size();
            fprintf(stderr, "[calib] --fpr %g%s -> 阈值 -f %d（含同分实测 >= 比例 %.4g；原 -f %d）\n",
                    opt.fpr, opt.legacyFdrAlias ? " (由 --fdr 兼容映射，实际为候选级 FPR)" : "",
                    th, actualGe, minFit);
            minFit = th;
        } else {
            const size_t k = (size_t)(std::lower_bound(sc.begin(), sc.end(), minFit) - sc.begin());
            const double tailP = (double)(sc.size() - k) / (double)sc.size();
            fprintf(stderr, "[calib] 当前 -f %d 对应零假设实测 >= 比例 p=%.4g\n", minFit, tailP);
        }
    }
}

// ---------------------------------------------------------------- M1: 细胞器 9-mer 逐记录索引、三模式远场打分与反转零假设标定

enum class FarMode { Raw, Centered, Emp };

static FarMode parseFarMode(const std::string& s) {
    if (s == "centered") return FarMode::Centered;
    if (s == "emp") return FarMode::Emp;
    return FarMode::Raw;
}

static const char* farModeName(FarMode m) {
    switch (m) {
        case FarMode::Centered: return "centered";
        case FarMode::Emp:      return "emp";
        default:                return "raw";
    }
}

struct OrgRec {
    std::string name;
    std::vector<int8_t> seq;      // 原始正链 [0, len)
    std::vector<int8_t> rev;      // 原始反链 (revcomp, [0, len))
    std::vector<int8_t> scanFwd;  // 正链扫描视图（线性: PAD_N + seq + PAD_N; 环状 L>=105: 模循环 L+2*PAD+K-1）
    std::vector<int8_t> scanRev;  // 反链扫描视图（仅 query 需要）
    std::vector<int8_t> extFwd;   // 延伸视图（仅环状时保存 3*L 连续缓冲，线性为空直接用 seq）
    std::vector<int8_t> extRev;   // 反链延伸视图（仅环状 query 保存 3*L 连续缓冲）
    bool circular = false;

    int64_t len() const { return (int64_t)seq.size(); }
    int64_t validSeedCount() const {
        const int64_t L = len();
        if (L < ORG_SEED_K) return 0;
        return circular ? L : (L - ORG_SEED_K + 1);
    }
    bool isShortCircular() const {
        const int64_t L = len();
        return circular && L >= ORG_SEED_K && L < ORG_CORE_LEN;
    }
    const int8_t* rawData(uint8_t strand) const {
        return strand ? rev.data() : seq.data();
    }
    const int8_t* extData(uint8_t strand) const {
        if (circular) return strand ? extRev.data() : extFwd.data();
        return strand ? rev.data() : seq.data();
    }
    int64_t extLen(uint8_t strand) const {
        if (circular) return (int64_t)(strand ? extRev.size() : extFwd.size());
        return (int64_t)(strand ? rev.size() : seq.size());
    }
};

static std::vector<int8_t> makeLinearScanBuf(const std::vector<int8_t>& s) {
    std::vector<int8_t> out(s.size() + 2 * (size_t)PAD, (int8_t)-1);
    if (!s.empty()) std::memcpy(out.data() + PAD, s.data(), s.size());
    return out;
}

static std::vector<int8_t> makeCircularScanBuf(const std::vector<int8_t>& s) {
    const int64_t L = (int64_t)s.size();
    if (L < ORG_CORE_LEN) return makeLinearScanBuf(s); // L < 105 走专用无复用短环扫描
    const size_t total = (size_t)(L + 2 * PAD + ORG_SEED_K - 1);
    std::vector<int8_t> out(total, (int8_t)-1);
    for (size_t k = 0; k < total; ++k) {
        int64_t idx = ((int64_t)k - PAD) % L;
        if (idx < 0) idx += L;
        out[k] = s[(size_t)idx];
    }
    return out;
}

static std::vector<int8_t> makeCircularExtBuf(const std::vector<int8_t>& s) {
    const size_t L = s.size();
    std::vector<int8_t> out(L * 3);
    if (L > 0) {
        std::memcpy(out.data(), s.data(), L);
        std::memcpy(out.data() + L, s.data(), L);
        std::memcpy(out.data() + 2 * L, s.data(), L);
    }
    return out;
}

// 统一记录内 seed 计数 / 扫描（支持线性、环状 L>=105 及短环状 9<=L<105 无碱基复用）
template <class Fn>
static inline void countOrgRecSeeds(const OrgRec& rec, uint8_t strand, int64_t posLo, int64_t posHi,
                                    uint32_t mod, Fn&& fn) {
    const int64_t vc = rec.validSeedCount();
    posLo = std::max<int64_t>(0, posLo);
    posHi = std::min<int64_t>(vc, posHi);
    if (posLo >= posHi) return;
    if (rec.isShortCircular()) {
        const auto& s = strand ? rec.rev : rec.seq;
        const int64_t L = (int64_t)s.size();
        for (int64_t p = posLo; p < posHi; ++p) {
            uint32_t mer = 0;
            bool ok = true;
            for (int t = 0; t < ORG_SEED_K; ++t) {
                const int8_t b = s[(size_t)((p + t) % L)];
                if (b < 0) { ok = false; break; }
                mer = (mer << 2) | (uint32_t)b;
            }
            if (ok && seedSampled<false>(mer, mod)) fn(p);
        }
        return;
    }
    const ReadLayout rl{false, 0, 0};
    const auto& buf = strand ? rec.scanRev : rec.scanFwd;
    forEachSeedPos<ORG_SEED_K, false>(buf, PAD + posLo, PAD + posHi, rl, mod,
                                      [&](int64_t sPos) { fn(sPos - PAD); });
}

template <class Fn>
static inline void scanOrgRecSeeds(const OrgRec& rec, uint8_t strand, int64_t posLo, int64_t posHi,
                                   uint32_t mod, Fn&& fn) {
    const int64_t vc = rec.validSeedCount();
    posLo = std::max<int64_t>(0, posLo);
    posHi = std::min<int64_t>(vc, posHi);
    if (posLo >= posHi) return;
    if (rec.isShortCircular()) {
        // 短环状记录 (9 <= L < 105)：单侧最多取 floor((L-9)/2) bp，绝不重复使用同一碱基
        const auto& s = strand ? rec.rev : rec.seq;
        const int64_t L = (int64_t)s.size();
        const int maxFlank = (int)((L - ORG_SEED_K) / 2);
        const int nearLim = std::min(NEAR_LEN, maxFlank);
        auto cyc = [&](int64_t i) -> int8_t {
            int64_t x = i % L;
            if (x < 0) x += L;
            return s[(size_t)x];
        };
        for (int64_t p = posLo; p < posHi; ++p) {
            uint32_t mer = 0;
            bool ok = true;
            for (int t = 0; t < ORG_SEED_K; ++t) {
                const int8_t b = cyc(p + t);
                if (b < 0) { ok = false; break; }
                mer = (mer << 2) | (uint32_t)b;
            }
            if (!ok || !seedSampled<false>(mer, mod)) continue;

            uint32_t nL = 0, nR = 0, vL = 0, vR = 0;
            // 左近 [p - 16 .. p - 1]，仅距 seed 起点 <= maxFlank 者有效（即 t >= 16 - nearLim）
            for (int t = 0; t < NEAR_LEN; ++t) {
                const int distL = NEAR_LEN - t; // 16..1
                const int8_t bl = (distL <= nearLim) ? cyc(p - distL) : (int8_t)-1;
                nL <<= 2; vL <<= 2;
                if (bl >= 0) { nL |= (uint32_t)bl; vL |= 1u; }
                const int distR = t + 1;        // 1..16
                const int8_t br = (distR <= nearLim) ? cyc(p + ORG_SEED_K + t) : (int8_t)-1;
                nR <<= 2; vR <<= 2;
                if (br >= 0) { nR |= (uint32_t)br; vR |= 1u; }
            }
            uint64_t farL = 0, farR = 0;
            if (maxFlank >= NEAR_LEN + K3) {
                // 左远 3-mer 起点 [p - maxFlank .. p - NEAR_LEN - K3]
                for (int64_t j = p - maxFlank; j + K3 <= p - NEAR_LEN; ++j) {
                    int c = 0; bool g = true;
                    for (int t = 0; t < K3; ++t) {
                        const int8_t b = cyc(j + t);
                        if (b < 0) { g = false; break; }
                        c = (c << 2) | b;
                    }
                    if (g) farL |= 1ull << c;
                }
                // 右远 3-mer 起点 [p + K + NEAR_LEN .. p + K + maxFlank - K3]
                for (int64_t j = p + ORG_SEED_K + NEAR_LEN; j + K3 <= p + ORG_SEED_K + maxFlank; ++j) {
                    int c = 0; bool g = true;
                    for (int t = 0; t < K3; ++t) {
                        const int8_t b = cyc(j + t);
                        if (b < 0) { g = false; break; }
                        c = (c << 2) | b;
                    }
                    if (g) farR |= 1ull << c;
                }
            }
            Fp fp;
            fp.near64    = (uint64_t)nL | ((uint64_t)nR << 32);
            fp.nearValid = (uint64_t)vL | ((uint64_t)vR << 32);
            fp.farL      = farL;
            fp.farR      = farR;
            fn((uint32_t)p, mer, fp);
        }
        return;
    }
    const ReadLayout rl{false, 0, 0};
    const auto& buf = strand ? rec.scanRev : rec.scanFwd;
    scanSeeds<ORG_SEED_K, false>(buf, PAD + posLo, PAD + posHi, rl, mod,
                                 [&](uint64_t sPos, uint32_t mer, const Fp& fp) {
                                     fn((uint32_t)(sPos - (uint64_t)PAD), mer, fp);
                                 });
}

static std::vector<OrgRec> buildOrgRecs(const std::vector<FastaRec>& raw, bool circular, bool needRev) {
    std::vector<OrgRec> out;
    out.reserve(raw.size());
    for (const auto& r : raw) {
        OrgRec o;
        o.name = r.name;
        o.circular = circular;
        const size_t L = r.seq.size();
        o.seq.resize(L);
        const unsigned char* src = (const unsigned char*)r.seq.data();
        for (size_t i = 0; i < L; ++i) o.seq[i] = (int8_t)g_codeTab[src[i]];
        o.scanFwd = circular ? makeCircularScanBuf(o.seq) : makeLinearScanBuf(o.seq);
        if (circular && L > 0) o.extFwd = makeCircularExtBuf(o.seq);
        if (needRev) {
            o.rev.resize(L);
            for (size_t i = 0; i < L; ++i) {
                const int8_t b = o.seq[L - 1 - i];
                o.rev[i] = (b < 0) ? (int8_t)-1 : (int8_t)(3 - b);
            }
            o.scanRev = circular ? makeCircularScanBuf(o.rev) : makeLinearScanBuf(o.rev);
            if (circular && L > 0) o.extRev = makeCircularExtBuf(o.rev);
        }
        out.push_back(std::move(o));
    }
    return out;
}

static std::vector<OrgRec> makeReversedNonCompRecs(const std::vector<OrgRec>& recs) {
    // 仅逐记录逆序、不互补：保留完全一致的局部 AT/GC 自相关、拓扑与 9-mer/3-mer 组成，但消除真实同源性与 IR 对称
    std::vector<OrgRec> out;
    out.reserve(recs.size());
    for (const auto& r : recs) {
        OrgRec o;
        o.name = r.name;
        o.circular = r.circular;
        const size_t L = r.seq.size();
        o.seq.resize(L);
        for (size_t i = 0; i < L; ++i) o.seq[i] = r.seq[L - 1 - i];
        o.scanFwd = o.circular ? makeCircularScanBuf(o.seq) : makeLinearScanBuf(o.seq);
        out.push_back(std::move(o));
    }
    return out;
}

struct OrgEntry {
    uint32_t key;
    uint32_t rec;
    uint32_t pos;
    Fp fp;
};

struct OrgIndexStats {
    uint64_t totalSeeds = 0;
    uint32_t distinctKeys = 0;
    uint32_t bP50 = 0, bP95 = 0, bP99 = 0, bMax = 0;
    uint32_t cappedKeys = 0;
    uint64_t cappedEntries = 0;
};

struct OrgIndex {
    static constexpr uint32_t TABLE_N = 1u << (2 * ORG_SEED_K); // 262,144
    std::vector<OrgEntry> rawIdx;    // 全量索引（按 key, rec, pos 确定性排序）
    std::vector<OrgEntry> idx;       // 活跃查询条目（未限流时等于 rawIdx；stride/drop 后为紧凑表）
    std::vector<uint32_t> rStart;
    std::vector<uint32_t> rCount;
    std::vector<uint32_t> rTrueCount;
    std::array<double, K3N> p3{};
    OrgIndexStats stats{};

    bool build(const std::vector<OrgRec>& recs, int threads, uint32_t mod,
               int occCap, const std::string& occMode) {
        // 按每条记录的 0-based 有效起点 [0, validSeedCount()) 切分并行任务
        struct Task { uint32_t rec; int64_t lo, hi; };
        std::vector<Task> tasks;
        const int nt = std::max(1, threads);
        for (uint32_t ri = 0; ri < (uint32_t)recs.size(); ++ri) {
            const int64_t span = recs[ri].validSeedCount();
            if (span <= 0) continue;
            const int chunks = (span >= 4096) ? nt : 1;
            for (int c = 0; c < chunks; ++c) {
                const int64_t lo = span * c / chunks;
                const int64_t hi = span * (c + 1) / chunks;
                if (lo < hi) tasks.push_back({ri, lo, hi});
            }
        }
        if (tasks.empty()) return false;

        std::vector<int64_t> cnt(tasks.size(), 0), off(tasks.size() + 1, 0);
        {
            std::atomic<size_t> next{0};
            std::vector<std::thread> pool;
            auto runner = [&] {
                for (size_t ti; (ti = next.fetch_add(1)) < tasks.size();) {
                    const Task& tk = tasks[ti];
                    int64_t c = 0;
                    countOrgRecSeeds(recs[tk.rec], 0, tk.lo, tk.hi, mod, [&](int64_t) { ++c; });
                    cnt[ti] = c;
                }
            };
            const int nw = std::max(1, std::min(nt, (int)tasks.size()));
            for (int t = 1; t < nw; ++t) pool.emplace_back(runner);
            runner();
            for (auto& x : pool) x.join();
        }
        for (size_t ti = 0; ti < tasks.size(); ++ti) off[ti + 1] = off[ti] + cnt[ti];
        stats = {};
        stats.totalSeeds = (uint64_t)off.back();
        if (stats.totalSeeds == 0) return false;

        rawIdx.resize((size_t)stats.totalSeeds);
        std::vector<int64_t> written(tasks.size(), 0);
        {
            std::atomic<size_t> next{0};
            std::vector<std::thread> pool;
            auto runner = [&] {
                for (size_t ti; (ti = next.fetch_add(1)) < tasks.size();) {
                    const Task& tk = tasks[ti];
                    size_t w = (size_t)off[ti];
                    scanOrgRecSeeds(recs[tk.rec], 0, tk.lo, tk.hi, mod,
                        [&](uint32_t pos, uint32_t mer, const Fp& fp) {
                            rawIdx[w++] = {mer, tk.rec, pos, fp};
                        });
                    written[ti] = (int64_t)w - off[ti];
                }
            };
            const int nw = std::max(1, std::min(nt, (int)tasks.size()));
            for (int t = 1; t < nw; ++t) pool.emplace_back(runner);
            runner();
            for (auto& x : pool) x.join();
        }
        for (size_t ti = 0; ti < tasks.size(); ++ti) {
            if (written[ti] != cnt[ti]) {
                fprintf(stderr, "FATAL: OrgIndex count/fill mismatch task=%zu cnt=%lld written=%lld\n",
                        ti, (long long)cnt[ti], (long long)written[ti]);
                std::abort();
            }
        }

        // 确定性三级排序：(key, rec, pos)
        std::sort(rawIdx.begin(), rawIdx.end(), [](const OrgEntry& a, const OrgEntry& b) {
            if (a.key != b.key) return a.key < b.key;
            if (a.rec != b.rec) return a.rec < b.rec;
            return a.pos < b.pos;
        });

        // 统计全基因组 3-mer 边缘出现概率（供 FarMode::Emp 使用）
        std::array<uint64_t, K3N> bitCnt{};
        for (const auto& e : rawIdx) {
            uint64_t m = e.fp.farL;
            while (m) { bitCnt[(size_t)__builtin_ctzll(m)]++; m &= m - 1; }
            m = e.fp.farR;
            while (m) { bitCnt[(size_t)__builtin_ctzll(m)]++; m &= m - 1; }
        }
        const double denom = std::max(1.0, 2.0 * (double)rawIdx.size());
        for (int k = 0; k < K3N; ++k) {
            p3[(size_t)k] = std::clamp((double)bitCnt[(size_t)k] / denom, 0.005, 0.995);
        }

        // 构建活跃查询表与真实桶频次
        rStart.assign(TABLE_N, 0);
        rCount.assign(TABLE_N, 0);
        rTrueCount.assign(TABLE_N, 0);
        idx.clear();
        idx.reserve(rawIdx.size());
        std::vector<uint32_t> occs;
        occs.reserve(65536);
        const bool dropMode = (occMode == "drop");

        for (size_t i = 0; i < rawIdx.size();) {
            size_t j = i;
            while (j < rawIdx.size() && rawIdx[j].key == rawIdx[i].key) ++j;
            const uint32_t c = (uint32_t)(j - i);
            const uint32_t key = rawIdx[i].key;
            rTrueCount[key] = c;
            occs.push_back(c);
            const uint32_t st = (uint32_t)idx.size();
            if (occCap > 0 && c > (uint32_t)occCap) {
                ++stats.cappedKeys;
                if (dropMode) {
                    stats.cappedEntries += c;
                    rStart[key] = st;
                    rCount[key] = 0;
                } else {
                    // stride：按确定性均匀步长跨位置抽样，避免前缀偏斜
                    const uint32_t keep = (uint32_t)occCap;
                    stats.cappedEntries += (c - keep);
                    rStart[key] = st;
                    rCount[key] = keep;
                    for (uint32_t k = 0; k < keep; ++k) {
                        const size_t pick = i + (size_t)(((uint64_t)k * (uint64_t)c) / (uint64_t)keep);
                        idx.push_back(rawIdx[pick]);
                    }
                }
            } else {
                rStart[key] = st;
                rCount[key] = c;
                idx.insert(idx.end(), rawIdx.begin() + (long)i, rawIdx.begin() + (long)j);
            }
            i = j;
        }
        stats.distinctKeys = (uint32_t)occs.size();
        if (!occs.empty()) {
            std::sort(occs.begin(), occs.end());
            auto pct = [&](double p) -> uint32_t {
                return occs[(size_t)(p * (double)(occs.size() - 1))];
            };
            stats.bP50 = pct(0.50);
            stats.bP95 = pct(0.95);
            stats.bP99 = pct(0.99);
            stats.bMax = occs.back();
        }
        return true;
    }
};

struct OrgCalib {
    FarMode farMode = FarMode::Raw;
    bool    onesided = false;
    double  onesidedAlpha = 1.41421356;
    int     minNearValid = 0;
    double  wN = 1.0, wF = 1.0;

    // 各分量零分布均值/标准差（由完整阴性配对无排序计算）
    double muNL = 4.0, sdNL = 1.73;
    double muNR = 4.0, sdNR = 1.73;
    double muFL = 9.0, sdFL = 2.20;
    double muFR = 9.0, sdFR = 2.20;
    // 合成原始分 zRaw 的整体标准化参数（令 -f 300 严格对应综合零分布 +3.0σ）
    double muTot = 0.0, sdTot = 1.0;

    // FarMode::Emp 的 8-bit 查表（8 KB 驻留 L1）
    std::array<double, K3N> p3{};
    std::array<double, K3N> w3{};
    float lutW[8][256]{};
    float lutExp[8][256]{};

    void initEmpLut(const std::array<double, K3N>& probs) {
        p3 = probs;
        for (int k = 0; k < K3N; ++k) {
            const double pk = std::clamp(p3[(size_t)k], 0.005, 0.995);
            p3[(size_t)k] = pk;
            w3[(size_t)k] = -std::log2(pk);
        }
        for (int b = 0; b < 8; ++b) {
            for (int mask = 0; mask < 256; ++mask) {
                double sw = 0.0, se = 0.0;
                for (int bit = 0; bit < 8; ++bit) {
                    if (mask & (1 << bit)) {
                        const int k = b * 8 + bit;
                        sw += w3[(size_t)k];
                        se += w3[(size_t)k] * p3[(size_t)k];
                    }
                }
                lutW[b][mask] = (float)sw;
                lutExp[b][mask] = (float)se;
            }
        }
    }

    inline double sumLutW(uint64_t m) const {
        return (double)lutW[0][m & 255u] + (double)lutW[1][(m >> 8) & 255u]
             + (double)lutW[2][(m >> 16) & 255u] + (double)lutW[3][(m >> 24) & 255u]
             + (double)lutW[4][(m >> 32) & 255u] + (double)lutW[5][(m >> 40) & 255u]
             + (double)lutW[6][(m >> 48) & 255u] + (double)lutW[7][(m >> 56) & 255u];
    }

    inline double sumLutExp(uint64_t m) const {
        return (double)lutExp[0][m & 255u] + (double)lutExp[1][(m >> 8) & 255u]
             + (double)lutExp[2][(m >> 16) & 255u] + (double)lutExp[3][(m >> 24) & 255u]
             + (double)lutExp[4][(m >> 32) & 255u] + (double)lutExp[5][(m >> 40) & 255u]
             + (double)lutExp[6][(m >> 48) & 255u] + (double)lutExp[7][(m >> 56) & 255u];
    }

    inline double farScore(uint64_t a, uint64_t b) const {
        if (farMode == FarMode::Raw) {
            return (double)__builtin_popcountll(a & b);
        } else if (farMode == FarMode::Centered) {
            const int cab = __builtin_popcountll(a & b);
            const int ca = __builtin_popcountll(a);
            const int cb = __builtin_popcountll(b);
            return (double)cab - ((double)ca * (double)cb) / 64.0;
        } else {
            return sumLutW(a & b) - 0.5 * (sumLutExp(a) + sumLutExp(b));
        }
    }

    inline double evalZRaw(int mL, int vL, int mR, int vR, double fL, double fR) const {
        const double sNL = (vL >= 4) ? (16.0 * (double)mL / (double)vL) : muNL;
        const double sNR = (vR >= 4) ? (16.0 * (double)mR / (double)vR) : muNR;
        const double zNL = (sNL - muNL) / sdNL;
        const double zNR = (sNR - muNR) / sdNR;
        const double zFL = (fL - muFL) / sdFL;
        const double zFR = (fR - muFR) / sdFR;
        const double zBoth = wN * (zNL + zNR) + wF * (zFL + zFR);
        if (!onesided) return zBoth;
        const double zL = onesidedAlpha * (wN * zNL + wF * zFL);
        const double zR = onesidedAlpha * (wN * zNR + wF * zFR);
        return std::max({zBoth, zL, zR});
    }

    inline int fit(const Fp& a, const Fp& b) const {
        int mL = 0, vL = 0, mR = 0, vR = 0;
        nearStatsLR(a, b, mL, vL, mR, vR);
        if (vL + vR < minNearValid) return INT_MIN;
        const double fL = farScore(a.farL, b.farL);
        const double fR = farScore(a.farR, b.farR);
        const double zRaw = evalZRaw(mL, vL, mR, vR, fL, fR);
        return (int)std::lround(100.0 * (zRaw - muTot) / sdTot);
    }
};

static void computeMeanSdDbl(const std::vector<double>& v, double& mean, double& sd) {
    if (v.size() < 8) return;
    double m = 0.0;
    for (double x : v) m += x;
    m /= (double)v.size();
    double var = 0.0;
    for (double x : v) { const double d = x - m; var += d * d; }
    var /= (double)v.size();
    mean = m;
    sd = (var > 1e-18) ? std::sqrt(var) : 1.0;
}

static bool runOrgCalib(const std::vector<OrgRec>& refRecs, const std::vector<OrgRec>& qryRecs,
                        const OrgIndex& refIdx, const Opt& opt, OrgCalib& cal, int& minFit) {
    cal.farMode = parseFarMode(opt.farMode);
    cal.onesided = opt.onesided;
    cal.onesidedAlpha = opt.onesidedAlpha;
    cal.minNearValid = opt.minNearValid;
    cal.wN = opt.wN;
    cal.wF = opt.wF;
    cal.initEmpLut(refIdx.p3);

    // 构造反转（非互补）Ref 索引用于控制共享 9-mer 局部组成且无同源污染的阴性标定
    const auto revRefRecs = makeReversedNonCompRecs(refRecs);
    const int effOccCap = opt.occCapSet ? opt.occCap : 0;
    OrgIndex revIdx;
    if (!revIdx.build(revRefRecs, opt.threads, opt.seedMod, effOccCap, opt.occMode)) {
        fprintf(stderr, "[calib] WARN: rev(Ref) 无有效 9-mer，回退默认零假设参数\n");
        return false;
    }

    // 目标样本量按 FPR 尾部精度动态扩大，保证高置信尾部样本数 >= 150（上限 600,000）
    const double targetTail = (opt.fprSet && opt.fpr > 0.0) ? opt.fpr : 1e-3;
    const size_t nTarget = (size_t)std::clamp<uint64_t>(
        (uint64_t)std::ceil(150.0 / std::max(targetTail, 1e-4)), 200000ull, 600000ull);
    // 仅依赖真实共享 9-mer 阴性对达到高置信估计所需的最小对数（至少 50 个目标尾样本且 >= 2,000 对）
    const size_t minSharedReliable = (size_t)std::max<uint64_t>(
        2000ull, (uint64_t)std::ceil(50.0 / std::max(targetTail, 1e-4)));

    struct NegSample { int mL, vL, mR, vR; double fL, fR; };
    std::vector<NegSample> neg;
    neg.reserve(nTarget);

    // 1) 在全部 query 记录及双链上，查询 rev(Ref) 的真实共享 9-mer 桶并做蓄水池均匀抽样
    uint64_t totalRevSharedPairs = 0;
    uint64_t rngState = 0x9e3779b97f4a7c15ull;
    auto nextRng = [&]() -> uint64_t {
        rngState ^= rngState << 13;
        rngState ^= rngState >> 7;
        rngState ^= rngState << 17;
        return rngState;
    };
    std::vector<Fp> qSampleFps;
    qSampleFps.reserve(65536);
    uint64_t totalQSeeds = 0;

    for (uint32_t qi = 0; qi < (uint32_t)qryRecs.size(); ++qi) {
        const int64_t vc = qryRecs[qi].validSeedCount();
        if (vc <= 0) continue;
        for (uint8_t strand = 0; strand < 2; ++strand) {
            scanOrgRecSeeds(qryRecs[qi], strand, 0, vc, opt.seedMod,
                [&](uint32_t, uint32_t mer, const Fp& fp) {
                    ++totalQSeeds;
                    if (qSampleFps.size() < 65536) {
                        qSampleFps.push_back(fp);
                    } else {
                        const uint64_t r = nextRng() % totalQSeeds;
                        if (r < 65536) qSampleFps[(size_t)r] = fp;
                    }
                    const uint32_t st = revIdx.rStart[mer], cnt = revIdx.rCount[mer];
                    if (!cnt) return;
                    for (uint32_t t = 0; t < cnt; ++t) {
                        const Fp& rf = revIdx.idx[st + t].fp;
                        int mL = 0, vL = 0, mR = 0, vR = 0;
                        nearStatsLR(fp, rf, mL, vL, mR, vR);
                        if (vL + vR < opt.minNearValid) continue;
                        ++totalRevSharedPairs;
                        if (neg.size() < nTarget) {
                            neg.push_back({mL, vL, mR, vR, cal.farScore(fp.farL, rf.farL),
                                           cal.farScore(fp.farR, rf.farR)});
                        } else {
                            const uint64_t r = nextRng() % totalRevSharedPairs;
                            if (r < nTarget) {
                                neg[(size_t)r] = {mL, vL, mR, vR, cal.farScore(fp.farL, rf.farL),
                                                  cal.farScore(fp.farR, rf.farR)};
                            }
                        }
                    }
                });
        }
    }

    const size_t sharedUsed = neg.size();
    size_t suppUsed = 0;
    const char* calibSource = "shared_only";
    const char* calibConf   = "HIGH";

    // 2) 条件分布优先原则（R2）：
    //    - 若真实共享 9-mer 阴性对 >= minSharedReliable：纯用真实共享对（绝不掺入合成补样污染右尾）；
    //    - 若 500 <= sharedUsed < minSharedReliable：仍保持纯条件共享对（无偏，但显式标 LOW_CONFIDENCE）；
    //    - 仅当 sharedUsed < 500（极短序列或超高 --mod）时，采用均匀非回文抽样补足至 20,000 对并标 LOW_CONFIDENCE。
    if (sharedUsed >= minSharedReliable) {
        calibSource = "shared_only";
        calibConf   = "HIGH";
    } else if (sharedUsed >= 500) {
        calibSource = "shared_small";
        calibConf   = "LOW_CONFIDENCE";
    } else {
        calibSource = "supplemented";
        calibConf   = "LOW_CONFIDENCE";
        const size_t suppGoal = std::min<size_t>(nTarget, 20000);
        if (neg.size() < suppGoal && !qSampleFps.empty() && !revIdx.rawIdx.empty()) {
            const size_t need = suppGoal - neg.size();
            for (size_t k = 0; k < need; ++k) {
                const Fp& qf = qSampleFps[(size_t)(nextRng() % qSampleFps.size())];
                const Fp& rf = revIdx.rawIdx[(size_t)(nextRng() % revIdx.rawIdx.size())].fp;
                int mL = 0, vL = 0, mR = 0, vR = 0;
                nearStatsLR(qf, rf, mL, vL, mR, vR);
                if (vL + vR < opt.minNearValid) continue;
                neg.push_back({mL, vL, mR, vR, cal.farScore(qf.farL, rf.farL),
                               cal.farScore(qf.farR, rf.farR)});
                ++suppUsed;
            }
        }
    }

    if (neg.size() < 16) {
        fprintf(stderr, "[calib] WARN: 阴性样本不足 (n=%zu)，回退默认零假设参数\n", neg.size());
        return false;
    }

    // 完整配对分量估计（不排序原数组）
    std::vector<double> sNL, sNR, sFL, sFR;
    sNL.reserve(neg.size()); sNR.reserve(neg.size());
    sFL.reserve(neg.size()); sFR.reserve(neg.size());
    for (const auto& s : neg) {
        if (s.vL >= 4) sNL.push_back(16.0 * (double)s.mL / (double)s.vL);
        if (s.vR >= 4) sNR.push_back(16.0 * (double)s.mR / (double)s.vR);
        sFL.push_back(s.fL);
        sFR.push_back(s.fR);
    }
    computeMeanSdDbl(sNL, cal.muNL, cal.sdNL);
    computeMeanSdDbl(sNR, cal.muNR, cal.sdNR);
    computeMeanSdDbl(sFL, cal.muFL, cal.sdFL);
    computeMeanSdDbl(sFR, cal.muFR, cal.sdFR);

    // 合成原始分 zRaw 的整体均值与标准差（保持每个配对完整对应）
    std::vector<double> zRaws(neg.size());
    for (size_t i = 0; i < neg.size(); ++i) {
        const auto& s = neg[i];
        zRaws[i] = cal.evalZRaw(s.mL, s.vL, s.mR, s.vR, s.fL, s.fR);
    }
    computeMeanSdDbl(zRaws, cal.muTot, cal.sdTot);

    std::vector<int> sc(neg.size());
    for (size_t i = 0; i < neg.size(); ++i) {
        sc[i] = (int)std::lround(100.0 * (zRaws[i] - cal.muTot) / cal.sdTot);
    }
    std::sort(sc.begin(), sc.end());
    auto q = [&](double p) -> int {
        const size_t i = (size_t)(std::clamp(p, 0.0, 1.0) * (double)(sc.size() - 1));
        return sc[std::min(i, sc.size() - 1)];
    };
    auto tailCnt = [&](int th) -> size_t {
        return (size_t)(sc.end() - std::lower_bound(sc.begin(), sc.end(), th));
    };

    fprintf(stderr,
            "[calib] far=%s onesided=%d(a=%.2f) | rev(Ref) 阴性样本 n=%zu (共享9-mer=%zu 密度补样=%zu, 完整共享对=%llu)\n",
            farModeName(cal.farMode), (int)cal.onesided, cal.onesidedAlpha,
            neg.size(), sharedUsed, suppUsed, (unsigned long long)totalRevSharedPairs);
    fprintf(stderr,
            "[calib] 分量: nearL=%.2f±%.2f nearR=%.2f±%.2f | farL=%.2f±%.2f farR=%.2f±%.2f | zRaw=%.2f±%.2f\n",
            cal.muNL, cal.sdNL, cal.muNR, cal.sdNR, cal.muFL, cal.sdFL, cal.muFR, cal.sdFR,
            cal.muTot, cal.sdTot);
    const int q50 = q(0.50), q95 = q(0.95), q99 = q(0.99), q999 = q(0.999), q9999 = q(0.9999);
    fprintf(stderr,
            "[calib] 标准化分位(100·z): p50=%d p95=%d p99=%d(n>=%zu) p99.9=%d(n>=%zu) p99.99=%d(n>=%zu) max=%d\n",
            q50, q95, q99, tailCnt(q99), q999, tailCnt(q999), q9999, tailCnt(q9999), sc.back());

    if (opt.fprSet && opt.fpr > 0.0) {
        const int th = q(1.0 - opt.fpr);
        const size_t geN = tailCnt(th);
        const double pHat = (double)geN / (double)sc.size();
        const double se = std::sqrt(pHat * (1.0 - pHat) / (double)sc.size());
        fprintf(stderr,
                "[calib] --fpr %g%s -> -f %d (含同分实测 >= 比例 %.5g ± %.2g [95%%], 尾样本=%zu)\n",
                opt.fpr, opt.legacyFdrAlias ? " (由 --fdr 兼容映射，实际为候选级 FPR)" : "",
                th, pHat, 1.96 * se, geN);
        minFit = th;
    } else {
        const size_t geN = tailCnt(minFit);
        const double pHat = (double)geN / (double)sc.size();
        const double se = std::sqrt(pHat * (1.0 - pHat) / (double)sc.size());
        fprintf(stderr,
                "[calib] 当前 -f %d 对应阴性实测 >= 比例 %.5g ± %.2g [95%%] (尾样本=%zu/%zu)\n",
                minFit, pHat, 1.96 * se, geN, sc.size());
    }

    // 在完整 rev(Ref) 阴性搜索上报告最终阈值处的全基因组假阳性对数
    uint64_t fullRevFp = 0;
    for (uint32_t qi = 0; qi < (uint32_t)qryRecs.size(); ++qi) {
        const int64_t vc = qryRecs[qi].validSeedCount();
        if (vc <= 0) continue;
        for (uint8_t strand = 0; strand < 2; ++strand) {
            scanOrgRecSeeds(qryRecs[qi], strand, 0, vc, opt.seedMod,
                [&](uint32_t, uint32_t mer, const Fp& fp) {
                    const uint32_t st = revIdx.rStart[mer], cnt = revIdx.rCount[mer];
                    for (uint32_t t = 0; t < cnt; ++t) {
                        if (cal.fit(fp, revIdx.idx[st + t].fp) >= minFit) ++fullRevFp;
                    }
                });
        }
    }
    const double fullRevFpr = totalRevSharedPairs ? (double)fullRevFp / (double)totalRevSharedPairs : 0.0;
    const double fprRatio = (opt.fprSet && opt.fpr > 0.0) ? (fullRevFpr / opt.fpr) : 1.0;
    fprintf(stderr, "[calib] 完整 rev(Ref) 阴性全搜误报: %llu / %llu 对 (实测 FPR=%.5g)\n",
            (unsigned long long)fullRevFp, (unsigned long long)totalRevSharedPairs, fullRevFpr);
    fprintf(stderr,
            "[calib] confidence=%s source=%s sharedPairs=%llu suppPairs=%zu minReliable=%zu targetFPR=%g fullRevFPR=%.6g ratio=%.3f\n",
            calibConf, calibSource, (unsigned long long)totalRevSharedPairs, suppUsed,
            minSharedReliable, (opt.fprSet && opt.fpr > 0.0) ? opt.fpr : 0.0, fullRevFpr, fprRatio);
    if (strcmp(calibConf, "LOW_CONFIDENCE") == 0) {
        fprintf(stderr,
                "[calib] WARN: LOW_CONFIDENCE 真实共享 9-mer 阴性对 (%llu) 少于目标尾部高置信门限 (%zu)，短基因组建议核查实测 fullRevFPR 或显式指定 -f\n",
                (unsigned long long)totalRevSharedPairs, minSharedReliable);
    }
    return true;
}

struct OrgCand {
    uint32_t qrec;
    uint32_t qpos;   // 当前 strand 坐标系下的 0-based 起点
    uint32_t rrec;
    uint32_t rpos;   // ref 正链 0-based 起点
    int32_t  fit;
    uint8_t  strand; // 0='+', 1='-'
};

struct CandStats {
    uint64_t qSeeds = 0;
    uint64_t rawPairs = 0;
    uint64_t selfExcluded = 0;
    uint64_t passFit = 0;
    uint64_t topkDropped = 0;
    uint64_t kept = 0;
};

static std::vector<OrgCand> collectOrgCandidates(const std::vector<OrgRec>& qryRecs,
                                                 const OrgIndex& refIdx,
                                                 const OrgCalib& cal,
                                                 const Opt& opt,
                                                 int minFit,
                                                 CandStats& stOut) {
    struct Task { uint32_t qrec; uint8_t strand; int64_t lo, hi; };
    std::vector<Task> tasks;
    const int nt = std::max(1, opt.threads);
    for (uint32_t qi = 0; qi < (uint32_t)qryRecs.size(); ++qi) {
        const int64_t span = qryRecs[qi].validSeedCount();
        if (span <= 0) continue;
        for (uint8_t strand = 0; strand < 2; ++strand) {
            const int chunks = (span >= 4096) ? std::max(1, (nt + 1) / 2) : 1;
            for (int c = 0; c < chunks; ++c) {
                const int64_t lo = span * c / chunks;
                const int64_t hi = span * (c + 1) / chunks;
                if (lo < hi) tasks.push_back({qi, strand, lo, hi});
            }
        }
    }

    std::vector<std::vector<OrgCand>> perTask(tasks.size());
    std::vector<CandStats> perStats(tasks.size());

    {
        std::atomic<size_t> next{0};
        std::vector<std::thread> pool;
        auto runner = [&] {
            std::vector<OrgCand> seedBuf;
            seedBuf.reserve(64);
            for (size_t ti; (ti = next.fetch_add(1)) < tasks.size();) {
                const Task& tk = tasks[ti];
                const OrgRec& qr = qryRecs[tk.qrec];
                auto& out = perTask[ti];
                out.reserve(4096);
                CandStats cs{};
                scanOrgRecSeeds(qr, tk.strand, tk.lo, tk.hi, opt.seedMod,
                    [&](uint32_t qp, uint32_t mer, const Fp& fp) {
                        ++cs.qSeeds;
                        const uint32_t st = refIdx.rStart[mer];
                        const uint32_t cnt = refIdx.rCount[mer];
                        if (!cnt) return;
                        seedBuf.clear();
                        for (uint32_t k = 0; k < cnt; ++k) {
                            const OrgEntry& e = refIdx.idx[st + k];
                            // 自比对主对角线排除置于打分与 topK 限流之前（支持环状最短环距）
                            if (opt.selfMode && !tk.strand && e.rec == tk.qrec) {
                                int64_t dist = std::llabs((int64_t)e.pos - (int64_t)qp);
                                if (qr.circular && qr.len() > 0) dist = std::min(dist, qr.len() - dist);
                                if (dist < opt.selfDiag) {
                                    ++cs.selfExcluded;
                                    continue;
                                }
                            }
                            ++cs.rawPairs;
                            const int fit = cal.fit(fp, e.fp);
                            if (fit < minFit) continue;
                            ++cs.passFit;
                            seedBuf.push_back({tk.qrec, qp, e.rec, e.pos, (int32_t)fit, tk.strand});
                        }
                        if (opt.seedTopK > 0 && (int)seedBuf.size() > opt.seedTopK) {
                            std::sort(seedBuf.begin(), seedBuf.end(), [](const OrgCand& a, const OrgCand& b) {
                                if (a.fit != b.fit) return a.fit > b.fit;
                                if (a.rrec != b.rrec) return a.rrec < b.rrec;
                                return a.rpos < b.rpos;
                            });
                            cs.topkDropped += (uint64_t)(seedBuf.size() - (size_t)opt.seedTopK);
                            seedBuf.resize((size_t)opt.seedTopK);
                        }
                        cs.kept += (uint64_t)seedBuf.size();
                        out.insert(out.end(), seedBuf.begin(), seedBuf.end());
                    });
                perStats[ti] = cs;
            }
        };
        const int nw = std::max(1, std::min(nt, (int)tasks.size()));
        for (int t = 1; t < nw; ++t) pool.emplace_back(runner);
        if (!tasks.empty()) runner();
        for (auto& x : pool) x.join();
    }

    stOut = {};
    size_t totalKept = 0;
    for (size_t ti = 0; ti < tasks.size(); ++ti) {
        stOut.qSeeds += perStats[ti].qSeeds;
        stOut.rawPairs += perStats[ti].rawPairs;
        stOut.selfExcluded += perStats[ti].selfExcluded;
        stOut.passFit += perStats[ti].passFit;
        stOut.topkDropped += perStats[ti].topkDropped;
        stOut.kept += perStats[ti].kept;
        totalKept += perTask[ti].size();
    }
    std::vector<OrgCand> all;
    all.reserve(totalKept);
    for (auto& v : perTask) { all.insert(all.end(), v.begin(), v.end()); std::vector<OrgCand>().swap(v); }
    // 确定性排序：(fit 降序, rrec, rpos, qrec, qpos, strand) 保证任意线程数输出完全一致
    std::sort(all.begin(), all.end(), [](const OrgCand& a, const OrgCand& b) {
        if (a.fit != b.fit) return a.fit > b.fit;
        if (a.rrec != b.rrec) return a.rrec < b.rrec;
        if (a.rpos != b.rpos) return a.rpos < b.rpos;
        if (a.qrec != b.qrec) return a.qrec < b.qrec;
        if (a.qpos != b.qpos) return a.qpos < b.qpos;
        return a.strand < b.strand;
    });
    return all;
}

// ---------------------------------------------------------------- M2: 105 bp 核心校验 + 双段仿射 Gotoh 双向 Z-drop 延伸 + 纯 indel 桥接

struct AlignParams {
    int32_t match    = 2;
    int32_t mismatch = 3;   // 正值，错配扣分 -mismatch
    int32_t o1       = 4;   // 短空位开启罚分
    int32_t e1       = 2;   // 短空位延伸罚分
    int32_t o2       = 24;  // 长空位开启罚分
    int32_t e2       = 1;   // 长空位延伸罚分（亦用于 ksw2 风格 Z-drop）
    int32_t zdrop    = 120; // <=0 表示关闭 Z-drop（全矩阵对拍用）
    int32_t maxBand  = 512; // 反对角线半带宽上限（实际覆盖净偏移最大约 2*maxBand）
    int32_t coreBand = 16;  // 105 bp 核心边缘搜索半带

    inline int32_t sub(int8_t a, int8_t b) const {
        return baseEq(a, b) ? match : -mismatch;
    }
    inline int32_t gapPenalty(int32_t k) const {
        if (k <= 0) return 0;
        const int32_t p1 = o1 + k * e1;
        const int32_t p2 = o2 + k * e2;
        return std::min(p1, p2);
    }
};

static inline AlignParams alignParamsFromOpt(const Opt& opt) {
    AlignParams ap;
    ap.match    = opt.matchScore;
    ap.mismatch = opt.mismatchPen;
    ap.o1       = opt.gapOpen1;
    ap.e1       = opt.gapExt1;
    ap.o2       = opt.gapOpen2;
    ap.e2       = opt.gapExt2;
    ap.zdrop    = opt.zdrop;
    ap.maxBand  = std::max(16, opt.maxBand);
    ap.coreBand = 16;
    if (ap.e2 > ap.e1) { std::swap(ap.o1, ap.o2); std::swap(ap.e1, ap.e2); }
    return ap;
}

struct CigarOp {
    uint32_t len;
    char op; // '=', 'X', 'I', 'D'
};

static inline void pushCigar(std::vector<CigarOp>& out, char op, uint32_t len = 1) {
    if (len == 0) return;
    if (!out.empty() && out.back().op == op) out.back().len += len;
    else out.push_back({len, op});
}

static inline void appendCigar(std::vector<CigarOp>& dst, const std::vector<CigarOp>& src) {
    for (const auto& c : src) pushCigar(dst, c.op, c.len);
}

static std::string formatCigar(const std::vector<CigarOp>& ops, bool collapseM) {
    std::string s;
    s.reserve(ops.size() * 4);
    if (!collapseM) {
        for (const auto& c : ops) {
            s += std::to_string(c.len);
            s.push_back(c.op);
        }
    } else {
        char cur = 0;
        uint32_t run = 0;
        for (const auto& c : ops) {
            const char mapped = (c.op == '=' || c.op == 'X') ? 'M' : c.op;
            if (mapped == cur) {
                run += c.len;
            } else {
                if (run > 0) { s += std::to_string(run); s.push_back(cur); }
                cur = mapped;
                run = c.len;
            }
        }
        if (run > 0) { s += std::to_string(run); s.push_back(cur); }
    }
    return s;
}

struct CigarReplayResult {
    bool    ok      = false;
    int64_t rSpan   = 0;
    int64_t qSpan   = 0;
    int64_t matches = 0;
    int64_t alen    = 0;
    int32_t score   = 0;
};

static CigarReplayResult replayCigar(const int8_t* refSeq, int64_t rLen, int64_t rStart,
                                     const int8_t* qrySeq, int64_t qLen, int64_t qStart,
                                     const std::vector<CigarOp>& ops, const AlignParams& ap) {
    CigarReplayResult res;
    int64_t r = rStart, q = qStart;
    int32_t score = 0;
    int64_t matches = 0, alen = 0;
    for (size_t idx = 0; idx < ops.size(); ) {
        const char op = ops[idx].op;
        uint64_t run = 0;
        while (idx < ops.size() && ops[idx].op == op) { run += ops[idx].len; ++idx; }
        if (op == '=' || op == 'X') {
            if (r < 0 || q < 0 || r + (int64_t)run > rLen || q + (int64_t)run > qLen) return res;
            for (uint64_t k = 0; k < run; ++k) {
                const bool eq = baseEq(refSeq[r], qrySeq[q]);
                if ((op == '=' && !eq) || (op == 'X' && eq)) return res;
                if (eq) { ++matches; score += ap.match; }
                else { score -= ap.mismatch; }
                ++r; ++q;
            }
            alen += (int64_t)run;
        } else if (op == 'I') {
            if (q < 0 || q + (int64_t)run > qLen) return res;
            score -= ap.gapPenalty((int32_t)run);
            q += (int64_t)run;
            alen += (int64_t)run;
        } else if (op == 'D') {
            if (r < 0 || r + (int64_t)run > rLen) return res;
            score -= ap.gapPenalty((int32_t)run);
            r += (int64_t)run;
            alen += (int64_t)run;
        } else {
            return res;
        }
    }
    res.ok = true;
    res.rSpan = r - rStart;
    res.qSpan = q - qStart;
    res.matches = matches;
    res.alen = alen;
    res.score = score;
    return res;
}

// 单向（向左或向右）指针适配器：step = +1 正向，step = -1 反向，零子串拷贝
struct SeqView {
    const int8_t* ptr = nullptr;
    int32_t len = 0;
    int32_t step = 1; // +1 或 -1
    inline int8_t at(int32_t idx) const { return ptr[(int64_t)idx * (int64_t)step]; }
};

// 反对角线波前双段仿射 Gotoh 引擎：
//   - 支持在 rPause 暂停校验 105 bp 核心边缘，并完整保留 5 状态 (H, E1, F1, E2, F2) 续跑延伸
//   - 支持自适应带中心漂移（跨越 200+ bp 纯 indel）与 ksw2 风格 E2 Z-drop
//   - 支持初始空位续接（--frozen-core 跨边界无双倍开空位）
struct GotohWavefront {
    static constexpr int32_t NEG = -1000000000;

    struct DiagMeta {
        int32_t  iLo = 0;
        int32_t  iHi = -1;
        uint64_t tbOff = 0;
    };

    struct Layer {
        int32_t iLo = 0;
        int32_t iHi = -1;
        std::vector<int32_t> H, E1, F1, E2, F2;
        void resize(int32_t lo, int32_t hi) {
            iLo = lo; iHi = hi;
            const size_t w = (hi >= lo) ? (size_t)(hi - lo + 1) : 0;
            H.resize(w); E1.resize(w); F1.resize(w); E2.resize(w); F2.resize(w);
        }
    };

    SeqView A, B;
    AlignParams ap;
    int32_t rCur = 0;
    bool stopped = false;
    bool zdropTriggered = false;

    // 全局最佳锚定前缀终点
    int32_t bestScore = 0;
    int32_t bestI = 0;
    int32_t bestJ = 0;

    // 核心边缘最佳点（i == coreTargetR || j == coreTargetQ 且 |i - j| <= coreBand）
    int32_t coreTargetR = 0;
    int32_t coreTargetQ = 0;
    bool    coreReached = false;
    int32_t coreScore   = NEG;
    int32_t coreI       = 0;
    int32_t coreJ       = 0;

    // 端到端全局终点（仅当 (la, lb) 可达时有效）
    bool    endReached  = false;
    int32_t endScore    = NEG;

    int32_t prevCenterI = 0;
    Layer prev2, prev1, cur;
    std::vector<DiagMeta> meta;
    std::vector<uint8_t> tbBuf;
    size_t peakTbBytes = 0;
    bool telemetryEnabled = false;
    mutable uint64_t telemetryDpCells = 0;
    mutable uint64_t telemetryTraceCols = 0;
    mutable uint64_t telemetryTraceCalls = 0;
    mutable uint64_t telemetryMaxDiagWidth = 0;
    mutable double telemetryDpMs = 0.0;
    mutable double telemetryTraceMs = 0.0;

    // initGapType: 0=无, 1='I'(query 插入延续), 2='D'(query 缺失延续); initGapLen=已有连续空位长度
    void init(const SeqView& a, const SeqView& b, const AlignParams& params,
              int32_t cTargetR, int32_t cTargetQ,
              int initGapType = 0, int32_t initGapLen = 0) {
        A = a; B = b; ap = params;
        rCur = 0;
        stopped = false;
        zdropTriggered = false;
        bestScore = 0; bestI = 0; bestJ = 0;
        coreTargetR = std::min(cTargetR, A.len);
        coreTargetQ = std::min(cTargetQ, B.len);
        coreReached = (coreTargetR == 0 || coreTargetQ == 0);
        coreScore = coreReached ? 0 : NEG;
        coreI = 0; coreJ = 0;
        endReached = (A.len == 0 && B.len == 0);
        endScore = endReached ? 0 : NEG;
        prevCenterI = 0;

        meta.clear();
        tbBuf.clear();
        prev2.resize(0, -1);
        prev1.resize(0, 0);
        prev1.H[0] = 0;
        prev1.E1[0] = prev1.F1[0] = prev1.E2[0] = prev1.F2[0] = NEG;
        if (initGapType == 1 && initGapLen > 0) {
            const int32_t cCore = ap.gapPenalty(initGapLen);
            prev1.E1[0] = cCore - (ap.o1 + initGapLen * ap.e1);
            prev1.E2[0] = cCore - (ap.o2 + initGapLen * ap.e2);
        } else if (initGapType == 2 && initGapLen > 0) {
            const int32_t cCore = ap.gapPenalty(initGapLen);
            prev1.F1[0] = cCore - (ap.o1 + initGapLen * ap.e1);
            prev1.F2[0] = cCore - (ap.o2 + initGapLen * ap.e2);
        }
        meta.push_back({0, 0, 0});
        tbBuf.push_back(0);
    }

    // 推进至 rMax（含），可多次调用（先至核心暂停点，再续跑至全长）
    void advanceTo(int32_t rMax) {
        const auto telemetryStart = telemetryEnabled ? std::chrono::steady_clock::now()
                                                      : std::chrono::steady_clock::time_point{};
        const int32_t rLimit = std::min(rMax, A.len + B.len);
        while (!stopped && rCur < rLimit) {
            const int32_t r = rCur + 1;
            const int32_t seqLo = std::max(0, r - B.len);
            const int32_t seqHi = std::min(A.len, r);
            if (prev1.iLo > prev1.iHi) { stopped = true; break; }
            int32_t iLo = std::max(seqLo, prev1.iLo);
            int32_t iHi = std::min(seqHi, prev1.iHi + 1);
            if (iLo > iHi) { stopped = true; break; }

            // 自适应带中心漂移：当活跃宽度超过 2*maxBand+1 时围绕 prevCenterI 收紧
            const int32_t maxW = 2 * ap.maxBand + 1;
            if (iHi - iLo + 1 > maxW) {
                const int32_t half = ap.maxBand;
                iLo = std::max(iLo, prevCenterI - half);
                iHi = std::min(iHi, prevCenterI + half);
                iLo = std::max(iLo, seqLo);
                iHi = std::min(iHi, seqHi);
                if (iLo > iHi) { stopped = true; break; }
            }

            cur.resize(iLo, iHi);
            if (telemetryEnabled) {
                const uint64_t width = (uint64_t)(iHi - iLo + 1);
                telemetryDpCells += width;
                telemetryMaxDiagWidth = std::max(telemetryMaxDiagWidth, width);
            }
            const uint64_t tbOff = tbBuf.size();
            tbBuf.resize(tbOff + (size_t)(iHi - iLo + 1), 0);

            int32_t diagMax = NEG;
            int32_t diagBestI = iLo;

            const int32_t p1Lo = prev1.iLo, p1Hi = prev1.iHi;
            const int32_t p2Lo = prev2.iLo, p2Hi = prev2.iHi;

            for (int32_t i = iLo; i <= iHi; ++i) {
                const int32_t j = r - i;
                const size_t ci = (size_t)(i - iLo);
                int32_t hVal = NEG, e1Val = NEG, f1Val = NEG, e2Val = NEG, f2Val = NEG;
                uint8_t tb = 0;

                if (i == 0) {
                    // 首行 (0, j) from (0, j-1)
                    if (0 >= p1Lo && 0 <= p1Hi) {
                        const size_t k = (size_t)(0 - p1Lo);
                        const int32_t oE1 = prev1.H[k] - ap.o1 - ap.e1;
                        const int32_t xE1 = prev1.E1[k] - ap.e1;
                        if (xE1 > oE1) { e1Val = xE1; tb |= 0x08u; } else { e1Val = oE1; }
                        const int32_t oE2 = prev1.H[k] - ap.o2 - ap.e2;
                        const int32_t xE2 = prev1.E2[k] - ap.e2;
                        if (xE2 > oE2) { e2Val = xE2; tb |= 0x20u; } else { e2Val = oE2; }
                    }
                    if (e1Val >= e2Val) { hVal = e1Val; tb |= 1u; }
                    else { hVal = e2Val; tb |= 3u; }
                } else if (j == 0) {
                    // 首列 (i, 0) from (i-1, 0)
                    if (i - 1 >= p1Lo && i - 1 <= p1Hi) {
                        const size_t k = (size_t)(i - 1 - p1Lo);
                        const int32_t oF1 = prev1.H[k] - ap.o1 - ap.e1;
                        const int32_t xF1 = prev1.F1[k] - ap.e1;
                        if (xF1 > oF1) { f1Val = xF1; tb |= 0x10u; } else { f1Val = oF1; }
                        const int32_t oF2 = prev1.H[k] - ap.o2 - ap.e2;
                        const int32_t xF2 = prev1.F2[k] - ap.e2;
                        if (xF2 > oF2) { f2Val = xF2; tb |= 0x40u; } else { f2Val = oF2; }
                    }
                    if (f1Val >= f2Val) { hVal = f1Val; tb |= 2u; }
                    else { hVal = f2Val; tb |= 4u; }
                } else {
                    int32_t mVal = NEG;
                    if (i - 1 >= p2Lo && i - 1 <= p2Hi) {
                        const int32_t ph = prev2.H[(size_t)(i - 1 - p2Lo)];
                        if (ph > NEG / 2) mVal = ph + ap.sub(A.at(i - 1), B.at(j - 1));
                    }
                    // E1, E2 from (i, j - 1) -> same i in prev1
                    if (i >= p1Lo && i <= p1Hi) {
                        const size_t k = (size_t)(i - p1Lo);
                        const int32_t ph = prev1.H[k];
                        const int32_t pe1 = prev1.E1[k];
                        const int32_t pe2 = prev1.E2[k];
                        const int32_t oE1 = (ph > NEG / 2) ? (ph - ap.o1 - ap.e1) : NEG;
                        const int32_t xE1 = (pe1 > NEG / 2) ? (pe1 - ap.e1) : NEG;
                        if (xE1 > oE1) { e1Val = xE1; tb |= 0x08u; } else { e1Val = oE1; }
                        const int32_t oE2 = (ph > NEG / 2) ? (ph - ap.o2 - ap.e2) : NEG;
                        const int32_t xE2 = (pe2 > NEG / 2) ? (pe2 - ap.e2) : NEG;
                        if (xE2 > oE2) { e2Val = xE2; tb |= 0x20u; } else { e2Val = oE2; }
                    }
                    // F1, F2 from (i - 1, j) -> i - 1 in prev1
                    if (i - 1 >= p1Lo && i - 1 <= p1Hi) {
                        const size_t k = (size_t)(i - 1 - p1Lo);
                        const int32_t ph = prev1.H[k];
                        const int32_t pf1 = prev1.F1[k];
                        const int32_t pf2 = prev1.F2[k];
                        const int32_t oF1 = (ph > NEG / 2) ? (ph - ap.o1 - ap.e1) : NEG;
                        const int32_t xF1 = (pf1 > NEG / 2) ? (pf1 - ap.e1) : NEG;
                        if (xF1 > oF1) { f1Val = xF1; tb |= 0x10u; } else { f1Val = oF1; }
                        const int32_t oF2 = (ph > NEG / 2) ? (ph - ap.o2 - ap.e2) : NEG;
                        const int32_t xF2 = (pf2 > NEG / 2) ? (pf2 - ap.e2) : NEG;
                        if (xF2 > oF2) { f2Val = xF2; tb |= 0x40u; } else { f2Val = oF2; }
                    }
                    // 确定性并列打破顺序：M >= E1 >= F1 >= E2 >= F2
                    hVal = mVal;
                    uint8_t src = 0;
                    if (e1Val > hVal) { hVal = e1Val; src = 1; }
                    if (f1Val > hVal) { hVal = f1Val; src = 2; }
                    if (e2Val > hVal) { hVal = e2Val; src = 3; }
                    if (f2Val > hVal) { hVal = f2Val; src = 4; }
                    tb |= src;
                }

                cur.H[ci]  = hVal;
                cur.E1[ci] = e1Val;
                cur.F1[ci] = f1Val;
                cur.E2[ci] = e2Val;
                cur.F2[ci] = f2Val;
                tbBuf[tbOff + ci] = tb;

                if (hVal > diagMax) { diagMax = hVal; diagBestI = i; }

                // 核心边缘记录：至少一轴完整消耗至 coreTarget 且另一轴在 coreBand 容差内
                if ((i == coreTargetR && j <= coreTargetQ + ap.coreBand && j + ap.coreBand >= coreTargetQ) ||
                    (j == coreTargetQ && i <= coreTargetR + ap.coreBand && i + ap.coreBand >= coreTargetR)) {
                    if (hVal > coreScore) {
                        coreScore = hVal;
                        coreI = i;
                        coreJ = j;
                        coreReached = true;
                    }
                }
                if (i == A.len && j == B.len) {
                    endReached = true;
                    endScore = hVal;
                }
            }

            if (diagMax > bestScore) {
                bestScore = diagMax;
                bestI = diagBestI;
                bestJ = r - diagBestI;
            }
            prevCenterI = diagBestI;

            // 记录本反对角线回溯元数据（在可能收窄活跃层之前保留全部已写字节）
            meta.push_back({iLo, iHi, tbOff});
            rCur = r;

            // ksw2 风格 E2 Z-drop 整侧停机与边缘单格剪枝
            if (ap.zdrop > 0) {
                const int32_t dBest = bestI - bestJ;
                const int32_t dDiag = diagBestI - (r - diagBestI);
                if (bestScore - diagMax > ap.zdrop + ap.e2 * std::abs(dDiag - dBest)) {
                    zdropTriggered = true;
                    stopped = true;
                    break;
                }
                // 边缘单格剪枝：相对当前反对角线最优 diagMax 裁掉远端死翼（保留 200+ bp 纯 indel 活跃路径，
                // 同时避免 +e2*|Δd| 自抵消把活跃带宽撑满至 2*maxBand+1）
                int32_t newLo = iLo, newHi = iHi;
                while (newLo <= newHi) {
                    const int32_t hv = cur.H[(size_t)(newLo - iLo)];
                    if (hv <= NEG / 2 || diagMax - hv > ap.zdrop) ++newLo;
                    else break;
                }
                while (newHi >= newLo) {
                    const int32_t hv = cur.H[(size_t)(newHi - iLo)];
                    if (hv <= NEG / 2 || diagMax - hv > ap.zdrop) --newHi;
                    else break;
                }
                if (newLo > newHi) {
                    stopped = true;
                    break;
                }
                if (newLo > iLo || newHi < iHi) {
                    const size_t nw = (size_t)(newHi - newLo + 1);
                    const size_t shift = (size_t)(newLo - iLo);
                    for (size_t k = 0; k < nw; ++k) {
                        cur.H[k]  = cur.H[shift + k];
                        cur.E1[k] = cur.E1[shift + k];
                        cur.F1[k] = cur.F1[shift + k];
                        cur.E2[k] = cur.E2[shift + k];
                        cur.F2[k] = cur.F2[shift + k];
                    }
                    cur.H.resize(nw); cur.E1.resize(nw); cur.F1.resize(nw);
                    cur.E2.resize(nw); cur.F2.resize(nw);
                    cur.iLo = newLo; cur.iHi = newHi;
                }
            }

            // 轮换 prev2 <- prev1 <- cur（零重新分配）
            std::swap(prev2, prev1);
            std::swap(prev1, cur);
        }
        peakTbBytes = std::max(peakTbBytes, tbBuf.size());
        if (telemetryEnabled) {
            telemetryDpMs += std::chrono::duration<double, std::milli>(
                std::chrono::steady_clock::now() - telemetryStart).count();
        }
    }

    // 回溯从 (0, 0) 到 (endI, endJ) 的正向操作序列（沿 A/B 递增方向）
    bool traceback(int32_t endI, int32_t endJ, std::vector<CigarOp>& outOps,
                   int32_t& matchesOut, int32_t& alenOut) const {
        const auto telemetryStart = telemetryEnabled ? std::chrono::steady_clock::now()
                                                      : std::chrono::steady_clock::time_point{};
        auto telemetryFinish = [&](bool ok, size_t cols) {
            if (telemetryEnabled) {
                telemetryTraceCols += cols;
                ++telemetryTraceCalls;
                telemetryTraceMs += std::chrono::duration<double, std::milli>(
                    std::chrono::steady_clock::now() - telemetryStart).count();
            }
            return ok;
        };
        outOps.clear();
        matchesOut = 0;
        alenOut = 0;
        int32_t i = endI, j = endJ;
        uint8_t st = 0; // 0=H, 1=E1, 2=F1, 3=E2, 4=F2
        std::vector<char> rev;
        rev.reserve((size_t)(endI + endJ + 8));
        while (i > 0 || j > 0) {
            if (i == 0) { rev.push_back('I'); --j; continue; }
            if (j == 0) { rev.push_back('D'); --i; continue; }
            const int32_t r = i + j;
            if (r < 0 || (size_t)r >= meta.size()) return telemetryFinish(false, rev.size());
            const DiagMeta& dm = meta[(size_t)r];
            if (i < dm.iLo || i > dm.iHi) return telemetryFinish(false, rev.size());
            const uint8_t tb = tbBuf[dm.tbOff + (size_t)(i - dm.iLo)];
            if (st == 0) {
                const uint8_t src = tb & 7u;
                if (src == 0) {
                    const bool eq = baseEq(A.at(i - 1), B.at(j - 1));
                    rev.push_back(eq ? '=' : 'X');
                    if (eq) ++matchesOut;
                    --i; --j;
                    continue;
                }
                st = src;
            }
            if (st == 1) { rev.push_back('I'); st = (tb & 0x08u) ? 1 : 0; --j; }
            else if (st == 2) { rev.push_back('D'); st = (tb & 0x10u) ? 2 : 0; --i; }
            else if (st == 3) { rev.push_back('I'); st = (tb & 0x20u) ? 3 : 0; --j; }
            else if (st == 4) { rev.push_back('D'); st = (tb & 0x40u) ? 4 : 0; --i; }
            else return telemetryFinish(false, rev.size());
        }
        alenOut = (int32_t)rev.size();
        for (int64_t k = (int64_t)rev.size() - 1; k >= 0; --k) pushCigar(outOps, rev[(size_t)k], 1);
        return telemetryFinish(true, rev.size());
    }
};

// 端到端带状双段仿射全局比对（用于共线块缺口桥接与暴力对拍）
static bool alignGlobal2Piece(const int8_t* a, int32_t la, const int8_t* b, int32_t lb,
                              const AlignParams& baseAp, GotohWavefront& wf,
                              int32_t& scoreOut, int32_t& matchesOut, int32_t& alenOut,
                              std::vector<CigarOp>& opsOut) {
    AlignParams ap = baseAp;
    ap.zdrop = 0; // 端到端全局桥接不启用 Z-drop
    ap.maxBand = std::max(ap.maxBand, std::abs(la - lb) + 64);
    wf.init({a, la, +1}, {b, lb, +1}, ap, la, lb);
    wf.advanceTo(la + lb);
    if (!wf.endReached) return false;
    scoreOut = wf.endScore;
    return wf.traceback(la, lb, opsOut, matchesOut, alenOut);
}

struct ExtendedBlock {
    uint32_t rrec = 0;
    uint32_t qrec = 0;
    uint8_t  strand = 0; // 0='+', 1='-'
    int64_t  rStart = 0; // ref 正链 0-based 起点
    int64_t  rEnd   = 0; // ref 正链 0-based 终点（半开）
    int64_t  qStart = 0; // 当前 strand 坐标系下的 0-based 起点
    int64_t  qEnd   = 0; // 当前 strand 坐标系下的 0-based 终点（半开）
    int32_t  score  = 0;
    int32_t  coreScore = 0;
    int32_t  seedFit   = 0;
    int32_t  matches   = 0;
    int32_t  alen      = 0;
    bool     truncCore = false;
    bool     ambiguous = false;
    int32_t  blockGroup = -1;
    bool     primary   = true;
    std::vector<CigarOp> cigar;
};

struct ExtendStats {
    uint64_t skippedCovered = 0;
    uint64_t coreTested = 0;
    uint64_t coreTruncTested = 0;
    uint64_t coreRejected = 0;
    uint64_t earlyCoreRejected = 0;
    uint64_t extended = 0;
    uint64_t finalRejected = 0;
    uint64_t bridgedMerges = 0;
    uint64_t bridgeRejected = 0;
    size_t   peakWorkspaceBytes = 0;
};

// 将左/右 CIGAR 展开为逐列前缀消耗与精确得分，供环状联合预算 O(nL + nR) 最优裁剪
static void buildCigarPrefix(const std::vector<CigarOp>& ops, const AlignParams& ap,
                             std::vector<int32_t>& prefR, std::vector<int32_t>& prefQ,
                             std::vector<int32_t>& prefScore, std::vector<char>& colOps) {
    size_t tot = 0;
    for (const auto& c : ops) tot += c.len;
    prefR.resize(tot + 1);
    prefQ.resize(tot + 1);
    prefScore.resize(tot + 1);
    colOps.resize(tot);
    prefR[0] = 0; prefQ[0] = 0; prefScore[0] = 0;

    size_t idx = 0;
    int32_t r = 0, q = 0, sc = 0;
    for (size_t k = 0; k < ops.size(); ) {
        const char op = ops[k].op;
        uint32_t run = 0;
        while (k < ops.size() && ops[k].op == op) { run += ops[k].len; ++k; }
        if (op == '=' || op == 'X') {
            const int32_t delta = (op == '=') ? ap.match : -ap.mismatch;
            for (uint32_t t = 0; t < run; ++t) {
                colOps[idx] = op;
                ++r; ++q; sc += delta;
                ++idx;
                prefR[idx] = r; prefQ[idx] = q; prefScore[idx] = sc;
            }
        } else if (op == 'I' || op == 'D') {
            const int32_t baseSc = sc;
            for (uint32_t t = 1; t <= run; ++t) {
                colOps[idx] = op;
                if (op == 'I') ++q; else ++r;
                sc = baseSc - ap.gapPenalty((int32_t)t);
                ++idx;
                prefR[idx] = r; prefQ[idx] = q; prefScore[idx] = sc;
            }
        }
    }
}

// 精确 CIGAR 碱基对覆盖表：支持整 9-mer 覆盖判定与核心边缘路径收敛判定
struct ExactCoverIndex {
    struct Key {
        uint32_t rrec, qrec;
        uint8_t  strand;
        bool operator==(const Key& o) const {
            return rrec == o.rrec && qrec == o.qrec && strand == o.strand;
        }
    };
    struct KeyHash {
        size_t operator()(const Key& k) const {
            return ((size_t)k.rrec * 1315423911ull) ^ ((size_t)k.qrec * 2654435761ull) ^ (size_t)k.strand;
        }
    };
    std::unordered_map<Key, std::unordered_set<uint64_t>, KeyHash> tbl;

    static inline uint64_t packPair(uint32_t r, uint32_t q) {
        return ((uint64_t)r << 32) | (uint64_t)q;
    }

    void addBlock(const ExtendedBlock& b, int64_t rMod = 0, int64_t qMod = 0) {
        auto& s = tbl[{b.rrec, b.qrec, b.strand}];
        int64_t r = b.rStart, q = b.qStart;
        for (const auto& c : b.cigar) {
            if (c.op == '=' || c.op == 'X') {
                for (uint32_t k = 0; k < c.len; ++k) {
                    const uint32_t rr = (uint32_t)(rMod > 0 ? ((r % rMod + rMod) % rMod) : r);
                    const uint32_t qq = (uint32_t)(qMod > 0 ? ((q % qMod + qMod) % qMod) : q);
                    s.insert(packPair(rr, qq));
                    ++r; ++q;
                }
            } else if (c.op == 'I') {
                q += c.len;
            } else if (c.op == 'D') {
                r += c.len;
            }
        }
    }

    bool isPairCovered(uint32_t rrec, uint32_t qrec, uint8_t strand,
                       int64_t rPos, int64_t qPos, int64_t rMod = 0, int64_t qMod = 0) const {
        auto it = tbl.find({rrec, qrec, strand});
        if (it == tbl.end()) return false;
        const uint32_t rr = (uint32_t)(rMod > 0 ? ((rPos % rMod + rMod) % rMod) : rPos);
        const uint32_t qq = (uint32_t)(qMod > 0 ? ((qPos % qMod + qMod) % qMod) : qPos);
        return it->second.find(packPair(rr, qq)) != it->second.end();
    }

    bool isSeedCovered(uint32_t rrec, uint32_t qrec, uint8_t strand,
                       uint32_t r0, uint32_t q0, int64_t rMod = 0, int64_t qMod = 0) const {
        auto it = tbl.find({rrec, qrec, strand});
        if (it == tbl.end()) return false;
        const auto& s = it->second;
        for (uint32_t t = 0; t < (uint32_t)ORG_SEED_K; ++t) {
            const uint32_t rr = (uint32_t)(rMod > 0 ? ((r0 + t) % (uint64_t)rMod) : (r0 + t));
            const uint32_t qq = (uint32_t)(qMod > 0 ? ((q0 + t) % (uint64_t)qMod) : (q0 + t));
            if (s.find(packPair(rr, qq)) == s.end()) return false;
        }
        return true;
    }
};

// 单候选 seed 的 105 bp 核心校验 + 双向 Gotoh Z-drop 延伸（同时支持线性与逐侧环状记录 + 联合环状预算）
static bool extendCandidateLinear(const OrgCand& c, const OrgRec& rRec, const OrgRec& qRec,
                                  const Opt& opt, const AlignParams& ap,
                                  GotohWavefront& wfL, GotohWavefront& wfR,
                                  ExtendedBlock& blkOut, ExtendStats& es,
                                  const ExactCoverIndex* coverIdx = nullptr) {
    const int32_t rLen = (int32_t)rRec.len();
    const int32_t qLen = (int32_t)qRec.len();
    const bool rCirc = rRec.circular;
    const bool qCirc = qRec.circular;
    const int32_t r0 = (int32_t)c.rpos;
    const int32_t q0 = (int32_t)c.qpos;
    if (rLen < ORG_SEED_K || qLen < ORG_SEED_K) return false;
    if (r0 < 0 || r0 >= rLen || q0 < 0 || q0 >= qLen) return false;
    if (!rCirc && r0 + ORG_SEED_K > rLen) return false;
    if (!qCirc && q0 + ORG_SEED_K > qLen) return false;

    // 环状记录使用 3*L 连续缓冲并锚定在中间副本 r0 + Lr（左右均可无取模连续延伸最多 L - 9 bp）
    const int8_t* rBuf = rRec.extData(0);
    const int8_t* qBuf = qRec.extData(c.strand);
    const int32_t rAnc = rCirc ? (r0 + rLen) : r0;
    const int32_t qAnc = qCirc ? (q0 + qLen) : q0;

    // 验证中央 9-mer 严格精确匹配
    for (int t = 0; t < ORG_SEED_K; ++t) {
        if (!baseEq(rBuf[rAnc + t], qBuf[qAnc + t])) return false;
    }

    const int32_t leftAvailR  = rCirc ? (rLen - ORG_SEED_K) : r0;
    const int32_t leftAvailQ  = qCirc ? (qLen - ORG_SEED_K) : q0;
    const int32_t rightAvailR = rCirc ? (rLen - ORG_SEED_K) : (rLen - (r0 + ORG_SEED_K));
    const int32_t rightAvailQ = qCirc ? (qLen - ORG_SEED_K) : (qLen - (q0 + ORG_SEED_K));

    // 短环状记录 (9 <= L < 105) 的核心单侧上限不得超过 floor((L-9)/2)，杜绝核心窗碱基自复用
    const int32_t maxCoreFlankR = rCirc ? std::min<int32_t>(PAD, (rLen - ORG_SEED_K) / 2) : PAD;
    const int32_t maxCoreFlankQ = qCirc ? std::min<int32_t>(PAD, (qLen - ORG_SEED_K) / 2) : PAD;
    const bool fullAvail = (leftAvailR >= PAD && leftAvailQ >= PAD &&
                            rightAvailR >= PAD && rightAvailQ >= PAD &&
                            maxCoreFlankR >= PAD && maxCoreFlankQ >= PAD);
    const bool shortRec  = (rLen < ORG_CORE_LEN || qLen < ORG_CORE_LEN);
    const bool allowTrunc = opt.rescueCore || shortRec;
    if (!fullAvail && !allowTrunc) return false;

    const int32_t cTarLR = std::min(leftAvailR, maxCoreFlankR);
    const int32_t cTarLQ = std::min(leftAvailQ, maxCoreFlankQ);
    const int32_t cTarRR = std::min(rightAvailR, maxCoreFlankR);
    const int32_t cTarRQ = std::min(rightAvailQ, maxCoreFlankQ);

    ++es.coreTested;
    if (!fullAvail) ++es.coreTruncTested;

    const SeqView vLA{rBuf + rAnc - 1, leftAvailR, -1};
    const SeqView vLB{qBuf + qAnc - 1, leftAvailQ, -1};
    const SeqView vRA{rBuf + rAnc + ORG_SEED_K, rightAvailR, +1};
    const SeqView vRB{qBuf + qAnc + ORG_SEED_K, rightAvailQ, +1};

    // 阶段 1：运行至核心检查点 rPause = cTarR + cTarQ + coreBand，完整保留 5 态边缘
    wfL.init(vLA, vLB, ap, cTarLR, cTarLQ);
    wfL.advanceTo(cTarLR + cTarLQ + ap.coreBand);
    es.peakWorkspaceBytes = std::max(es.peakWorkspaceBytes, wfL.peakTbBytes);
    const bool nonnegativeScoring = ap.match >= 0 && ap.mismatch >= 0 &&
                                    ap.o1 >= 0 && ap.e1 >= 0 && ap.o2 >= 0 && ap.e2 >= 0;
    if (opt.fastCoreReject && nonnegativeScoring) {
        const int32_t leftRemaining = std::max<int32_t>(0, cTarLR + cTarLQ + ap.coreBand - wfL.rCur);
        // Also bound truncated-core fallback: its best prefix can lie beyond
        // either exact target edge, but never beyond the paused diagonal count.
        const int64_t rightMaxAligned = std::min<int64_t>(
            std::min<int64_t>(rightAvailR, rightAvailQ),
            ((int64_t)cTarRR + cTarRQ + ap.coreBand) / 2);
        const int64_t scoreUpperBound = (int64_t)ORG_SEED_K * ap.match + wfL.bestScore +
            (int64_t)leftRemaining * ap.match + std::max<int64_t>(0, rightMaxAligned) * ap.match;
        if (scoreUpperBound < opt.coreMinScore) {
            ++es.coreRejected;
            ++es.earlyCoreRejected;
            return false;
        }
    }
    wfR.init(vRA, vRB, ap, cTarRR, cTarRQ);
    wfR.advanceTo(cTarRR + cTarRQ + ap.coreBand);
    es.peakWorkspaceBytes = std::max(es.peakWorkspaceBytes, wfL.peakTbBytes + wfR.peakTbBytes);

    bool useTrunc = !fullAvail;
    int32_t cLI = wfL.coreI, cLJ = wfL.coreJ, cLS = wfL.coreScore;
    int32_t cRI = wfR.coreI, cRJ = wfR.coreJ, cRS = wfR.coreScore;
    bool coreOk = wfL.coreReached && wfR.coreReached;

    if (!coreOk && allowTrunc) {
        useTrunc = true;
        cLI = wfL.bestI; cLJ = wfL.bestJ; cLS = wfL.bestScore;
        cRI = wfR.bestI; cRJ = wfR.bestJ; cRS = wfR.bestScore;
        coreOk = true;
    }
    if (!coreOk) { ++es.coreRejected; return false; }

    const int32_t coreScore = ORG_SEED_K * ap.match + cLS + cRS;
    const int32_t coreSpanR = ORG_SEED_K + cLI + cRI;
    const int32_t coreSpanQ = ORG_SEED_K + cLJ + cRJ;
    const int32_t effMinCoreSpan = shortRec ? std::min<int32_t>(opt.coreMinSpan, std::min(rLen, qLen)) : opt.coreMinSpan;
    if (useTrunc && std::min(coreSpanR, coreSpanQ) < effMinCoreSpan) {
        ++es.coreRejected;
        return false;
    }
    if (coreScore < opt.coreMinScore) {
        ++es.coreRejected;
        return false;
    }
    if (opt.coreMinId > 0.0) {
        std::vector<CigarOp> tmpL, tmpR;
        int32_t mL = 0, aL = 0, mR = 0, aR = 0;
        if (!wfL.traceback(cLI, cLJ, tmpL, mL, aL) || !wfR.traceback(cRI, cRJ, tmpR, mR, aR)) {
            ++es.coreRejected;
            return false;
        }
        const int32_t cAlen = ORG_SEED_K + aL + aR;
        const int32_t cMatch = ORG_SEED_K + mL + mR;
        if (cAlen <= 0 || (double)cMatch / (double)cAlen < opt.coreMinId) {
            ++es.coreRejected;
            return false;
        }
    }

    // 精确核心边界路径收敛检查：若 105 bp 核心左右两端已精确汇入已有 CIGAR 路径（如同聚物 ±1 bp 偏移），
    // 直接跳过重复整圈延伸，绝不误删真实串联拷贝或不同链倒位
    if (coverIdx && cLI > 0 && cLJ > 0 && cRI > 0 && cRJ > 0) {
        const int64_t rMod = rCirc ? (int64_t)rLen : 0;
        const int64_t qMod = qCirc ? (int64_t)qLen : 0;
        const int64_t rEndL = (int64_t)r0 - cLI;
        const int64_t qEndL = (int64_t)q0 - cLJ;
        const int64_t rEndR = (int64_t)r0 + ORG_SEED_K + cRI - 1;
        const int64_t qEndR = (int64_t)q0 + ORG_SEED_K + cRJ - 1;
        if (coverIdx->isPairCovered(c.rrec, c.qrec, c.strand, rEndL, qEndL, rMod, qMod) &&
            coverIdx->isPairCovered(c.rrec, c.qrec, c.strand, rEndR, qEndR, rMod, qMod)) {
            ++es.skippedCovered;
            return false;
        }
    }

    // 阶段 2：核心通过 → 双向向外延伸
    std::vector<CigarOp> leftOps, rightOps;
    int32_t extLR = 0, extLQ = 0, extRR = 0, extRQ = 0;
    int32_t totalScore = 0, totalMatches = 0, totalAlen = 0;

    if (!opt.frozenCore) {
        // 先跑右侧；若双侧环状下右侧已完整绕行一整圈，左侧仅需延伸小窗口（2048 bp）供联合预算最优切缝，避免双倍整圈计算
        wfR.advanceTo(rightAvailR + rightAvailQ);
        const bool rightFullWrap = rCirc && qCirc &&
                                   (wfR.bestI >= rLen - ORG_SEED_K - 32 || wfR.bestJ >= qLen - ORG_SEED_K - 32);
        const int32_t leftTargetR = rightFullWrap ? std::min<int32_t>(leftAvailR + leftAvailQ, 2048)
                                                  : (leftAvailR + leftAvailQ);
        wfL.advanceTo(leftTargetR);
        es.peakWorkspaceBytes = std::max(es.peakWorkspaceBytes, wfL.peakTbBytes + wfR.peakTbBytes);

        extLR = wfL.bestI; extLQ = wfL.bestJ;
        extRR = wfR.bestI; extRQ = wfR.bestJ;
        totalScore = ORG_SEED_K * ap.match + wfL.bestScore + wfR.bestScore;
        int32_t mL = 0, aL = 0, mR = 0, aR = 0;
        if (!wfL.traceback(extLR, extLQ, leftOps, mL, aL) ||
            !wfR.traceback(extRR, extRQ, rightOps, mR, aR)) {
            ++es.coreRejected;
            return false;
        }
        totalMatches = ORG_SEED_K + mL + mR;
        totalAlen = ORG_SEED_K + aL + aR;
    } else {
        std::vector<CigarOp> cOpsL, cOpsR;
        int32_t cmL = 0, caL = 0, cmR = 0, caR = 0;
        if (!wfL.traceback(cLI, cLJ, cOpsL, cmL, caL) ||
            !wfR.traceback(cRI, cRJ, cOpsR, cmR, caR)) {
            ++es.coreRejected;
            return false;
        }
        auto tailGap = [](const std::vector<CigarOp>& ops, int& gType, int32_t& gLen) {
            gType = 0; gLen = 0;
            if (ops.empty()) return;
            if (ops.back().op == 'I') { gType = 1; gLen = (int32_t)ops.back().len; }
            else if (ops.back().op == 'D') { gType = 2; gLen = (int32_t)ops.back().len; }
        };
        int gTL = 0, gTR = 0;
        int32_t gLL = 0, gLR = 0;
        tailGap(cOpsL, gTL, gLL);
        tailGap(cOpsR, gTR, gLR);

        std::vector<CigarOp> eOpsL, eOpsR;
        int32_t emL = 0, eaL = 0, emR = 0, eaR = 0;
        int32_t eSL = 0, eSR = 0, eL_i = 0, eL_j = 0, eR_i = 0, eR_j = 0;
        if (leftAvailR > cLI && leftAvailQ > cLJ) {
            const SeqView eLA{rBuf + rAnc - cLI - 1, leftAvailR - cLI, -1};
            const SeqView eLB{qBuf + qAnc - cLJ - 1, leftAvailQ - cLJ, -1};
            wfL.init(eLA, eLB, ap, 0, 0, gTL, gLL);
            wfL.advanceTo(eLA.len + eLB.len);
            eL_i = wfL.bestI; eL_j = wfL.bestJ; eSL = wfL.bestScore;
            if (!wfL.traceback(eL_i, eL_j, eOpsL, emL, eaL)) return false;
        }
        if (rightAvailR > cRI && rightAvailQ > cRJ) {
            const SeqView eRA{rBuf + rAnc + ORG_SEED_K + cRI, rightAvailR - cRI, +1};
            const SeqView eRB{qBuf + qAnc + ORG_SEED_K + cRJ, rightAvailQ - cRJ, +1};
            wfR.init(eRA, eRB, ap, 0, 0, gTR, gLR);
            wfR.advanceTo(eRA.len + eRB.len);
            eR_i = wfR.bestI; eR_j = wfR.bestJ; eSR = wfR.bestScore;
            if (!wfR.traceback(eR_i, eR_j, eOpsR, emR, eaR)) return false;
        }
        extLR = cLI + eL_i; extLQ = cLJ + eL_j;
        extRR = cRI + eR_i; extRQ = cRJ + eR_j;
        leftOps = std::move(cOpsL);
        appendCigar(leftOps, eOpsL);
        rightOps = std::move(cOpsR);
        appendCigar(rightOps, eOpsR);
        totalScore = ORG_SEED_K * ap.match + cLS + eSL + cRS + eSR;
        totalMatches = ORG_SEED_K + cmL + emL + cmR + emR;
        totalAlen = ORG_SEED_K + caL + eaL + caR + eaR;
    }

    // M3：环状联合消耗预算约束（确保 leftR + 9 + rightR <= Lr 且 leftQ + 9 + rightQ <= Lq，双指针 O(nL+nR) 求最优切点）
    const bool overR = rCirc && (extLR + ORG_SEED_K + extRR > rLen);
    const bool overQ = qCirc && (extLQ + ORG_SEED_K + extRQ > qLen);
    if (overR || overQ) {
        std::vector<int32_t> rL, qL, sL, rR, qR, sR;
        std::vector<char> colL, colR;
        buildCigarPrefix(leftOps, ap, rL, qL, sL, colL);
        buildCigarPrefix(rightOps, ap, rR, qR, sR, colR);

        const size_t nL = colL.size();
        const size_t nR = colR.size();
        std::vector<size_t> bestRightUpTo(nR + 1, 0);
        for (size_t m = 1; m <= nR; ++m) {
            bestRightUpTo[m] = (sR[m] > sR[bestRightUpTo[m - 1]]) ? m : bestRightUpTo[m - 1];
        }

        size_t optK = 0, optM = 0;
        int32_t bestSum = GotohWavefront::NEG;
        size_t mLim = nR;
        for (size_t k = 0; k <= nL; ++k) {
            if ((rCirc && rL[k] + ORG_SEED_K > rLen) || (qCirc && qL[k] + ORG_SEED_K > qLen)) break;
            while (mLim > 0 &&
                   ((rCirc && rL[k] + ORG_SEED_K + rR[mLim] > rLen) ||
                    (qCirc && qL[k] + ORG_SEED_K + qR[mLim] > qLen))) {
                --mLim;
            }
            const size_t mBest = bestRightUpTo[mLim];
            const int32_t sum = sL[k] + sR[mBest];
            if (sum > bestSum) {
                bestSum = sum;
                optK = k;
                optM = mBest;
            }
        }
        leftOps.clear();
        for (size_t k = 0; k < optK; ++k) pushCigar(leftOps, colL[k], 1);
        rightOps.clear();
        for (size_t m = 0; m < optM; ++m) pushCigar(rightOps, colR[m], 1);
        extLR = rL[optK]; extLQ = qL[optK];
        extRR = rR[optM]; extRQ = qR[optM];
    }

    // 拼装完整 CIGAR：reverse(leftOps) + "9=" + rightOps（seed 仅出现一次）
    std::vector<CigarOp> fullCigar;
    fullCigar.reserve(leftOps.size() + rightOps.size() + 2);
    for (int64_t k = (int64_t)leftOps.size() - 1; k >= 0; --k) {
        pushCigar(fullCigar, leftOps[(size_t)k].op, leftOps[(size_t)k].len);
    }
    pushCigar(fullCigar, '=', ORG_SEED_K);
    appendCigar(fullCigar, rightOps);

    // 坐标归一化至 [0, L) 起点（环状延伸后 rEnd 可能位于 (L, 2*L]，由 splitCircularBlocks 双轴切分）
    int64_t rStartNorm = (int64_t)rAnc - extLR;
    int64_t qStartNorm = (int64_t)qAnc - extLQ;
    const int64_t rSpan = (int64_t)extLR + ORG_SEED_K + extRR;
    const int64_t qSpan = (int64_t)extLQ + ORG_SEED_K + extRQ;
    if (rCirc) { rStartNorm = ((rStartNorm % rLen) + rLen) % rLen; }
    if (qCirc) { qStartNorm = ((qStartNorm % qLen) + qLen) % qLen; }

    // 环状裁剪后重算精确 (score, matches, alen)，确保 100% 与 replayCigar 吻合
    if (overR || overQ) {
        const auto rep = replayCigar(rBuf, rRec.extLen(0), rStartNorm,
                                     qBuf, qRec.extLen(c.strand), qStartNorm, fullCigar, ap);
        if (!rep.ok) { ++es.coreRejected; return false; }
        totalScore = rep.score;
        totalMatches = (int32_t)rep.matches;
        totalAlen = (int32_t)rep.alen;
    }

    ++es.extended;
    blkOut = {};
    blkOut.rrec      = c.rrec;
    blkOut.qrec      = c.qrec;
    blkOut.strand    = c.strand;
    blkOut.rStart    = rStartNorm;
    blkOut.rEnd      = rStartNorm + rSpan;
    blkOut.qStart    = qStartNorm;
    blkOut.qEnd      = qStartNorm + qSpan;
    blkOut.score     = totalScore;
    blkOut.coreScore = coreScore;
    blkOut.seedFit   = c.fit;
    blkOut.matches   = totalMatches;
    blkOut.alen      = totalAlen;
    blkOut.truncCore = useTrunc;
    blkOut.cigar     = std::move(fullCigar);
    return true;
}

// 共线相邻延伸块缺口桥接（支持 dr==0 纯插入、dq==0 纯缺失与双轴 gapped 桥接，并拒绝无关中间段假桥接）
static std::vector<ExtendedBlock> bridgeCollinearBlocks(std::vector<ExtendedBlock> blocks,
                                                        const std::vector<OrgRec>& refRecs,
                                                        const std::vector<OrgRec>& qryRecs,
                                                        const Opt& opt,
                                                        const AlignParams& ap,
                                                        ExtendStats& es) {
    if (opt.maxBridge <= 0 || blocks.size() < 2) return blocks;
    std::sort(blocks.begin(), blocks.end(), [](const ExtendedBlock& a, const ExtendedBlock& b) {
        if (a.rrec != b.rrec) return a.rrec < b.rrec;
        if (a.qrec != b.qrec) return a.qrec < b.qrec;
        if (a.strand != b.strand) return a.strand < b.strand;
        if (a.rStart != b.rStart) return a.rStart < b.rStart;
        return a.qStart < b.qStart;
    });

    GotohWavefront wf;
    std::vector<ExtendedBlock> out;
    out.reserve(blocks.size());
    for (auto& cur : blocks) {
        if (out.empty()) { out.push_back(std::move(cur)); continue; }
        ExtendedBlock& prev = out.back();
        if (prev.rrec != cur.rrec || prev.qrec != cur.qrec || prev.strand != cur.strand) {
            out.push_back(std::move(cur));
            continue;
        }
        const int64_t dr = cur.rStart - prev.rEnd;
        const int64_t dq = cur.qStart - prev.qEnd;
        const auto& rRec = refRecs[prev.rrec];
        const auto& qRec = qryRecs[prev.qrec];
        const bool overCirc = (rRec.circular && cur.rEnd - prev.rStart > rRec.len()) ||
                              (qRec.circular && cur.qEnd - prev.qStart > qRec.len());
        if (overCirc || dr < 0 || dq < 0 || (dr == 0 && dq == 0) || dr > opt.maxBridge || dq > opt.maxBridge) {
            out.push_back(std::move(cur));
            continue;
        }

        int32_t bScore = 0, bMatches = 0, bAlen = 0;
        std::vector<CigarOp> bOps;
        bool ok = false;
        if (dr == 0) {
            pushCigar(bOps, 'I', (uint32_t)dq);
            bScore = -ap.gapPenalty((int32_t)dq);
            bMatches = 0;
            bAlen = (int32_t)dq;
            ok = true;
        } else if (dq == 0) {
            pushCigar(bOps, 'D', (uint32_t)dr);
            bScore = -ap.gapPenalty((int32_t)dr);
            bMatches = 0;
            bAlen = (int32_t)dr;
            ok = true;
        } else {
            if (prev.rEnd + dr <= rRec.extLen(0) && prev.qEnd + dq <= qRec.extLen(prev.strand)) {
                const int8_t* rPtr = rRec.extData(0) + prev.rEnd;
                const int8_t* qPtr = qRec.extData(prev.strand) + prev.qEnd;
                ok = alignGlobal2Piece(rPtr, (int32_t)dr, qPtr, (int32_t)dq, ap, wf,
                                       bScore, bMatches, bAlen, bOps);
            }
        }

        bool accept = false;
        if (ok) {
            const int32_t mergedScore = prev.score + bScore + cur.score;
            const bool anchorPay = (mergedScore > std::max(prev.score, cur.score)) &&
                                   (std::min(prev.score, cur.score) + bScore > 0);
            if (dr == 0 || dq == 0) {
                accept = anchorPay;
            } else {
                // 防止两侧高分块强行吞并中间无关随机序列：剥离净长度差对应的空位罚分后，对齐段净分必须 > 0 且一致率达标
                const int32_t netIndel = (int32_t)std::llabs(dr - dq);
                const int32_t nonGapCols = std::max(1, bAlen - netIndel);
                const int32_t nonIndelScore = bScore + ap.gapPenalty(netIndel);
                const double nonIndelId = (double)bMatches / (double)nonGapCols;
                accept = anchorPay && (nonIndelScore > 0) && (nonIndelId >= 0.55);
            }
        }

        if (accept) {
            appendCigar(prev.cigar, bOps);
            appendCigar(prev.cigar, cur.cigar);
            prev.rEnd = cur.rEnd;
            prev.qEnd = cur.qEnd;
            prev.score += bScore + cur.score;
            prev.matches += bMatches + cur.matches;
            prev.alen += bAlen + cur.alen;
            prev.coreScore = std::max(prev.coreScore, cur.coreScore);
            prev.seedFit = std::max(prev.seedFit, cur.seedFit);
            prev.truncCore = prev.truncCore && cur.truncCore;
            ++es.bridgedMerges;
        } else {
            ++es.bridgeRejected;
            out.push_back(std::move(cur));
        }
    }
    return out;
}

// M3：双轴并集环状原点切分（先整块验收，再按 r==Lr 与 q==Lq 的并集切成 1、2 或 3 段合法 [0, L) 子块，重算坐标/匹配/得分并带统一 bg:i: 组号）
static std::vector<ExtendedBlock> splitCircularBlocks(const std::vector<ExtendedBlock>& blocks,
                                                      const std::vector<OrgRec>& refRecs,
                                                      const std::vector<OrgRec>& qryRecs,
                                                      const AlignParams& ap) {
    std::vector<ExtendedBlock> out;
    out.reserve(blocks.size());
    int32_t nextGroup = 1;

    for (const auto& b : blocks) {
        const OrgRec& rr = refRecs[b.rrec];
        const OrgRec& qr = qryRecs[b.qrec];
        const int64_t Lr = rr.len();
        const int64_t Lq = qr.len();
        const bool crossR = rr.circular && (b.rEnd > Lr);
        const bool crossQ = qr.circular && (b.qEnd > Lq);
        if (!crossR && !crossQ) {
            out.push_back(b);
            continue;
        }

        const int32_t gid = nextGroup++;
        int64_t r = b.rStart;
        int64_t q = b.qStart;
        int64_t segR0 = r % Lr;
        int64_t segQ0 = q % Lq;
        std::vector<CigarOp> curOps;
        const int8_t* rSeq = rr.seq.data();
        const int8_t* qSeq = qr.rawData(b.strand);

        auto flushSeg = [&]() {
            if (curOps.empty()) return;
            const auto rep = replayCigar(rSeq, Lr, segR0, qSeq, Lq, segQ0, curOps, ap);
            ExtendedBlock f = b;
            f.rStart = segR0;
            f.rEnd   = segR0 + rep.rSpan;
            f.qStart = segQ0;
            f.qEnd   = segQ0 + rep.qSpan;
            f.score  = rep.score;
            f.matches = (int32_t)rep.matches;
            f.alen   = (int32_t)rep.alen;
            f.blockGroup = gid;
            f.cigar  = std::move(curOps);
            curOps.clear();
            out.push_back(std::move(f));
        };

        for (const auto& cop : b.cigar) {
            for (uint32_t k = 0; k < cop.len; ++k) {
                const bool advR = (cop.op == '=' || cop.op == 'X' || cop.op == 'D');
                const bool advQ = (cop.op == '=' || cop.op == 'X' || cop.op == 'I');
                const bool hitR = rr.circular && advR && (r == Lr);
                const bool hitQ = qr.circular && advQ && (q == Lq);
                if ((hitR || hitQ) && !curOps.empty()) {
                    flushSeg();
                    if (rr.circular && r == Lr) r = 0;
                    if (qr.circular && q == Lq) q = 0;
                    segR0 = r;
                    segQ0 = q;
                } else {
                    if (rr.circular && advR && r == Lr) { r = 0; if (curOps.empty()) segR0 = 0; }
                    if (qr.circular && advQ && q == Lq) { q = 0; if (curOps.empty()) segQ0 = 0; }
                }
                pushCigar(curOps, cop.op, 1);
                if (advR) ++r;
                if (advQ) ++q;
            }
        }
        flushSeg();
    }
    return out;
}

// ---------------------------------------------------------------- M4: 冗余去重、双轴中部切割竞争归属、MAF 与长序列 --msa

static int64_t linearOverlap(int64_t a0, int64_t a1, int64_t b0, int64_t b1) {
    return std::max<int64_t>(0, std::min(a1, b1) - std::max(a0, b0));
}

static int64_t axisOverlap(int64_t a0, int64_t a1, int64_t b0, int64_t b1, int64_t L, bool circ) {
    if (!circ || L <= 0) return linearOverlap(a0, a1, b0, b1);
    auto split2 = [&](int64_t s, int64_t e) {
        std::array<std::pair<int64_t, int64_t>, 2> p{{{0, 0}, {0, 0}}};
        if (e <= L) { p[0] = {s, e}; }
        else { p[0] = {s, L}; p[1] = {0, e - L}; }
        return p;
    };
    const auto pa = split2(a0, a1);
    const auto pb = split2(b0, b1);
    int64_t tot = 0;
    for (const auto& x : pa)
        if (x.second > x.first)
            for (const auto& y : pb)
                if (y.second > y.first) tot += linearOverlap(x.first, x.second, y.first, y.second);
    return tot;
}

// 同位点冗余延伸去重（合并同一同源段因局部 1-2 bp 偏移重复延伸的块，保留最高分；绝不合并不同链或不同 IR 拷贝）
static std::vector<ExtendedBlock> dedupRedundantBlocks(std::vector<ExtendedBlock> blocks,
                                                       const std::vector<OrgRec>& refRecs,
                                                       const std::vector<OrgRec>& qryRecs) {
    std::sort(blocks.begin(), blocks.end(), [](const ExtendedBlock& a, const ExtendedBlock& b) {
        if (a.score != b.score) return a.score > b.score;
        if (a.rrec != b.rrec) return a.rrec < b.rrec;
        if (a.rStart != b.rStart) return a.rStart < b.rStart;
        if (a.qrec != b.qrec) return a.qrec < b.qrec;
        if (a.qStart != b.qStart) return a.qStart < b.qStart;
        return a.strand < b.strand;
    });
    std::vector<ExtendedBlock> kept;
    kept.reserve(blocks.size());
    for (auto& b : blocks) {
        const auto& rr = refRecs[b.rrec];
        const auto& qr = qryRecs[b.qrec];
        const int64_t rLenB = b.rEnd - b.rStart;
        const int64_t qLenB = b.qEnd - b.qStart;
        bool dup = false;
        for (const auto& k : kept) {
            if (k.rrec != b.rrec || k.qrec != b.qrec || k.strand != b.strand) continue;
            const int64_t ovR = axisOverlap(k.rStart, k.rEnd, b.rStart, b.rEnd, rr.len(), rr.circular);
            const int64_t ovQ = axisOverlap(k.qStart, k.qEnd, b.qStart, b.qEnd, qr.len(), qr.circular);
            const int64_t minR = std::min(k.rEnd - k.rStart, rLenB);
            const int64_t minQ = std::min(k.qEnd - k.qStart, qLenB);
            if (minR <= 0 || minQ <= 0) continue;
            if (ovR * 100 >= 85 * minR && ovQ * 100 >= 85 * minQ) {
                int64_t diagDiff = std::llabs((k.rStart - k.qStart) - (b.rStart - b.qStart));
                int64_t diagTol = 64;
                if (rr.circular && qr.circular) {
                    diagDiff = std::min<int64_t>(diagDiff, (int64_t)std::llabs(diagDiff - rr.len()));
                    diagDiff = std::min<int64_t>(diagDiff, (int64_t)std::llabs(diagDiff - qr.len()));
                    diagTol = std::max<int64_t>(64, std::llabs(rr.len() - qr.len()) + 64);
                } else if (rr.circular) {
                    diagDiff = std::min<int64_t>(diagDiff, (int64_t)std::llabs(diagDiff - rr.len()));
                } else if (qr.circular) {
                    diagDiff = std::min<int64_t>(diagDiff, (int64_t)std::llabs(diagDiff - qr.len()));
                }
                if (diagDiff <= diagTol) { dup = true; break; }
            }
        }
        if (!dup) kept.push_back(std::move(b));
    }
    return kept;
}

// 沿 CIGAR 对照 ref/query 原始坐标覆盖位图精确切割，支持首尾与中部重叠（中部重叠一分为二并各自重算得分）
static std::vector<ExtendedBlock> carveAgainstCoverage(const ExtendedBlock& b,
                                                       const std::vector<std::vector<uint8_t>>& covR,
                                                       const std::vector<std::vector<uint8_t>>& covQ,
                                                       const std::vector<OrgRec>& refRecs,
                                                       const std::vector<OrgRec>& qryRecs,
                                                       const AlignParams& ap,
                                                       bool& hadAnyOverlap) {
    const OrgRec& rr = refRecs[b.rrec];
    const OrgRec& qr = qryRecs[b.qrec];
    const int64_t Lr = rr.len(), Lq = qr.len();
    const auto& cR = covR[b.rrec];
    const auto& cQ = covQ[b.qrec];
    const int8_t* rBuf = rr.extData(0);
    const int8_t* qBuf = qr.extData(b.strand);
    const int64_t rBufLen = rr.extLen(0);
    const int64_t qBufLen = qr.extLen(b.strand);

    hadAnyOverlap = false;
    std::vector<ExtendedBlock> pieces;
    int64_t r = b.rStart, q = b.qStart;
    int64_t segR0 = r, segQ0 = q;
    std::vector<char> curCols;

    auto flushPiece = [&]() {
        if (curCols.empty()) return;
        // 裁掉首尾残留的空位或错配，使残余子块起止于有效匹配位
        size_t lo = 0, hi = curCols.size();
        int64_t r0 = segR0, q0 = segQ0;
        while (lo < hi && curCols[lo] != '=') {
            if (curCols[lo] == 'X') { ++r0; ++q0; }
            else if (curCols[lo] == 'D') { ++r0; }
            else if (curCols[lo] == 'I') { ++q0; }
            ++lo;
        }
        while (hi > lo && curCols[hi - 1] != '=') --hi;
        if (lo >= hi) { curCols.clear(); return; }

        std::vector<CigarOp> ops;
        for (size_t k = lo; k < hi; ++k) pushCigar(ops, curCols[k], 1);
        curCols.clear();

        if (rr.circular && Lr > 0) r0 = ((r0 % Lr) + Lr) % Lr;
        if (qr.circular && Lq > 0) q0 = ((q0 % Lq) + Lq) % Lq;
        const auto rep = replayCigar(rBuf, rBufLen, r0, qBuf, qBufLen, q0, ops, ap);
        if (!rep.ok || rep.rSpan <= 0 || rep.qSpan <= 0) return;

        ExtendedBlock p = b;
        p.rStart = r0;
        p.rEnd   = r0 + rep.rSpan;
        p.qStart = q0;
        p.qEnd   = q0 + rep.qSpan;
        p.score  = rep.score;
        p.matches = (int32_t)rep.matches;
        p.alen   = (int32_t)rep.alen;
        p.cigar  = std::move(ops);
        pieces.push_back(std::move(p));
    };

    for (const auto& cop : b.cigar) {
        for (uint32_t k = 0; k < cop.len; ++k) {
            const int64_t rPhys = rr.circular ? (r % Lr) : r;
            const int64_t qStrPhys = qr.circular ? (q % Lq) : q;
            const int64_t qFwdPhys = b.strand ? (Lq - 1 - qStrPhys) : qStrPhys;
            bool covered = false;
            if (cop.op == '=' || cop.op == 'X') {
                covered = (cR[(size_t)rPhys] != 0) || (cQ[(size_t)qFwdPhys] != 0);
            } else if (cop.op == 'D') {
                covered = (cR[(size_t)rPhys] != 0);
            } else if (cop.op == 'I') {
                covered = (cQ[(size_t)qFwdPhys] != 0);
            }
            if (covered) {
                hadAnyOverlap = true;
                flushPiece();
            } else {
                if (curCols.empty()) { segR0 = r; segQ0 = q; }
                curCols.push_back(cop.op);
            }
            if (cop.op == '=' || cop.op == 'X') { ++r; ++q; }
            else if (cop.op == 'D') { ++r; }
            else if (cop.op == 'I') { ++q; }
        }
    }
    flushPiece();
    return pieces;
}

static void markBlockCoverage(const ExtendedBlock& b,
                              std::vector<std::vector<uint8_t>>& covR,
                              std::vector<std::vector<uint8_t>>& covQ,
                              const std::vector<OrgRec>& refRecs,
                              const std::vector<OrgRec>& qryRecs) {
    const OrgRec& rr = refRecs[b.rrec];
    const OrgRec& qr = qryRecs[b.qrec];
    const int64_t Lr = rr.len(), Lq = qr.len();
    auto& cR = covR[b.rrec];
    auto& cQ = covQ[b.qrec];
    int64_t r = b.rStart, q = b.qStart;
    for (const auto& cop : b.cigar) {
        for (uint32_t k = 0; k < cop.len; ++k) {
            if (cop.op == '=' || cop.op == 'X') {
                const int64_t rPhys = rr.circular ? (r % Lr) : r;
                const int64_t qStrPhys = qr.circular ? (q % Lq) : q;
                const int64_t qFwdPhys = b.strand ? (Lq - 1 - qStrPhys) : qStrPhys;
                cR[(size_t)rPhys] = 1;
                cQ[(size_t)qFwdPhys] = 1;
                ++r; ++q;
            } else if (cop.op == 'D') {
                const int64_t rPhys = rr.circular ? (r % Lr) : r;
                cR[(size_t)rPhys] = 1;
                ++r;
            } else if (cop.op == 'I') {
                const int64_t qStrPhys = qr.circular ? (q % Lq) : q;
                const int64_t qFwdPhys = b.strand ? (Lq - 1 - qStrPhys) : qStrPhys;
                cQ[(size_t)qFwdPhys] = 1;
                ++q;
            }
        }
    }
}

// 计算邻接已接受单拷贝/无歧义主块的共线上下文支持分（用于打平相邻 IRb↔IRb / IRa↔IRa 拷贝）
static int32_t computeSyntenyBonus(const ExtendedBlock& b,
                                   const std::vector<ExtendedBlock>& accepted,
                                   const std::vector<OrgRec>& refRecs,
                                   const std::vector<OrgRec>& qryRecs) {
    constexpr int64_t MAX_ADJ = 2500;
    const OrgRec& rr = refRecs[b.rrec];
    const OrgRec& qr = qryRecs[b.qrec];
    auto cycGap = [](int64_t fromEnd, int64_t toStart, int64_t L, bool circ) -> int64_t {
        int64_t d = toStart - fromEnd;
        if (circ && L > 0) {
            d %= L;
            if (d < -MAX_ADJ) d += L;
            if (d > L - MAX_ADJ) d -= L;
        }
        return d;
    };
    int32_t bonus = 0;
    for (const auto& p : accepted) {
        if (p.ambiguous || p.rrec != b.rrec || p.qrec != b.qrec || p.strand != b.strand) continue;
        // 检查 p 在 b 左侧紧邻共线
        const int64_t drL = cycGap(p.rEnd, b.rStart, rr.len(), rr.circular);
        const int64_t dqL = cycGap(p.qEnd, b.qStart, qr.len(), qr.circular);
        if (drL >= -200 && drL <= MAX_ADJ && dqL >= -200 && dqL <= MAX_ADJ) bonus += 500;
        // 检查 b 在 p 左侧紧邻共线
        const int64_t drR = cycGap(b.rEnd, p.rStart, rr.len(), rr.circular);
        const int64_t dqR = cycGap(b.qEnd, p.qStart, qr.len(), qr.circular);
        if (drR >= -200 && drR <= MAX_ADJ && dqR >= -200 && dqR <= MAX_ADJ) bonus += 500;
    }
    return std::min<int32_t>(bonus, 1000);
}

static bool passesFinalBlockFilter(const ExtendedBlock& b, const Opt& opt) {
    const int64_t spanLen = std::max(b.rEnd - b.rStart, b.qEnd - b.qStart);
    const double id = b.alen > 0 ? (double)b.matches / (double)b.alen : 0.0;
    return spanLen >= opt.minBlockLen && b.score >= opt.minBlockScore && id >= opt.minBlockId;
}

// 负分错配口袋局部替换（救援被长共线块强行跨过的微倒位）：
// 若候选高一致反链短块完全落入某主块的负分错配口袋（局部得分 < 0 且局部一致率 <= 0.45，替换净增 >= 120），
// 从主块中挖除该负分口袋（一分为二）并接纳该微倒位为主块，严格提升全局比对总分。
static bool tryReplaceNegativePocket(const ExtendedBlock& cand,
                                     std::vector<ExtendedBlock>& primaries,
                                     std::vector<std::vector<uint8_t>>& covR,
                                     std::vector<std::vector<uint8_t>>& covQ,
                                     const std::vector<OrgRec>& refRecs,
                                     const std::vector<OrgRec>& qryRecs,
                                     const Opt& opt,
                                     const AlignParams& ap) {
    if (cand.score < 40 * ap.match || cand.alen < opt.minBlockLen) return false;
    if ((double)cand.matches / (double)cand.alen < 0.70) return false;

    const OrgRec& rr = refRecs[cand.rrec];
    const OrgRec& qr = qryRecs[cand.qrec];
    const int64_t Lr = rr.len(), Lq = qr.len();

    // 标记 cand 自身占据的 ref / query 原坐标集合
    std::vector<uint8_t> punchR((size_t)Lr, 0), punchQ((size_t)Lq, 0);
    {
        int64_t r = cand.rStart, q = cand.qStart;
        for (const auto& cop : cand.cigar) {
            for (uint32_t k = 0; k < cop.len; ++k) {
                if (cop.op == '=' || cop.op == 'X') {
                    const int64_t rP = rr.circular ? (r % Lr) : r;
                    const int64_t qP = qr.circular ? (q % Lq) : q;
                    const int64_t qF = cand.strand ? (Lq - 1 - qP) : qP;
                    punchR[(size_t)rP] = 1;
                    punchQ[(size_t)qF] = 1;
                    ++r; ++q;
                } else if (cop.op == 'D') {
                    const int64_t rP = rr.circular ? (r % Lr) : r;
                    punchR[(size_t)rP] = 1;
                    ++r;
                } else if (cop.op == 'I') {
                    const int64_t qP = qr.circular ? (q % Lq) : q;
                    const int64_t qF = cand.strand ? (Lq - 1 - qP) : qP;
                    punchQ[(size_t)qF] = 1;
                    ++q;
                }
            }
        }
    }

    // 寻找唯一覆盖 cand 且链向相反的主块 P（同时检查 ref 与 query 双轴，绝不引入跨块重叠）
    auto qFwdSpanLocal = [&](const ExtendedBlock& b, int64_t& s0, int64_t& e0) {
        const int64_t bLq = qryRecs[b.qrec].len();
        const int64_t qLen = b.qEnd - b.qStart;
        if (!b.strand) { s0 = b.qStart; e0 = b.qEnd; }
        else {
            const int64_t endFwd = bLq - (b.qStart % bLq);
            int64_t stFwd = endFwd - qLen;
            if (qryRecs[b.qrec].circular) stFwd = ((stFwd % bLq) + bLq) % bLq;
            s0 = stFwd; e0 = stFwd + qLen;
        }
    };
    int64_t cQS = 0, cQE = 0;
    qFwdSpanLocal(cand, cQS, cQE);

    int hostIdx = -1;
    for (size_t pi = 0; pi < primaries.size(); ++pi) {
        const auto& P = primaries[pi];
        bool ov = false;
        if (P.rrec == cand.rrec &&
            axisOverlap(P.rStart, P.rEnd, cand.rStart, cand.rEnd, Lr, rr.circular) > 0) {
            ov = true;
        }
        if (!ov && P.qrec == cand.qrec) {
            int64_t pQS = 0, pQE = 0;
            qFwdSpanLocal(P, pQS, pQE);
            if (axisOverlap(pQS, pQE, cQS, cQE, Lq, qr.circular) > 0) ov = true;
        }
        if (!ov) continue;
        if (P.rrec != cand.rrec || P.qrec != cand.qrec || P.strand == cand.strand) return false;
        if (hostIdx >= 0) return false; // 跨多个主块，保守不替换
        hostIdx = (int)pi;
    }
    if (hostIdx < 0) return false;
    const ExtendedBlock& P = primaries[(size_t)hostIdx];

    // 统计 P 在 punchR / punchQ 口袋内的精确局部得分与一致率
    int32_t pLocScore = 0, pLocMatches = 0, pLocAlen = 0;
    {
        int64_t r = P.rStart, q = P.qStart;
        char inGapOp = 0;
        int32_t inGapRun = 0;
        auto flushGap = [&]() {
            if (inGapRun > 0) {
                pLocScore -= ap.gapPenalty(inGapRun);
                inGapRun = 0;
                inGapOp = 0;
            }
        };
        for (const auto& cop : P.cigar) {
            for (uint32_t k = 0; k < cop.len; ++k) {
                const int64_t rP = rr.circular ? (r % Lr) : r;
                const int64_t qP = qr.circular ? (q % Lq) : q;
                const int64_t qF = P.strand ? (Lq - 1 - qP) : qP;
                bool inPocket = false;
                if (cop.op == '=' || cop.op == 'X') inPocket = (punchR[(size_t)rP] || punchQ[(size_t)qF]);
                else if (cop.op == 'D') inPocket = (punchR[(size_t)rP] != 0);
                else if (cop.op == 'I') inPocket = (punchQ[(size_t)qF] != 0);

                if (inPocket) {
                    ++pLocAlen;
                    if (cop.op == '=') { flushGap(); pLocScore += ap.match; ++pLocMatches; }
                    else if (cop.op == 'X') { flushGap(); pLocScore -= ap.mismatch; }
                    else {
                        if (inGapOp != cop.op) { flushGap(); inGapOp = cop.op; }
                        ++inGapRun;
                    }
                } else {
                    flushGap();
                }
                if (cop.op == '=' || cop.op == 'X') { ++r; ++q; }
                else if (cop.op == 'D') ++r;
                else if (cop.op == 'I') ++q;
            }
        }
        flushGap();
    }
    if (pLocAlen < 40 || pLocScore >= 0) return false;
    const double candId = (double)cand.matches / (double)cand.alen;
    const double pLocId = (double)pLocMatches / (double)pLocAlen;
    if (pLocId > 0.60 || candId - pLocId < 0.20) return false;
    if (cand.score - pLocScore < 60 * ap.match) return false;

    // 从主块 P 中挖除口袋（分成左右两段），更新覆盖并接纳微倒位 cand
    std::vector<std::vector<uint8_t>> tmpR(refRecs.size()), tmpQ(qryRecs.size());
    tmpR[cand.rrec] = std::move(punchR);
    tmpQ[cand.qrec] = std::move(punchQ);
    bool dummyOv = false;
    auto splitP = carveAgainstCoverage(P, tmpR, tmpQ, refRecs, qryRecs, ap, dummyOv);

    // 清除旧 P 覆盖（通过按其余主块重建相关记录覆盖，安全无残留）
    primaries.erase(primaries.begin() + hostIdx);
    for (auto& sp : splitP) {
        if (passesFinalBlockFilter(sp, opt)) {
            sp.primary = true;
            primaries.push_back(std::move(sp));
        }
    }
    ExtendedBlock accepted = cand;
    accepted.primary = true;
    primaries.push_back(std::move(accepted));

    std::fill(covR[cand.rrec].begin(), covR[cand.rrec].end(), 0);
    std::fill(covQ[cand.qrec].begin(), covQ[cand.qrec].end(), 0);
    for (const auto& blk : primaries) {
        if (blk.rrec == cand.rrec || blk.qrec == cand.qrec) {
            markBlockCoverage(blk, covR, covQ, refRecs, qryRecs);
        }
    }
    return true;
}

// 可选的线性 1to1 后处理。只在同一无歧义主块内拆分，保留所有非目标列，
// 不全局释放 I/D 占用。移位必须另有次级块证据，短倒位必须有双侧精确锚点。
static void rescueAnchoredStructure(std::vector<ExtendedBlock>& primary,
                                    std::vector<ExtendedBlock>& secondary,
                                    const std::vector<OrgRec>& refs, const std::vector<OrgRec>& qrys,
                                    std::vector<std::vector<uint8_t>>& covQ,
                                    const Opt& opt, const AlignParams& ap) {
    constexpr int anchor = 24, slip = 8;
    for (size_t pi = 0; pi < primary.size(); ++pi) {
        const auto& p = primary[pi];
        const auto& rr = refs[p.rrec];
        const auto& qr = qrys[p.qrec];
        if (p.ambiguous || rr.circular || qr.circular) continue;
        const auto& ops = p.cigar;
        auto anchored = [&](size_t i) { return ops[i].op == '=' && ops[i].len >= anchor; };
        // 同源重复或反向拷贝都不强制归属。两轴各自必须只有一个中央 32-mer。
        auto unique = [&](const int8_t* key, const std::vector<OrgRec>& recs) {
            int hits = 0;
            std::array<int8_t, 32> revKey{};
            for (int i = 0; i < 32; ++i) revKey[i] = (int8_t)(3 - key[31 - i]);
            for (const auto& rec : recs) {
                const auto* seq = rec.seq.data();
                const auto end = seq + rec.len();
                const int8_t* needles[2] = {key, revKey.data()};
                for (const int8_t* needle : needles) {
                    auto it = seq;
                    while ((it = std::search(it, end, needle, needle + 32)) != end) {
                        if (++hits > 1) return false;
                        ++it;
                    }
                }
            }
            return hits == 1;
        };
        // 在临时覆盖图上回放切分。两轴跨度守恒且全部子块过筛后才统一提交。
        auto replace = [&](const ExtendedBlock& host, ExtendedBlock b) {
            const int64_t n = b.rEnd - b.rStart;
            b.cigar = {{(uint32_t)n, '='}};
            const auto rep = replayCigar(rr.seq.data(), rr.len(), b.rStart, qr.rawData(b.strand),
                                         qr.len(), b.qStart, b.cigar, ap);
            if (!rep.ok || rep.score < opt.minBlockScore || opt.minBlockId > 1.0) return false;
            b.matches = b.alen = (int32_t)n;
            b.score = rep.score;
            b.primary = true;
            const int64_t midR = b.rStart + (n - 32) / 2;
            const int64_t midQ = b.qStart + (n - 32) / 2;
            if (!unique(qr.rawData(b.strand) + midQ, refs) ||
                !unique(rr.seq.data() + midR, qrys)) return false;
            const int64_t q = b.strand ? qr.len() - b.qEnd : b.qStart;
            const int64_t hq = p.strand ? qr.len() - p.qEnd : p.qStart;
            const bool inside = q >= hq && q + n <= hq + p.qEnd - p.qStart;
            auto& occupied = covQ[p.qrec];
            if (!inside && std::any_of(occupied.begin() + q, occupied.begin() + q + n,
                                       [](uint8_t x) { return x != 0; })) return false;
            std::vector<std::vector<uint8_t>> mr(refs.size()), mq(qrys.size());
            mr[p.rrec].resize(rr.len());
            mq[p.qrec].resize(qr.len());
            markBlockCoverage(b, mr, mq, refs, qrys);
            bool overlap = false;
            auto pieces = carveAgainstCoverage(host, mr, mq, refs, qrys, ap, overlap);
            if (!overlap || pieces.empty() || pieces.size() > 3) return false;
            int64_t rSpan = n, qSpan = inside ? n : 0, score = b.score;
            for (const auto& piece : pieces) {
                if (!passesFinalBlockFilter(piece, opt)) return false;
                rSpan += piece.rEnd - piece.rStart;
                qSpan += piece.qEnd - piece.qStart;
                score += piece.score;
            }
            if (rSpan != p.rEnd - p.rStart || qSpan != p.qEnd - p.qStart ||
                score - p.score < 40 * ap.match) return false;
            std::fill(occupied.begin() + q, occupied.begin() + q + n, 1);
            primary[pi] = std::move(b);
            for (auto& piece : pieces) primary.push_back(std::move(piece));
            return true;
        };
        // 仅在相邻精确匹配中滑移完整缺口。子块回放会拒绝所有非等价滑移。
        auto relocate = [&](size_t d, int64_t r, int64_t q) {
            const int64_t n = ops[d].len;
            if (n < std::max(60, opt.minBlockLen) || !d || d + 1 == ops.size() ||
                !anchored(d - 1) || !anchored(d + 1)) return false;
            for (auto it = secondary.begin(); it != secondary.end(); ++it) {
                if (it->ambiguous || it->rrec != p.rrec || it->qrec != p.qrec ||
                    it->rStart > r + slip || it->rEnd < r + n - slip) continue;
                int64_t x = it->rStart, y = it->qStart;
                for (auto op : it->cigar) {
                    if (op.op == '=' && op.len >= n) {
                        for (int k = 0; k <= 2 * slip; ++k) {
                            int delta = k % 2 ? -(k + 1) / 2 : k / 2;
                            const int64_t start = r + delta, dest = y + start - x;
                            if (start < x || start + n > x + op.len) continue;
                            const int64_t t = it->strand == p.strand ? dest : qr.len() - dest - n;
                            if (t + n > q - anchor && t < q + anchor) continue;
                            ExtendedBlock h = p;
                            h.cigar[d - 1].len += delta;
                            h.cigar[d + 1].len -= delta;
                            if (t < p.qEnd && t + n > p.qStart) {
                                int64_t pos = p.qStart;
                                bool found = false;
                                for (size_t j = 0; j < ops.size(); ++j) {
                                    if (ops[j].op == 'I' && ops[j].len == n && std::abs(pos - t) <= slip &&
                                        j && j + 1 < ops.size() && anchored(j - 1) && anchored(j + 1)) {
                                        h.cigar[j - 1].len += t - pos;
                                        h.cigar[j + 1].len -= t - pos;
                                        found = true;
                                        break;
                                    }
                                    if (ops[j].op != 'D') pos += ops[j].len;
                                }
                                if (!found) continue;
                            }
                            ExtendedBlock b = *it;
                            b.rStart = start; b.rEnd = start + n;
                            b.qStart = dest; b.qEnd = dest + n;
                            if (replace(h, std::move(b))) { secondary.erase(it); return true; }
                        }
                    }
                    if (op.op != 'I') x += op.len;
                    if (op.op != 'D') y += op.len;
                }
            }
            return false;
        };
        int64_t r = p.rStart, q = p.qStart, leftR = -1, leftQ = -1;
        for (size_t i = 0; i < ops.size(); ++i) {
            const auto op = ops[i];
            if (opt.rescueRelocation && op.op == 'D' && relocate(i, r, q)) break;
            if (opt.rescueShortInv && opt.minBlockLen <= 60 && anchored(i)) {
                const int64_t gapR = r - leftR, gapQ = q - leftQ;
                // 在相邻长精确锚点间搜索：主比对可把真实小倒位表示成一串 mismatch / I / D，
                // 故不假定口袋本身也是 '=' 或恰好等长。所有候选仍需双侧逐碱基精确锚定及回放。
                if (leftR >= 24 && leftQ >= 24 && gapR >= 24 && gapR <= 96 &&
                    gapQ >= 24 && gapQ <= 96 && r + anchor <= rr.len() && q + anchor <= qr.len()) {
                    bool accepted = false;
                    const int8_t* pQ = qr.rawData(p.strand);
                    for (int len = 40; len <= 59 && !accepted; ++len) {
                        for (int dr = -slip; dr <= gapR + slip - len && !accepted; ++dr) {
                            const int64_t r0 = leftR + dr;
                            if (r0 < anchor || r0 + len + anchor > rr.len()) continue;
                            for (int dq = -slip; dq <= gapQ + slip - len; ++dq) {
                                const int64_t q0 = leftQ + dq;
                                if (q0 < anchor || q0 + len + anchor > qr.len()) continue;
                                bool exact = true;
                                for (int z = 0; z < anchor && exact; ++z) {
                                    exact = baseEq(rr.seq[r0 - anchor + z], pQ[q0 - anchor + z]) &&
                                            baseEq(rr.seq[r0 + len + z], pQ[q0 + len + z]);
                                }
                                if (!exact) continue;
                                ExtendedBlock b;
                                b.rrec = p.rrec; b.qrec = p.qrec; b.strand = !p.strand;
                                b.rStart = r0; b.rEnd = r0 + len;
                                b.qStart = qr.len() - q0 - len; b.qEnd = qr.len() - q0;
                                if (replace(p, std::move(b))) { accepted = true; break; }
                            }
                        }
                    }
                    if (accepted) break;
                }
                leftR = r + op.len; leftQ = q + op.len;
            }
            if (op.op != 'I') r += op.len;
            if (op.op != 'D') q += op.len;
        }
    }
}

// 竞争性主次归属（1to1 / all）：
//   1) 无歧义主块优先于对称歧义重复块（防止孤立对称 IR 抢占带侧翼锚定块的位置）；
//   2) 双轴原坐标冲突裁切（含中部一分为二）+ 残余重入队竞争 + 共线支持 + 对称 IR 歧义标记；
//   3) 负分错配口袋局部替换（救援被长共线块跨过的微倒位）。
struct CompetitionTelemetry {
    size_t inputBlocks = 0;
    size_t dedupedBlocks = 0;
    uint64_t overlapCarveOrigins = 0;
    uint64_t primaryWithoutOverlap = 0;
    uint64_t secondaryOriginals = 0;
    uint64_t requeuedPieces = 0;
    uint64_t filteredPieces = 0;
    uint64_t negativePocketReplacements = 0;
};

static std::vector<ExtendedBlock> resolveCompetition(std::vector<ExtendedBlock> blocks,
                                                     const std::vector<OrgRec>& refRecs,
                                                     const std::vector<OrgRec>& qryRecs,
                                                     const Opt& opt,
                                                     const AlignParams& ap,
                                                     size_t& nPrimaryOut,
                                                     size_t& nSecondaryOut,
                                                     size_t& nAmbigOut,
                                                     CompetitionTelemetry* telemetry = nullptr) {
    if (telemetry) telemetry->inputBlocks = blocks.size();
    auto deduped = dedupRedundantBlocks(std::move(blocks), refRecs, qryRecs);
    if (telemetry) telemetry->dedupedBlocks = deduped.size();
    nPrimaryOut = 0; nSecondaryOut = 0; nAmbigOut = 0;

    if (opt.assignMode == "all") {
        for (auto& b : deduped) { b.primary = true; ++nPrimaryOut; }
        return deduped;
    }

    std::vector<std::vector<uint8_t>> covR(refRecs.size()), covQ(qryRecs.size());
    for (size_t i = 0; i < refRecs.size(); ++i) covR[i].assign((size_t)refRecs[i].len(), 0);
    for (size_t i = 0; i < qryRecs.size(); ++i) covQ[i].assign((size_t)qryRecs[i].len(), 0);

    auto qFwdSpan = [&](const ExtendedBlock& b, int64_t& s0, int64_t& e0) {
        const int64_t Lq = qryRecs[b.qrec].len();
        const int64_t qLen = b.qEnd - b.qStart;
        if (!b.strand) {
            s0 = b.qStart;
            e0 = b.qEnd;
        } else {
            const int64_t endFwd = Lq - (b.qStart % Lq);
            int64_t stFwd = endFwd - qLen;
            if (qryRecs[b.qrec].circular) stFwd = ((stFwd % Lq) + Lq) % Lq;
            s0 = stFwd;
            e0 = stFwd + qLen;
        }
    };

    struct WorkItem {
        ExtendedBlock blk;
        bool isOriginal = true;
        bool initAmbig = false; // 原始池中是否存在同轴 >=80% 重叠且得分近似等价的竞争拷贝
    };
    std::vector<WorkItem> work;
    work.reserve(deduped.size() * 2);
    for (auto& b : deduped) work.push_back({std::move(b), true, false});

    // 预检原始池中的对称等价重复块（如无侧翼孤立 IR contig）：
    // 必须是“同轴高度重叠(>=80%)且另一轴映射到不同位点或相反链”的真正竞争替代项，避免将同位点冗余副本误判为歧义
    for (size_t i = 0; i < work.size(); ++i) {
        const auto& a = work[i].blk;
        const auto& rr = refRecs[a.rrec];
        const auto& qr = qryRecs[a.qrec];
        const int64_t rSpanA = a.rEnd - a.rStart;
        const int64_t qSpanA = a.qEnd - a.qStart;
        int64_t qSA = 0, qEA = 0;
        qFwdSpan(a, qSA, qEA);
        const int32_t tol = std::max<int32_t>(20, a.score / 200);
        for (size_t j = 0; j < work.size(); ++j) {
            if (i == j) continue;
            const auto& b = work[j].blk;
            if (std::abs(a.score - b.score) > tol) continue;
            const int64_t rSpanB = b.rEnd - b.rStart;
            const int64_t qSpanB = b.qEnd - b.qStart;
            bool ovRHigh = false, ovQHigh = false;
            if (b.rrec == a.rrec && rSpanA > 0 && rSpanB > 0) {
                const int64_t ovR = axisOverlap(a.rStart, a.rEnd, b.rStart, b.rEnd, rr.len(), rr.circular);
                if (ovR * 100 >= 80 * std::min(rSpanA, rSpanB)) ovRHigh = true;
            }
            if (b.qrec == a.qrec && qSpanA > 0 && qSpanB > 0) {
                int64_t qSB = 0, qEB = 0;
                qFwdSpan(b, qSB, qEB);
                const int64_t ovQ = axisOverlap(qSA, qEA, qSB, qEB, qr.len(), qr.circular);
                if (ovQ * 100 >= 80 * std::min(qSpanA, qSpanB)) ovQHigh = true;
            }
            const bool samePlacement = (b.rrec == a.rrec && b.qrec == a.qrec && b.strand == a.strand && ovRHigh && ovQHigh);
            if ((ovRHigh || ovQHigh) && !samePlacement) { work[i].initAmbig = true; break; }
        }
    }

    std::vector<ExtendedBlock> primaries;
    std::vector<ExtendedBlock> secondaries;

    while (!work.empty()) {
        // 两级优先：先分配全部无初始对称歧义块（initAmbig==false），再分配对称歧义块（防止孤立 IR 抢占带侧翼主块）
        bool anyUnambig = false;
        for (const auto& w : work) { if (!w.initAmbig) { anyUnambig = true; break; } }

        size_t bestIdx = 0;
        bool hasBest = false;
        int32_t bestEff = INT32_MIN;
        for (size_t i = 0; i < work.size(); ++i) {
            if (anyUnambig && work[i].initAmbig) continue;
            const auto& b = work[i].blk;
            const int32_t eff = b.score + computeSyntenyBonus(b, primaries, refRecs, qryRecs);
            bool better = !hasBest || (eff > bestEff);
            if (!better && eff == bestEff) {
                const auto& bestB = work[bestIdx].blk;
                if (b.score != bestB.score) better = b.score > bestB.score;
                else if (b.rrec != bestB.rrec) better = b.rrec < bestB.rrec;
                else if (b.rStart != bestB.rStart) better = b.rStart < bestB.rStart;
                else if (b.qrec != bestB.qrec) better = b.qrec < bestB.qrec;
                else if (b.qStart != bestB.qStart) better = b.qStart < bestB.qStart;
                else better = b.strand < bestB.strand;
            }
            if (better) { bestIdx = i; bestEff = eff; hasBest = true; }
        }

        WorkItem cur = std::move(work[bestIdx]);
        work.erase(work.begin() + (long)bestIdx);

        bool hadOv = false;
        auto pieces = carveAgainstCoverage(cur.blk, covR, covQ, refRecs, qryRecs, ap, hadOv);
        if (!hadOv) {
            if (telemetry) ++telemetry->primaryWithoutOverlap;
            const int32_t synCur = computeSyntenyBonus(cur.blk, primaries, refRecs, qryRecs);
            const int32_t tol = std::max<int32_t>(20, cur.blk.score / 200);
            int64_t qS1 = 0, qE1 = 0;
            qFwdSpan(cur.blk, qS1, qE1);
            const auto& rr = refRecs[cur.blk.rrec];
            const auto& qr = qryRecs[cur.blk.qrec];
            const int64_t rSpan1 = cur.blk.rEnd - cur.blk.rStart;
            const int64_t qSpan1 = cur.blk.qEnd - cur.blk.qStart;

            // 若该块本身无邻接共线支持且在初始池属对称等价重复（如孤立 IR contig），保留歧义标记
            if (cur.initAmbig && synCur == 0) cur.blk.ambiguous = true;

            for (auto& other : work) {
                const auto& ob = other.blk;
                const int64_t rSpan2 = ob.rEnd - ob.rStart;
                const int64_t qSpan2 = ob.qEnd - ob.qStart;
                bool ovRHigh = false, ovQHigh = false;
                if (ob.rrec == cur.blk.rrec && rSpan1 > 0 && rSpan2 > 0) {
                    const int64_t ovR = axisOverlap(cur.blk.rStart, cur.blk.rEnd, ob.rStart, ob.rEnd, rr.len(), rr.circular);
                    if (ovR * 100 >= 80 * std::min(rSpan1, rSpan2)) ovRHigh = true;
                }
                if (ob.qrec == cur.blk.qrec && qSpan1 > 0 && qSpan2 > 0) {
                    int64_t qS2 = 0, qE2 = 0;
                    qFwdSpan(ob, qS2, qE2);
                    const int64_t ovQ = axisOverlap(qS1, qE1, qS2, qE2, qr.len(), qr.circular);
                    if (ovQ * 100 >= 80 * std::min(qSpan1, qSpan2)) ovQHigh = true;
                }
                const bool samePlacement = (ob.rrec == cur.blk.rrec && ob.qrec == cur.blk.qrec && ob.strand == cur.blk.strand && ovRHigh && ovQHigh);
                if (!(ovRHigh || ovQHigh) || samePlacement) continue;
                const int32_t synOther = computeSyntenyBonus(ob, primaries, refRecs, qryRecs);
                const int32_t effOther = ob.score + synOther;
                if (synOther >= synCur && bestEff - effOther <= tol) {
                    bool oHadOv = false;
                    auto oPcs = carveAgainstCoverage(ob, covR, covQ, refRecs, qryRecs, ap, oHadOv);
                    int32_t oMaxSc = 0;
                    for (const auto& op : oPcs) oMaxSc = std::max(oMaxSc, op.score);
                    if (!oHadOv || bestEff - (oMaxSc + synOther) <= tol) {
                        cur.blk.ambiguous = true;
                        other.blk.ambiguous = true;
                    }
                }
            }

            cur.blk.primary = true;
            markBlockCoverage(cur.blk, covR, covQ, refRecs, qryRecs);
            primaries.push_back(std::move(cur.blk));
        } else {
            if (telemetry) ++telemetry->overlapCarveOrigins;
            // 若完全（或几乎完全，无有效残余块）落入已有相反链主块的负分错配口袋（如被长块跨过的微倒位），执行负分口袋局部替换
            bool hasValidPiece = false;
            for (const auto& p : pieces) {
                if (passesFinalBlockFilter(p, opt)) { hasValidPiece = true; break; }
            }
            if (!hasValidPiece &&
                tryReplaceNegativePocket(cur.blk, primaries, covR, covQ, refRecs, qryRecs, opt, ap)) {
                if (telemetry) ++telemetry->negativePocketReplacements;
                continue;
            }
            if (cur.isOriginal) {
                ExtendedBlock sec = cur.blk;
                sec.primary = false;
                if (cur.initAmbig) sec.ambiguous = true;
                secondaries.push_back(std::move(sec));
                if (telemetry) ++telemetry->secondaryOriginals;
            }
            for (auto& p : pieces) {
                if (passesFinalBlockFilter(p, opt)) {
                    work.push_back({std::move(p), false, cur.initAmbig});
                    if (telemetry) ++telemetry->requeuedPieces;
                } else if (telemetry) {
                    ++telemetry->filteredPieces;
                }
            }
        }
    }

    if (opt.rescueRelocation || opt.rescueShortInv)
        rescueAnchoredStructure(primaries, secondaries, refRecs, qryRecs, covQ, opt, ap);
    nPrimaryOut = primaries.size();
    nAmbigOut = 0;
    for (const auto& b : primaries) if (b.ambiguous) ++nAmbigOut;

    std::vector<ExtendedBlock> out = std::move(primaries);
    if (opt.emitSecondary) {
        nSecondaryOut = secondaries.size();
        for (auto& s : secondaries) out.push_back(std::move(s));
    }
    return out;
}

static inline char codeToChar(int8_t b) {
    static const char T[4] = {'A', 'C', 'G', 'T'};
    return (b >= 0 && b < 4) ? T[b] : 'N';
}

// UCSC MAF 输出（严格遵守负链 start = L - e, size = e - s, 反向互补序列规范）
static bool writeMaf(const char* path, const std::vector<ExtendedBlock>& blocks,
                     const std::vector<OrgRec>& refRecs, const std::vector<OrgRec>& qryRecs) {
    FILE* f = fopen(path, "w");
    if (!f) { fprintf(stderr, "ERROR: cannot write MAF %s\n", path); return false; }
    fprintf(f, "##maf version=1 scoring=wga3\n\n");
    std::string rAln, qAln;
    for (const auto& b : blocks) {
        const OrgRec& rr = refRecs[b.rrec];
        const OrgRec& qr = qryRecs[b.qrec];
        const int8_t* rSeq = rr.seq.data();
        const int8_t* qSeq = qr.rawData(b.strand); // strand==1 时已是反向互补序列，且 b.qStart == L - qeFwd
        rAln.clear(); qAln.clear();
        rAln.reserve((size_t)b.alen + 8);
        qAln.reserve((size_t)b.alen + 8);
        int64_t r = b.rStart, q = b.qStart;
        for (const auto& cop : b.cigar) {
            for (uint32_t k = 0; k < cop.len; ++k) {
                if (cop.op == '=' || cop.op == 'X') {
                    rAln.push_back(codeToChar(rSeq[r++]));
                    qAln.push_back(codeToChar(qSeq[q++]));
                } else if (cop.op == 'D') {
                    rAln.push_back(codeToChar(rSeq[r++]));
                    qAln.push_back('-');
                } else if (cop.op == 'I') {
                    rAln.push_back('-');
                    qAln.push_back(codeToChar(qSeq[q++]));
                }
            }
        }
        const int64_t rSize = b.rEnd - b.rStart;
        const int64_t qSize = b.qEnd - b.qStart;
        fprintf(f, "a score=%d tp=%c", b.score, b.primary ? 'P' : 'S');
        if (b.blockGroup > 0) fprintf(f, " bg=%d", b.blockGroup);
        if (b.ambiguous) fprintf(f, " am=1");
        fprintf(f, "\n");
        fprintf(f, "s %s %lld %lld + %lld %s\n",
                rr.name.c_str(), (long long)b.rStart, (long long)rSize, (long long)rr.len(), rAln.c_str());
        fprintf(f, "s %s %lld %lld %c %lld %s\n\n",
                qr.name.c_str(), (long long)b.qStart, (long long)qSize, b.strand ? '-' : '+',
                (long long)qr.len(), qAln.c_str());
    }
    fclose(f);
    return true;
}

// 长序列模式参考骨架 FASTA 输出（仅投影 tp:A:P 主块；丢弃 query 相对 ref 的插入列）
static bool writeOrgMsa(const char* path, const std::vector<ExtendedBlock>& blocks,
                        const std::vector<OrgRec>& refRecs, const std::vector<OrgRec>& qryRecs) {
    std::vector<std::string> proj(refRecs.size());
    int64_t totalCol = 0;
    for (size_t i = 0; i < refRecs.size(); ++i) {
        proj[i].assign((size_t)refRecs[i].len(), '-');
        totalCol += refRecs[i].len();
    }
    int64_t filled = 0;
    for (const auto& b : blocks) {
        if (!b.primary) continue;
        const OrgRec& qr = qryRecs[b.qrec];
        const int8_t* qSeq = qr.rawData(b.strand);
        std::string& dst = proj[b.rrec];
        int64_t r = b.rStart, q = b.qStart;
        for (const auto& cop : b.cigar) {
            for (uint32_t k = 0; k < cop.len; ++k) {
                if (cop.op == '=' || cop.op == 'X') {
                    if (r >= 0 && r < (int64_t)dst.size()) {
                        if (dst[(size_t)r] == '-') ++filled;
                        dst[(size_t)r] = codeToChar(qSeq[q]);
                    }
                    ++r; ++q;
                } else if (cop.op == 'D') {
                    ++r;
                } else if (cop.op == 'I') {
                    ++q; // 骨架投影丢弃 query 插入列
                }
            }
        }
    }
    FILE* f = fopen(path, "w");
    if (!f) { fprintf(stderr, "ERROR: cannot write MSA %s\n", path); return false; }
    for (size_t i = 0; i < refRecs.size(); ++i) {
        fprintf(f, ">%s\n", refRecs[i].name.c_str());
        const std::string& s = proj[i];
        for (size_t p = 0; p < s.size(); p += 60) {
            fprintf(f, "%.*s\n", (int)std::min<size_t>(60, s.size() - p), s.c_str() + p);
        }
    }
    fclose(f);
    fprintf(stderr, "[msa] %s: %zu 条 / %lld 列，主块投影已填 %lld (%.2f%%；注：参考骨架投影丢弃 query 插入列)\n",
            path, refRecs.size(), (long long)totalCol, (long long)filled,
            totalCol ? 100.0 * (double)filled / (double)totalCol : 0.0);
    return true;
}

// 独立全矩阵 2D 双段仿射 Gotoh 暴力参考实现（仅用于 --selftest 对拍验证）
static void bruteGotoh2Piece(const int8_t* a, int la, const int8_t* b, int lb, const AlignParams& ap,
                             int32_t& globalScoreOut, int32_t& bestPrefScoreOut, int32_t& bestIOut, int32_t& bestJOut) {
    const int32_t NEG = GotohWavefront::NEG;
    const int W = lb + 1;
    const size_t N = (size_t)(la + 1) * (size_t)W;
    std::vector<int32_t> H(N, NEG), E1(N, NEG), F1(N, NEG), E2(N, NEG), F2(N, NEG);
    auto at = [&](int i, int j) -> size_t { return (size_t)i * (size_t)W + (size_t)j; };
    H[at(0, 0)] = 0;
    for (int j = 1; j <= lb; ++j) {
        E1[at(0, j)] = -(ap.o1 + j * ap.e1);
        E2[at(0, j)] = -(ap.o2 + j * ap.e2);
        H[at(0, j)] = std::max(E1[at(0, j)], E2[at(0, j)]);
    }
    for (int i = 1; i <= la; ++i) {
        F1[at(i, 0)] = -(ap.o1 + i * ap.e1);
        F2[at(i, 0)] = -(ap.o2 + i * ap.e2);
        H[at(i, 0)] = std::max(F1[at(i, 0)], F2[at(i, 0)]);
    }
    bestPrefScoreOut = 0; bestIOut = 0; bestJOut = 0;
    for (int i = 1; i <= la; ++i) {
        for (int j = 1; j <= lb; ++j) {
            const int32_t m = H[at(i - 1, j - 1)] + ap.sub(a[i - 1], b[j - 1]);
            const int32_t e1 = std::max(H[at(i, j - 1)] - ap.o1 - ap.e1, E1[at(i, j - 1)] - ap.e1);
            const int32_t e2 = std::max(H[at(i, j - 1)] - ap.o2 - ap.e2, E2[at(i, j - 1)] - ap.e2);
            const int32_t f1 = std::max(H[at(i - 1, j)] - ap.o1 - ap.e1, F1[at(i - 1, j)] - ap.e1);
            const int32_t f2 = std::max(H[at(i - 1, j)] - ap.o2 - ap.e2, F2[at(i - 1, j)] - ap.e2);
            const int32_t h = std::max({m, e1, f1, e2, f2});
            H[at(i, j)] = h; E1[at(i, j)] = e1; E2[at(i, j)] = e2; F1[at(i, j)] = f1; F2[at(i, j)] = f2;
            if (h > bestPrefScoreOut) { bestPrefScoreOut = h; bestIOut = i; bestJOut = j; }
        }
    }
    globalScoreOut = H[at(la, lb)];
}

// ---------------------------------------------------------------- selftest (M0 + M1 + M2)

template <int K, bool LegacyMod>
static bool testScanAndParallel(uint32_t mod, const char* tag) {
    // 构造多记录 + 含 N 的序列，验证单线程扫描与暴力实现逐位一致，以及 1/2/4/16 线程计数与填充一致
    std::mt19937 rng(123);
    std::vector<int8_t> enc;
    // 模拟 3 条记录（含跨边界 N 间隔）及首尾无效 PAD
    for (int k = 0; k < PAD; ++k) enc.push_back(-1);
    for (int rec = 0; rec < 3; ++rec) {
        const int rlen = (rec == 0) ? 1700 : (rec == 1 ? 1300 : 1000);
        for (int i = 0; i < rlen; ++i) enc.push_back((int8_t)(rng() & 3));
        if (rec < 2) for (int g = 0; g < 120; ++g) enc.push_back(-1);
    }
    for (int k = 0; k < PAD; ++k) enc.push_back(-1);
    // 内部再掺入孤立 N
    for (size_t i = PAD + 17; i + PAD < enc.size(); i += 73) enc[i] = -1;

    const int64_t n = (int64_t)enc.size();
    const int64_t validLo = PAD;
    const int64_t validHi = n - PAD - K + 1;

    auto bruteSeed = [&](int64_t s, uint32_t& merOut) -> bool {
        uint32_t mer = 0;
        for (int t = 0; t < K; ++t) {
            const int b = enc[(size_t)(s + t)];
            if (b < 0) return false;
            mer = (mer << 2) | (uint32_t)b;
        }
        merOut = mer;
        return seedSampled<LegacyMod>(mer, mod);
    };
    auto bruteFp = [&](int64_t s, Fp& fp) {
        uint32_t nL = 0, nR = 0, vL = 0, vR = 0;
        for (int t = 0; t < NEAR_LEN; ++t) {
            const int bl = enc[(size_t)(s - NEAR_LEN + t)];
            const int br = enc[(size_t)(s + K + t)];
            nL <<= 2; vL <<= 2;
            if (bl >= 0) { nL |= (uint32_t)bl; vL |= 1u; }
            nR <<= 2; vR <<= 2;
            if (br >= 0) { nR |= (uint32_t)br; vR |= 1u; }
        }
        fp.near64    = (uint64_t)nL | ((uint64_t)nR << 32);
        fp.nearValid = (uint64_t)vL | ((uint64_t)vR << 32);
        fp.farL = fp.farR = 0;
        for (int64_t j = s - NEAR_LEN - FAR_LEN; j + K3 <= s - NEAR_LEN; ++j) {
            int c = 0; bool ok = true;
            for (int t = 0; t < K3; ++t) {
                const int b = enc[(size_t)(j + t)];
                if (b < 0) { ok = false; break; }
                c = (c << 2) | b;
            }
            if (ok) fp.farL |= 1ull << c;
        }
        for (int64_t j = s + K + NEAR_LEN; j + K3 <= s + K + NEAR_LEN + FAR_LEN; ++j) {
            int c = 0; bool ok = true;
            for (int t = 0; t < K3; ++t) {
                const int b = enc[(size_t)(j + t)];
                if (b < 0) { ok = false; break; }
                c = (c << 2) | b;
            }
            if (ok) fp.farR |= 1ull << c;
        }
    };

    // 1) 单次全扫与暴力对拍
    std::vector<Entry> refEntries;
    int fpMismatch = 0, lost = 0, extra = 0;
    std::vector<char> got((size_t)n, 0);
    const ReadLayout rl{false, 0, 0};
    scanSeeds<K, LegacyMod>(enc, validLo, validHi, rl, mod, [&](uint64_t s, uint32_t mer, const Fp& fp) {
        got[(size_t)s] = 1;
        uint32_t bmer = 0;
        if (!bruteSeed((int64_t)s, bmer) || bmer != mer) ++extra;
        Fp bf; bruteFp((int64_t)s, bf);
        if (bf.near64 != fp.near64 || bf.nearValid != fp.nearValid || bf.farL != fp.farL || bf.farR != fp.farR) {
            ++fpMismatch;
        }
        refEntries.push_back({mer, (uint32_t)(s - (uint64_t)PAD), fp});
    });
    for (int64_t s = validLo; s < validHi; ++s) {
        uint32_t bmer = 0;
        if (bruteSeed(s, bmer) && !got[(size_t)s]) ++lost;
    }

    // 2) 多线程 1 / 2 / 4 / 16 计数遍与填充遍严格一致对拍
    int parFail = 0;
    const int64_t span = validHi - validLo;
    for (int nt : {1, 2, 4, 16}) {
        std::vector<int64_t> cnt((size_t)nt, 0), off((size_t)nt + 1, 0);
        {
            std::vector<std::thread> th;
            for (int t = 0; t < nt; ++t) {
                th.emplace_back([&, t] {
                    const int64_t lo = validLo + span * t / nt;
                    const int64_t hi = validLo + span * (t + 1) / nt;
                    int64_t c = 0;
                    forEachSeedPos<K, LegacyMod>(enc, lo, hi, rl, mod, [&](int64_t) { ++c; });
                    cnt[(size_t)t] = c;
                });
            }
            for (auto& x : th) x.join();
        }
        for (int t = 0; t < nt; ++t) off[(size_t)t + 1] = off[(size_t)t] + cnt[(size_t)t];
        std::vector<Entry> par((size_t)off[(size_t)nt]);
        std::vector<int64_t> written((size_t)nt, 0);
        {
            std::vector<std::thread> th;
            for (int t = 0; t < nt; ++t) {
                th.emplace_back([&, t] {
                    const int64_t lo = validLo + span * t / nt;
                    const int64_t hi = validLo + span * (t + 1) / nt;
                    size_t w = (size_t)off[(size_t)t];
                    scanSeeds<K, LegacyMod>(enc, lo, hi, rl, mod, [&](uint64_t s, uint32_t mer, const Fp& fp) {
                        par[w++] = {mer, (uint32_t)(s - (uint64_t)PAD), fp};
                    });
                    written[(size_t)t] = (int64_t)w - off[(size_t)t];
                });
            }
            for (auto& x : th) x.join();
        }
        if (par.size() != refEntries.size()) ++parFail;
        for (int t = 0; t < nt; ++t) if (written[(size_t)t] != cnt[(size_t)t]) ++parFail;
        if (par.size() == refEntries.size()) {
            for (size_t i = 0; i < par.size(); ++i) {
                const Entry& a = par[i];
                const Entry& b = refEntries[i];
                if (a.key != b.key || a.pos != b.pos || a.fp.near64 != b.fp.near64 ||
                    a.fp.nearValid != b.fp.nearValid || a.fp.farL != b.fp.farL || a.fp.farR != b.fp.farR) {
                    ++parFail;
                    break;
                }
            }
        }
    }

    const bool ok = (fpMismatch == 0 && lost == 0 && extra == 0 && parFail == 0);
    printf("[selftest:%s] seeds=%zu fp-mismatch=%d lost=%d extra=%d par-fail=%d -> %s\n",
           tag, refEntries.size(), fpMismatch, lost, extra, parFail, ok ? "PASS" : "FAIL");
    return ok;
}

static int runSelfTest() {
    bool allOk = true;
    allOk &= testScanAndParallel<14, true>(READ_SEED_MOD, "K14-mod7");
    allOk &= testScanAndParallel<9, false>(1, "K9-mod1");
    allOk &= testScanAndParallel<9, false>(3, "K9-mod3");
    allOk &= testScanAndParallel<9, false>(7, "K9-mod7");

    // 验证 nearValid：N vs A 及 N vs N 不得产生匹配
    {
        Fp allA{0ull, 0x5555555555555555ull, 0ull, 0ull};
        Fp allN{0ull, 0ull, 0ull, 0ull};
        int m1 = 0, v1 = 0, m2 = 0, v2 = 0, m3 = 0, v3 = 0;
        nearStats(allA, allN, m1, v1);
        nearStats(allN, allN, m2, v2);
        nearStats(allA, allA, m3, v3);
        const bool ok = (m1 == 0 && v1 == 0 && m2 == 0 && v2 == 0 && m3 == 32 && v3 == 32);
        printf("[selftest:nearValid] A-vs-N=(%d/%d) N-vs-N=(%d/%d) A-vs-A=(%d/%d) -> %s\n",
               m1, v1, m2, v2, m3, v3, ok ? "PASS" : "FAIL");
        allOk &= ok;
    }

    // 验证 DP 不再把 N == N 判作匹配
    {
        std::vector<int8_t> ns(20, -1);
        std::vector<int8_t> seq(20);
        for (int i = 0; i < 20; ++i) seq[(size_t)i] = (int8_t)(i & 3);
        NwOut n1 = nwBandGlobal(ns.data(), 20, ns.data(), 20, 4);
        NwOut n2 = nwFreeEnds(ns.data(), 20, ns.data(), 20);
        NwOut g1 = nwBandGlobal(seq.data(), 20, seq.data(), 20, 4);
        const bool ok = (n1.matches == 0 && n1.score < 0 && n2.matches == 0 && g1.matches == 20 && g1.score == 40);
        printf("[selftest:dp-N] bandGlobal(N,N)=%d/%d freeEnds(N,N)=%d/%d bandGlobal(ACGT)=%d/%d -> %s\n",
               n1.matches, n1.score, n2.matches, n2.score, g1.matches, g1.score, ok ? "PASS" : "FAIL");
        allOk &= ok;
    }

    // 验证 computeMeanSdNoSort 不破坏原始配对顺序
    {
        std::vector<int> a = {10, 1, 9, 2, 8, 3, 7, 4, 6, 5};
        std::vector<int> orig = a;
        double m = 0, sd = 0;
        computeMeanSdNoSort(a, m, sd);
        const bool ok = (a == orig && std::abs(m - 5.5) < 1e-9 && sd > 2.8 && sd < 2.95);
        printf("[selftest:calib-nosort] preserved=%d mean=%.2f sd=%.3f -> %s\n",
               (int)(a == orig), m, sd, ok ? "PASS" : "FAIL");
        allOk &= ok;
    }

    // M1: 验证 OrgIndex 多线程一致、stride/drop 确定性限流及 FarMode::Emp LUT 与暴力计算一致
    {
        std::mt19937 rng(777);
        const char* B = "ACGT";
        std::vector<FastaRec> fRecs(2);
        fRecs[0].name = "c1"; fRecs[1].name = "c2";
        for (int i = 0; i < 6000; ++i) fRecs[0].seq.push_back(B[rng() & 3]);
        for (int i = 0; i < 4000; ++i) fRecs[1].seq.push_back(B[(rng() % 10 < 7) ? ((rng() & 1) ? 0 : 3) : (1 + (rng() & 1))]);
        auto orgRecs = buildOrgRecs(fRecs, false, true);
        OrgIndex idx1, idx8, idxDrop, idxStride;
        bool ok = idx1.build(orgRecs, 1, 1, 0, "stride")
               && idx8.build(orgRecs, 8, 1, 0, "stride")
               && idxDrop.build(orgRecs, 4, 1, 5, "drop")
               && idxStride.build(orgRecs, 4, 1, 5, "stride");
        if (ok) {
            ok &= (idx1.rawIdx.size() == idx8.rawIdx.size() && idx1.idx.size() == idx8.idx.size());
            for (size_t i = 0; ok && i < idx1.idx.size(); ++i) {
                const auto& a = idx1.idx[i];
                const auto& b = idx8.idx[i];
                if (a.key != b.key || a.rec != b.rec || a.pos != b.pos ||
                    a.fp.near64 != b.fp.near64 || a.fp.nearValid != b.fp.nearValid ||
                    a.fp.farL != b.fp.farL || a.fp.farR != b.fp.farR) ok = false;
            }
            // 检查 drop 与 stride 限流契约
            for (uint32_t k = 0; ok && k < OrgIndex::TABLE_N; ++k) {
                if (idxDrop.rTrueCount[k] > 5 && idxDrop.rCount[k] != 0) ok = false;
                if (idxStride.rTrueCount[k] > 5 && idxStride.rCount[k] != 5) ok = false;
            }
            // 检查 Emp LUT 与暴力逐位求和一致
            OrgCalib cal;
            cal.farMode = FarMode::Emp;
            cal.initEmpLut(idx1.p3);
            std::mt19937_64 r64(42);
            double maxErr = 0.0;
            for (int t = 0; t < 200; ++t) {
                const uint64_t ma = r64(), mb = r64();
                const double fast = cal.farScore(ma, mb);
                double brute = 0.0;
                for (int k = 0; k < 64; ++k) {
                    const uint64_t bit = 1ull << k;
                    if ((ma & mb) & bit) brute += cal.w3[(size_t)k];
                    if (ma & bit) brute -= 0.5 * cal.w3[(size_t)k] * cal.p3[(size_t)k];
                    if (mb & bit) brute -= 0.5 * cal.w3[(size_t)k] * cal.p3[(size_t)k];
                }
                maxErr = std::max(maxErr, std::abs(fast - brute));
            }
            ok &= (maxErr < 1e-4);
            // 检查全 N 输入的零假设标定不崩溃
            std::vector<FastaRec> allNRec = {{"allN", std::string(300, 'N')}};
            auto nRecs = buildOrgRecs(allNRec, false, true);
            Opt dummyOpt;
            int mf = 250;
            OrgCalib calN;
            const bool retN = runOrgCalib(nRecs, nRecs, idx1, dummyOpt, calN, mf);
            ok &= (!retN);
        }
        printf("[selftest:M1-orgindex-emp-calib] seeds=%llu bMax=%u -> %s\n",
               (unsigned long long)idx1.stats.totalSeeds, idx1.stats.bMax, ok ? "PASS" : "FAIL");
        allOk &= ok;
    }

    // M2-1: 双段仿射 GotohWavefront（关闭 Z-drop + 全带宽）与独立 2D 全矩阵暴力 DP 逐分逐路径对拍
    {
        std::mt19937 rng(202602);
        AlignParams ap;
        ap.match = 2; ap.mismatch = 3;
        ap.o1 = 4; ap.e1 = 2; ap.o2 = 24; ap.e2 = 1;
        ap.zdrop = 0; ap.maxBand = 1024;
        GotohWavefront wf;
        int nFail = 0;
        for (int tc = 0; tc < 40; ++tc) {
            const int la = 40 + (int)(rng() % 80);
            std::vector<int8_t> a((size_t)la), b;
            for (int i = 0; i < la; ++i) a[(size_t)i] = (rng() % 25 == 0) ? (int8_t)-1 : (int8_t)(rng() & 3);
            for (int i = 0; i < la; ) {
                const int u = (int)(rng() % 100);
                if (u < 6 && i + 25 < la) {
                    // 注入跨越 k=20 拐点的长缺失
                    const int dlen = 15 + (int)(rng() % 20);
                    i += std::min(dlen, la - i);
                } else if (u < 12) {
                    // 注入长插入
                    const int ilen = 1 + (int)(rng() % 28);
                    for (int k = 0; k < ilen; ++k) b.push_back((int8_t)(rng() & 3));
                    b.push_back(a[(size_t)i++]);
                } else if (u < 28) {
                    // 替换或 N
                    b.push_back((rng() % 10 == 0) ? (int8_t)-1 : (int8_t)((a[(size_t)i] + 1 + (rng() % 3)) & 3));
                    ++i;
                } else {
                    b.push_back(a[(size_t)i++]);
                }
            }
            if (b.empty()) b.push_back(0);
            const int lb = (int)b.size();
            int32_t gBrute = 0, pBrute = 0, biBrute = 0, bjBrute = 0;
            bruteGotoh2Piece(a.data(), la, b.data(), lb, ap, gBrute, pBrute, biBrute, bjBrute);

            wf.init({a.data(), la, +1}, {b.data(), lb, +1}, ap, la, lb);
            wf.advanceTo(la + lb);
            std::vector<CigarOp> gOps, pOps;
            int32_t gm = 0, ga = 0, pm = 0, pa = 0;
            const bool tbG = wf.endReached && wf.traceback(la, lb, gOps, gm, ga);
            const bool tbP = wf.traceback(wf.bestI, wf.bestJ, pOps, pm, pa);
            const auto repG = replayCigar(a.data(), la, 0, b.data(), lb, 0, gOps, ap);
            const auto repP = replayCigar(a.data(), la, 0, b.data(), lb, 0, pOps, ap);
            if (!tbG || !tbP || !repG.ok || !repP.ok ||
                wf.endScore != gBrute || repG.score != gBrute || repG.rSpan != la || repG.qSpan != lb ||
                wf.bestScore != pBrute || repP.score != pBrute ||
                repP.rSpan != wf.bestI || repP.qSpan != wf.bestJ ||
                repG.matches != gm || repP.matches != pm) {
                ++nFail;
            }
        }
        const bool ok = (nFail == 0);
        printf("[selftest:M2-gotoh-bruteforce] cases=40 fail=%d -> %s\n", nFail, ok ? "PASS" : "FAIL");
        allOk &= ok;
    }

    // M2-2: 129 bp 与 200 bp 纯插入 / 纯缺失穿透测试（开启 Z-drop + 自适应带宽）+ 连续 5 态 vs --frozen-core + 假桥接拒判
    {
        std::mt19937 rng(202603);
        const char* B = "ACGT";
        auto randStr = [&](int n) {
            std::string s((size_t)n, 'A');
            for (int i = 0; i < n; ++i) s[(size_t)i] = B[rng() & 3];
            return s;
        };
        bool ok = true;
        AlignParams ap; // 默认 match=2 mismatch=3 o1=4 e1=2 o2=24 e2=1 zdrop=120 maxBand=512
        GotohWavefront wfL, wfR;

        for (int indelLen : {129, 200}) {
            for (int isDel : {0, 1}) {
                // 构造：400 bp 左翼 + indel + 400 bp 右翼（两端各加 80 bp 无关随机尾）
                const std::string leftFlank = randStr(400);
                const std::string rightFlank = randStr(400);
                const std::string insSeq = randStr(indelLen);
                const std::string rStr = randStr(80) + leftFlank + (isDel ? insSeq : "") + rightFlank + randStr(80);
                const std::string qStr = randStr(80) + leftFlank + (isDel ? "" : insSeq) + rightFlank + randStr(80);
                auto rRecs = buildOrgRecs({{"r", rStr}}, false, false);
                auto qRecs = buildOrgRecs({{"q", qStr}}, false, true);
                OrgCand c{0, 200, 0, 200, 500, 0}; // 落在 leftFlank 中部（距 indel 280 bp）
                Opt opt2;
                opt2.zdrop = 270;
                opt2.maxBand = 128; // 刻意用半带 128 测试自适应漂移能否穿透 200 bp 纯 indel！
                AlignParams ap2 = alignParamsFromOpt(opt2);
                ExtendedBlock blk;
                ExtendStats es{};
                const bool got = extendCandidateLinear(c, rRecs[0], qRecs[0], opt2, ap2, wfL, wfR, blk, es);
                const auto rep = replayCigar(rRecs[0].seq.data(), rRecs[0].len(), blk.rStart,
                                             qRecs[0].seq.data(), qRecs[0].len(), blk.qStart, blk.cigar, ap2);
                const int64_t expMinMatches = 780;
                if (!got || !rep.ok || rep.score != blk.score || rep.matches != blk.matches ||
                    blk.matches < expMinMatches) {
                    ok = false;
                }
            }
        }

        // 测试 105 bp 边缘跨 48 bp 处含 5 bp indel 时，连续 5 态与 --frozen-core 均可正确回放且 seed 只出现一次
        {
            const std::string pre = randStr(200);
            const std::string seed = randStr(9);
            const std::string postA = randStr(46);
            const std::string ins5 = randStr(5);
            const std::string postB = randStr(200);
            const std::string rStr = pre + seed + postA + postB;
            const std::string qStr = pre + seed + postA + ins5 + postB;
            auto rRecs = buildOrgRecs({{"r", rStr}}, false, false);
            auto qRecs = buildOrgRecs({{"q", qStr}}, false, true);
            OrgCand c{0, 200, 0, 200, 600, 0};
            for (bool frz : {false, true}) {
                Opt opt2; opt2.frozenCore = frz; opt2.coreMinScore = 60; opt2.coreMinId = 0.70;
                AlignParams ap2 = alignParamsFromOpt(opt2);
                ExtendedBlock blk; ExtendStats es{};
                const bool got = extendCandidateLinear(c, rRecs[0], qRecs[0], opt2, ap2, wfL, wfR, blk, es);
                const auto rep = replayCigar(rRecs[0].seq.data(), rRecs[0].len(), blk.rStart,
                                             qRecs[0].seq.data(), qRecs[0].len(), blk.qStart, blk.cigar, ap2);
                if (!got || !rep.ok || rep.score != blk.score || blk.rEnd - blk.rStart != (int64_t)rStr.size() ||
                    blk.qEnd - blk.qStart != (int64_t)qStr.size()) {
                    ok = false;
                }
            }
        }

        // 测试桥接：纯 150 bp 插入/缺失必须桥接，中间 300 bp 无关随机段必须拒判
        {
            const std::string f1 = randStr(400), f2 = randStr(400), gapIns = randStr(150);
            const std::string rIns = f1 + f2;
            const std::string qIns = f1 + gapIns + f2;
            auto rR = buildOrgRecs({{"r", rIns}}, false, false);
            auto qR = buildOrgRecs({{"q", qIns}}, false, true);
            ExtendedBlock b1, b2;
            b1.rrec = 0; b1.qrec = 0; b1.strand = 0; b1.rStart = 0; b1.rEnd = 400; b1.qStart = 0; b1.qEnd = 400;
            b1.score = 800; b1.matches = 400; b1.alen = 400; pushCigar(b1.cigar, '=', 400);
            b2.rrec = 0; b2.qrec = 0; b2.strand = 0; b2.rStart = 400; b2.rEnd = 800; b2.qStart = 550; b2.qEnd = 950;
            b2.score = 800; b2.matches = 400; b2.alen = 400; pushCigar(b2.cigar, '=', 400);
            Opt optB; optB.maxBridge = 1000;
            ExtendStats esB{};
            auto merged = bridgeCollinearBlocks({b1, b2}, rR, qR, optB, ap, esB);
            if (merged.size() != 1 || esB.bridgedMerges != 1) ok = false;
            else {
                const auto rep = replayCigar(rR[0].seq.data(), rR[0].len(), merged[0].rStart,
                                             qR[0].seq.data(), qR[0].len(), merged[0].qStart, merged[0].cigar, ap);
                if (!rep.ok || rep.score != merged[0].score || rep.rSpan != 800 || rep.qSpan != 950) ok = false;
            }

            // 假桥接反例：中间 300 bp 完全无关随机段
            const std::string rBad = f1 + randStr(300) + f2;
            const std::string qBad = f1 + randStr(300) + f2;
            auto rRB = buildOrgRecs({{"r", rBad}}, false, false);
            auto qRB = buildOrgRecs({{"q", qBad}}, false, true);
            ExtendedBlock x1 = b1, x2 = b2;
            x2.rStart = 700; x2.rEnd = 1100; x2.qStart = 700; x2.qEnd = 1100;
            ExtendStats esBad{};
            auto unmerged = bridgeCollinearBlocks({x1, x2}, rRB, qRB, optB, ap, esBad);
            if (unmerged.size() != 2 || esBad.bridgedMerges != 0 || esBad.bridgeRejected != 1) ok = false;
        }

        printf("[selftest:M2-indel200-core-bridge] -> %s\n", ok ? "PASS" : "FAIL");
        allOk &= ok;
    }

    // M3: 逐记录环状短记录 (L=8,9,48,55,56,104,105)、跨原点 N、整圈联合预算、负链与双轴 3 段切分回放
    {
        std::mt19937 rng(202604);
        const char* B = "ACGT";
        auto randStr = [&](int n) {
            std::string s((size_t)n, 'A');
            for (int i = 0; i < n; ++i) s[(size_t)i] = B[rng() & 3];
            return s;
        };
        auto revCompStr = [](const std::string& s) {
            std::string o(s.size(), 'N');
            for (size_t i = 0; i < s.size(); ++i) {
                char c = s[s.size() - 1 - i];
                o[i] = (c=='A'?'T':c=='T'?'A':c=='C'?'G':c=='G'?'C':'N');
            }
            return o;
        };
        bool ok = true;
        // 1) 短环状记录 L = 8, 9, 48, 55, 56, 104, 105 及 N 跨原点检查（零越界、零碱基自复用、seed 数精确）
        for (int L : {8, 9, 48, 55, 56, 104, 105}) {
            std::string s = randStr(L);
            auto recs = buildOrgRecs({{"c", s}}, /*circular=*/true, true);
            int cnt = 0;
            int cntCount = 0;
            countOrgRecSeeds(recs[0], 0, 0, recs[0].validSeedCount(), 1, [&](int64_t) { ++cntCount; });
            scanOrgRecSeeds(recs[0], 0, 0, recs[0].validSeedCount(), 1, [&](uint32_t, uint32_t, const Fp& fp) {
                ++cnt;
                const int expMaxFlank = std::min(PAD, (L - ORG_SEED_K) / 2);
                const int expNearPerSide = std::min(NEAR_LEN, expMaxFlank);
                const int validBits = __builtin_popcountll(fp.nearValid);
                if (validBits != 2 * expNearPerSide) ok = false;
                if (expMaxFlank < NEAR_LEN + K3 && (fp.farL != 0 || fp.farR != 0)) ok = false;
            });
            const int expSeeds = (L < ORG_SEED_K) ? 0 : L;
            if (cnt != expSeeds || cntCount != expSeeds) ok = false;
        }
        // N 跨原点：最后 1 位为 N 时应恰好屏蔽跨原点的 9 个 9-mer
        {
            std::string s = randStr(120);
            s[119] = 'N';
            auto recs = buildOrgRecs({{"cn", s}}, true, true);
            int cnt = 0;
            scanOrgRecSeeds(recs[0], 0, 0, recs[0].validSeedCount(), 1, [&](uint32_t, uint32_t, const Fp&) { ++cnt; });
            if (cnt != 120 - 9) ok = false;
        }

        // 2) 环状整圈联合预算 + 起点平移 + 负链 + 双轴并集 3 段切分回放校验
        {
            const int L = 2000;
            const std::string refS = randStr(L);
            // Query 相对 Ref 平移 700 bp（正链），并在 ref 内部起点/终点不同位置跨双轴原点
            const std::string qryShift = refS.substr(700) + refS.substr(0, 700);
            auto rR = buildOrgRecs({{"r", refS}}, true, false);
            auto qR = buildOrgRecs({{"q", qryShift}}, true, true);
            Opt opt3;
            AlignParams ap3 = alignParamsFromOpt(opt3);
            GotohWavefront wfL, wfR;
            ExtendStats es3{};
            // seed 在 ref 位置 900 -> qryShift 位置 200（两轴完全匹配整圈 2000 bp）
            OrgCand c{0, 200, 0, 900, 600, 0};
            ExtendedBlock blk;
            if (!extendCandidateLinear(c, rR[0], qR[0], opt3, ap3, wfL, wfR, blk, es3)) ok = false;
            else {
                // 联合预算保证整圈消耗 == L 且 <= L
                if (blk.rEnd - blk.rStart != L || blk.qEnd - blk.qStart != L || blk.matches != L) ok = false;
                // 双轴切分：设人为跨双轴原点的块 r=[800, 1600+800=2400) -> 切 3 段
                ExtendedBlock threeBlk = blk;
                threeBlk.rStart = 800; threeBlk.rEnd = 2400; // 跨 Lr=2000（于列 1200）
                threeBlk.qStart = 100; threeBlk.qEnd = 1700; // 实际 qryShift[100..1700) == ref[800..2400)（跨 Lr 不跨 Lq -> 2 段）
                threeBlk.cigar.clear(); pushCigar(threeBlk.cigar, '=', 1600);
                // 再构造真正同时跨双轴不同原点的 3 段用例：rStart=1500, rEnd=3100(跨2000于列500), qStart=800, qEnd=2400(跨2000于列1200)
                threeBlk.rStart = 1500; threeBlk.rEnd = 3100;
                threeBlk.qStart = 800;  threeBlk.qEnd = 2400;
                auto frags3 = splitCircularBlocks({threeBlk}, rR, qR, ap3);
                if (frags3.size() != 3) ok = false;
                int64_t sumR = 0, sumQ = 0;
                std::vector<CigarOp> recon;
                for (const auto& f : frags3) {
                    if (f.rStart < 0 || f.rEnd > L || f.qStart < 0 || f.qEnd > L || f.blockGroup <= 0) ok = false;
                    const auto rep = replayCigar(rR[0].seq.data(), L, f.rStart, qR[0].seq.data(), L, f.qStart, f.cigar, ap3);
                    if (!rep.ok || rep.score != f.score || rep.matches != f.matches) ok = false;
                    sumR += f.rEnd - f.rStart;
                    sumQ += f.qEnd - f.qStart;
                    appendCigar(recon, f.cigar);
                }
                if (sumR != 1600 || sumQ != 1600 || recon.size() != 1 || recon[0].op != '=' || recon[0].len != 1600) ok = false;

                // 负链环状测试：qryRc = revcomp(qryShift)
                auto qRc = buildOrgRecs({{"qrc", revCompStr(qryShift)}}, true, true);
                OrgCand cRev{0, 200, 0, 900, 600, 1};
                ExtendedBlock blkRev;
                if (!extendCandidateLinear(cRev, rR[0], qRc[0], opt3, ap3, wfL, wfR, blkRev, es3)) ok = false;
                else {
                    auto fRev = splitCircularBlocks({blkRev}, rR, qRc, ap3);
                    int64_t sR = 0, sQ = 0;
                    for (const auto& f : fRev) {
                        const auto rep = replayCigar(rR[0].seq.data(), L, f.rStart, qRc[0].rev.data(), L, f.qStart, f.cigar, ap3);
                        if (!rep.ok || rep.score != f.score || f.rEnd > L || f.qEnd > L) ok = false;
                        sR += f.rEnd - f.rStart;
                        sQ += f.qEnd - f.qStart;
                    }
                    if (sR != L || sQ != L) ok = false;
                }

                // 混合拓扑测试：环状 Ref (--circular-ref) vs 跨越 Ref 原点的线性草图 Contig
                const std::string draftContig = refS.substr(1700) + refS.substr(0, 300); // 600 bp 跨原点 contig
                auto qLin = buildOrgRecs({{"draft", draftContig}}, /*circular=*/false, true);
                OrgCand cMix{0, 300, 0, 0, 600, 0}; // ref=0 对应 draft=300
                ExtendedBlock blkMix;
                if (!extendCandidateLinear(cMix, rR[0], qLin[0], opt3, ap3, wfL, wfR, blkMix, es3)) ok = false;
                else {
                    auto fMix = splitCircularBlocks({blkMix}, rR, qLin, ap3);
                    if (fMix.size() != 2) ok = false;
                    int64_t sR = 0, sQ = 0;
                    for (const auto& f : fMix) {
                        const auto rep = replayCigar(rR[0].seq.data(), L, f.rStart, qLin[0].seq.data(), qLin[0].len(), f.qStart, f.cigar, ap3);
                        if (!rep.ok || rep.score != f.score || f.rEnd > L || f.qEnd > qLin[0].len()) ok = false;
                        sR += f.rEnd - f.rStart;
                        sQ += f.qEnd - f.qStart;
                    }
                    if (sR != 600 || sQ != 600) ok = false;
                }
            }
        }

        printf("[selftest:M3-circular-budget-split3] -> %s\n", ok ? "PASS" : "FAIL");
        allOk &= ok;
    }

    // M4: 中部重叠一分为二、对称孤立 IR 歧义标记 (am:i:1, MAPQ=0)、侧翼共线支持消歧及 MAF 负链往返校验
    {
        std::mt19937 rng(202605);
        const char* B = "ACGT";
        auto randStr = [&](int n) {
            std::string s((size_t)n, 'A');
            for (int i = 0; i < n; ++i) s[(size_t)i] = B[rng() & 3];
            return s;
        };
        auto revCompStr = [](const std::string& s) {
            std::string o(s.size(), 'N');
            for (size_t i = 0; i < s.size(); ++i) {
                char c = s[s.size() - 1 - i];
                o[i] = (c=='A'?'T':c=='T'?'A':c=='C'?'G':c=='G'?'C':'N');
            }
            return o;
        };
        bool ok = true;
        Opt opt4;
        opt4.minBlockLen = 60;
        opt4.emitSecondary = true;
        AlignParams ap4 = alignParamsFromOpt(opt4);

        // 1) 中部重叠测试：长主块覆盖 [300, 600)，候选块覆盖 [0, 900) -> 必须切成 [0, 300) 与 [600, 900) 两段独立重算
        {
            const std::string rS = randStr(900);
            const std::string qS = rS;
            auto rR = buildOrgRecs({{"r", rS}}, false, false);
            auto qR = buildOrgRecs({{"q", qS}}, false, true);
            std::vector<std::vector<uint8_t>> covR(1, std::vector<uint8_t>(900, 0));
            std::vector<std::vector<uint8_t>> covQ(1, std::vector<uint8_t>(900, 0));
            for (int i = 300; i < 600; ++i) covR[0][(size_t)i] = 1;
            ExtendedBlock big;
            big.rrec = 0; big.qrec = 0; big.strand = 0;
            big.rStart = 0; big.rEnd = 900; big.qStart = 0; big.qEnd = 900;
            big.score = 900 * ap4.match; big.matches = 900; big.alen = 900;
            pushCigar(big.cigar, '=', 900);
            bool hadOv = false;
            auto pcs = carveAgainstCoverage(big, covR, covQ, rR, qR, ap4, hadOv);
            if (!hadOv || pcs.size() != 2 ||
                pcs[0].rStart != 0 || pcs[0].rEnd != 300 || pcs[0].score != 300 * ap4.match ||
                pcs[1].rStart != 600 || pcs[1].rEnd != 900 || pcs[1].score != 300 * ap4.match) ok = false;
        }

        // 2) 完全等价孤立 IR 歧义测试：Ref 含 IRb + SSC + IRa，Query 为孤立单段 IR（无侧翼）-> 必须标 ambiguous=true
        {
            const std::string ir = randStr(1000);
            const std::string ssc = randStr(800);
            const std::string refS = ir + ssc + revCompStr(ir);
            auto rR = buildOrgRecs({{"r", refS}}, false, false);
            auto qR = buildOrgRecs({{"q_ir", ir}}, false, true);
            ExtendedBlock bFwd, bRev;
            bFwd.rrec = 0; bFwd.qrec = 0; bFwd.strand = 0;
            bFwd.rStart = 0; bFwd.rEnd = 1000; bFwd.qStart = 0; bFwd.qEnd = 1000;
            bFwd.score = 2000; bFwd.matches = 1000; bFwd.alen = 1000; pushCigar(bFwd.cigar, '=', 1000);
            bRev.rrec = 0; bRev.qrec = 0; bRev.strand = 1;
            bRev.rStart = 1800; bRev.rEnd = 2800; bRev.qStart = 0; bRev.qEnd = 1000;
            bRev.score = 2000; bRev.matches = 1000; bRev.alen = 1000; pushCigar(bRev.cigar, '=', 1000);
            size_t np = 0, ns = 0, na = 0;
            auto res = resolveCompetition({bFwd, bRev}, rR, qR, opt4, ap4, np, ns, na);
            if (np != 1 || ns != 1 || na != 1) ok = false;
            bool sawPrimAmb = false, sawSecAmb = false;
            for (const auto& b : res) {
                if (b.primary && b.ambiguous) sawPrimAmb = true;
                if (!b.primary && b.ambiguous) sawSecAmb = true;
            }
            if (!sawPrimAmb || !sawSecAmb) ok = false;
        }

        // 3) 负链 MAF 坐标与序列回取验证
        {
            const std::string seg = randStr(300);
            const std::string refS = randStr(100) + seg + randStr(100);
            const std::string qryS = randStr(200) + revCompStr(seg) + randStr(50);
            auto rR = buildOrgRecs({{"ref1", refS}}, false, false);
            auto qR = buildOrgRecs({{"qry1", qryS}}, false, true);
            // 正链覆盖 qryS[200, 500) (L=550) -> 负链 rev 坐标为 [550-500, 550-200) = [50, 350)
            ExtendedBlock bn;
            bn.rrec = 0; bn.qrec = 0; bn.strand = 1;
            bn.rStart = 100; bn.rEnd = 400; bn.qStart = 50; bn.qEnd = 350;
            bn.score = 600; bn.matches = 300; bn.alen = 300; pushCigar(bn.cigar, '=', 300);
            const char* tmpMaf = "/tmp/wga3_selftest_m4.maf";
            if (!writeMaf(tmpMaf, {bn}, rR, qR)) ok = false;
            else {
                FILE* mf = fopen(tmpMaf, "r");
                char buf[2048];
                std::string rLine, qLine;
                while (mf && fgets(buf, sizeof buf, mf)) {
                    if (strncmp(buf, "s ref1 ", 7) == 0) rLine = buf;
                    if (strncmp(buf, "s qry1 ", 7) == 0) qLine = buf;
                }
                if (mf) fclose(mf);
                remove(tmpMaf);
                char name[64], st[4], seqA[1024];
                long long s0 = -1, sz = -1, sl = -1;
                if (sscanf(qLine.c_str(), "s %63s %lld %lld %3s %lld %1023s", name, &s0, &sz, st, &sl, seqA) != 6 ||
                    s0 != 50 || sz != 300 || st[0] != '-' || sl != 550 || std::string(seqA) != seg) {
                    ok = false;
                }
            }
        }

        printf("[selftest:M4-midcut-irambig-maf] -> %s\n", ok ? "PASS" : "FAIL");
        allOk &= ok;
    }

    // M5: 负分错配口袋微倒位局部替换 + 无歧义侧翼锚定块优先于对称孤立 IR 竞争
    {
        std::mt19937 rng(202606);
        const char* B = "ACGT";
        auto randStr = [&](int n) {
            std::string s((size_t)n, 'A');
            for (int i = 0; i < n; ++i) s[(size_t)i] = B[rng() & 3];
            return s;
        };
        auto revCompStr = [](const std::string& s) {
            std::string o(s.size(), 'N');
            for (size_t i = 0; i < s.size(); ++i) {
                char c = s[s.size() - 1 - i];
                o[i] = (c=='A'?'T':c=='T'?'A':c=='C'?'G':c=='G'?'C':'N');
            }
            return o;
        };
        bool ok = true;
        Opt opt5;
        AlignParams ap5 = alignParamsFromOpt(opt5);

        // 1) 120 bp 微倒位嵌入 2000 bp 正链块中：长块跨过微倒位产生负分口袋，竞争阶段应挖除口袋并接纳微倒位为主块
        {
            const std::string leftF = randStr(900);
            const std::string invSeg = randStr(120);
            const std::string rightF = randStr(980);
            const std::string refS = leftF + invSeg + rightF;
            const std::string qryS = leftF + revCompStr(invSeg) + rightF;
            auto rR = buildOrgRecs({{"r", refS}}, false, false);
            auto qR = buildOrgRecs({{"q", qryS}}, false, true);
            GotohWavefront wfL, wfR;
            ExtendStats es5{};
            ExtendedBlock bHost, bInv;
            OrgCand cHost{0, 200, 0, 200, 600, 0};
            // invSeg 在 ref=[900, 1020)，在 qry 正链=[900, 1020) (L=2000) -> 负链 rev 坐标=[980, 1100)
            OrgCand cInv{0, 1030, 0, 950, 600, 1};
            if (!extendCandidateLinear(cHost, rR[0], qR[0], opt5, ap5, wfL, wfR, bHost, es5) ||
                !extendCandidateLinear(cInv, rR[0], qR[0], opt5, ap5, wfL, wfR, bInv, es5)) {
                ok = false;
            } else {
                size_t np = 0, ns = 0, na = 0;
                auto res = resolveCompetition({bHost, bInv}, rR, qR, opt5, ap5, np, ns, na);
                bool sawInv = false;
                int nPlus = 0;
                std::vector<uint8_t> rUsed(refS.size(), 0), qUsed(qryS.size(), 0);
                for (const auto& b : res) {
                    if (!b.primary) continue;
                    const int8_t* qSeq = b.strand ? qR[0].rev.data() : qR[0].seq.data();
                    const auto rep = replayCigar(rR[0].seq.data(), rR[0].len(), b.rStart, qSeq, qR[0].len(), b.qStart, b.cigar, ap5);
                    if (!rep.ok || rep.score != b.score) ok = false;
                    if (b.strand == 1 && b.rStart <= 905 && b.rEnd >= 1015) sawInv = true;
                    if (b.strand == 0) ++nPlus;
                    for (int64_t p = b.rStart; p < b.rEnd; ++p) {
                        if (rUsed[(size_t)p]) ok = false;
                        rUsed[(size_t)p] = 1;
                    }
                    const int64_t qsF = b.strand ? (qR[0].len() - b.qEnd) : b.qStart;
                    const int64_t qeF = b.strand ? (qR[0].len() - b.qStart) : b.qEnd;
                    for (int64_t p = qsF; p < qeF; ++p) {
                        if (qUsed[(size_t)p]) ok = false;
                        qUsed[(size_t)p] = 1;
                    }
                }
                if (!sawInv || nPlus != 2 || np != 3) ok = false;
            }
        }

        // 2) 无歧义侧翼块 ctg_origin (IRa 400 + LSC 400, score=1600) vs 更高分孤立对称 IR (1000, score=2000)
        //    Pass 1 必须先给 ctg_origin 分配 IRa+LSC（无歧义），Pass 2 将孤立 IR 分配到 IRb 并标 ambiguous=true
        {
            const std::string lsc = randStr(400);
            const std::string ir  = randStr(1000);
            const std::string ssc = randStr(400);
            const std::string irA = revCompStr(ir);
            const std::string refS = ir + ssc + irA + lsc; // IRb[0..1000) SSC[1000..1400) IRa[1400..2400) LSC[2400..2800)
            const std::string ctgOrigin = irA.substr(600, 400) + lsc; // 800 bp: Ref[2000..2800)
            auto rR = buildOrgRecs({{"r", refS}}, false, false);
            auto qR = buildOrgRecs({{"ctg_origin", ctgOrigin}, {"ctg_iso_ir", ir}}, false, true);

            ExtendedBlock bOrig, bIsoB, bIsoA;
            bOrig.rrec = 0; bOrig.qrec = 0; bOrig.strand = 0;
            bOrig.rStart = 2000; bOrig.rEnd = 2800; bOrig.qStart = 0; bOrig.qEnd = 800;
            bOrig.score = 1600; bOrig.matches = 800; bOrig.alen = 800; pushCigar(bOrig.cigar, '=', 800);

            bIsoB.rrec = 0; bIsoB.qrec = 1; bIsoB.strand = 0;
            bIsoB.rStart = 0; bIsoB.rEnd = 1000; bIsoB.qStart = 0; bIsoB.qEnd = 1000;
            bIsoB.score = 2000; bIsoB.matches = 1000; bIsoB.alen = 1000; pushCigar(bIsoB.cigar, '=', 1000);

            bIsoA.rrec = 0; bIsoA.qrec = 1; bIsoA.strand = 1;
            bIsoA.rStart = 1400; bIsoA.rEnd = 2400; bIsoA.qStart = 0; bIsoA.qEnd = 1000;
            bIsoA.score = 2000; bIsoA.matches = 1000; bIsoA.alen = 1000; pushCigar(bIsoA.cigar, '=', 1000);

            size_t np = 0, ns = 0, na = 0;
            auto res = resolveCompetition({bOrig, bIsoB, bIsoA}, rR, qR, opt5, ap5, np, ns, na);
            bool origOk = false, isoOk = false;
            for (const auto& b : res) {
                if (!b.primary) continue;
                if (b.qrec == 0 && b.rStart == 2000 && b.rEnd == 2800 && !b.ambiguous) origOk = true;
                if (b.qrec == 1 && b.rStart == 0 && b.rEnd == 1000 && b.ambiguous) isoOk = true;
            }
            if (!origOk || !isoOk || np != 2 || na != 1) ok = false;
        }

        printf("[selftest:M5-microinv-unambig-first] -> %s\n", ok ? "PASS" : "FAIL");
        allOk &= ok;
    }

    // R2: 短高 AT 基因组（16 kb, 82% AT）条件零假设校准不应被合成补样拉偏（实测 fullRevFPR 贴合目标 5e-3）
    {
        std::mt19937 rng(202607);
        auto randAt = [&](int n, double at) {
            std::string s((size_t)n, 'A');
            std::uniform_real_distribution<double> u(0.0, 1.0);
            const double pA = at * 0.5, pC = (1.0 - at) * 0.5;
            for (int i = 0; i < n; ++i) {
                const double x = u(rng);
                s[(size_t)i] = (x < pA) ? 'A' : (x < 2 * pA) ? 'T' : (x < 2 * pA + pC) ? 'C' : 'G';
            }
            return s;
        };
        const std::string rS = randAt(16000, 0.82);
        std::string qS = rS;
        std::uniform_real_distribution<double> u(0.0, 1.0);
        const char* B = "ACGT";
        for (char& c : qS) {
            if (u(rng) < 0.22) {
                char c2 = B[rng() & 3];
                while (c2 == c) c2 = B[rng() & 3];
                c = c2;
            }
        }
        auto rR = buildOrgRecs({{"mt_r", rS}}, true, false);
        auto qR = buildOrgRecs({{"mt_q", qS}}, true, true);
        Opt optR2;
        optR2.threads = 2;
        optR2.fpr = 5e-3;
        optR2.fprSet = true;
        optR2.farMode = "emp";
        OrgIndex idxR2;
        bool ok = idxR2.build(rR, 2, 1, 0, "stride");
        OrgCalib calR2;
        int mfR2 = 250;
        if (ok) ok = runOrgCalib(rR, qR, idxR2, optR2, calR2, mfR2);
        // 独立重算完整 rev(Ref) 共享对上的实测 FPR，要求在目标 5e-3 的 [0.6x, 1.6x] 内
        if (ok) {
            auto revR = makeReversedNonCompRecs(rR);
            OrgIndex revIdx;
            revIdx.build(revR, 2, 1, 0, "stride");
            uint64_t tot = 0, fp = 0;
            for (uint8_t st = 0; st < 2; ++st) {
                scanOrgRecSeeds(qR[0], st, 0, qR[0].validSeedCount(), 1, [&](uint32_t, uint32_t mer, const Fp& f) {
                    const uint32_t s0 = revIdx.rStart[mer], cnt = revIdx.rCount[mer];
                    for (uint32_t t = 0; t < cnt; ++t) {
                        ++tot;
                        if (calR2.fit(f, revIdx.idx[s0 + t].fp) >= mfR2) ++fp;
                    }
                });
            }
            const double empFpr = tot ? (double)fp / (double)tot : 0.0;
            if (tot < 10000 || empFpr < 0.003 || empFpr > 0.008) ok = false;
            printf("[selftest:R2-short-calib] shared=%llu fp=%llu empFPR=%.5f target=0.00500 -> %s\n",
                   (unsigned long long)tot, (unsigned long long)fp, empFpr, ok ? "PASS" : "FAIL");
        } else {
            printf("[selftest:R2-short-calib] -> FAIL\n");
        }
        allOk &= ok;
    }

    printf("[selftest] overall -> %s\n", allOk ? "PASS" : "FAIL");
    return allOk ? 0 : 1;
}

// ---------------------------------------------------------------- --reads pipeline (K=14, mod=7 模板隔离)

static int runReadsPipeline(Opt& opt) {
    auto T0 = std::chrono::steady_clock::now();
    auto ms = [&]() {
        return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - T0).count();
    };

    const std::string padL = makePad(opt.padSeed, PAD);
    const std::string padR = makePad(opt.padSeed + 1, PAD);
    Genome R;
    {
        auto refRecs = readFasta(opt.refPath);
        if (refRecs.empty()) { fprintf(stderr, "ERROR: empty ref FASTA\n"); return 1; }
        buildGenome(refRecs, padL, padR, 1000, /*useInvalidOuterPad=*/false, R);
        std::vector<FastaRec>().swap(refRecs);
    }
    fprintf(stderr, "[load] ref %zu 记录/%lld bp | %.0f ms\n", R.recs.size(), (long long)R.realLen, ms());

    SeedIndex<READ_SEED_K, true> SIdx;
    double cMs = 0, fMs = 0, sMs = 0;
    if (!SIdx.build(R, opt.threads, READ_SEED_MOD, opt.occCap, cMs, fMs, sMs, T0)) {
        fprintf(stderr, "ERROR: ref 无有效 seed\n");
        return 1;
    }
    fprintf(stderr, "[index] K=14(mod=7) seeds=%llu idx=%.1f MB table=%.1f MB | %.0f ms\n",
            (unsigned long long)SIdx.refSeeds, SIdx.idx.size() * sizeof(Entry) / 1048576.0,
            (SIdx.rStart.size() + SIdx.rCount.size() + SIdx.rTrueCount.size()) * 4.0 / 1048576.0, ms());

    {
        const size_t before = R.enc.size() / 1048576;
        packRef(R);
        fprintf(stderr, "[rev] ref 打包 4 bit/碱基: %zu MB -> %zu MB | %.0f ms\n",
                before, R.pk.size() / 1048576, ms());
    }

    std::vector<std::vector<uint8_t>> canvas;
    std::unique_ptr<std::mutex[]> paintMu;
    int64_t paintShard = 512;
    if (opt.msaOut) {
        canvas.resize(R.recs.size());
        for (size_t i = 0; i < R.recs.size(); ++i) {
            const size_t bytes = (size_t)R.recs[i].len;
            canvas[i].reserve(bytes);
            useHugePages(canvas[i].data(), canvas[i].capacity());
            canvas[i].resize(bytes, 0);
        }
        paintShard = std::max<int64_t>(1, R.realLen / 1024);
        paintMu.reset(new std::mutex[1024]);
    }

    struct Anchor { uint64_t qpos; uint32_t rpos; uint16_t fit; uint8_t strand; };
    std::atomic<int64_t> paintedBases{0};

    ReadStream rs;
    if (!rs.open(opt.qryPath, padL, padR, opt.readLenOpt)) {
        fprintf(stderr, "ERROR: cannot open %s\n", opt.qryPath);
        return 1;
    }
    fprintf(stderr, "[mode] read-mode (K=14, mod=7) len=%d chunk=%lld\n",
            opt.readLenOpt, (long long)opt.chunkReads);

    CalibParams cp;
    cp.wN = opt.wN; cp.wF = opt.wF;
    int minFit = opt.minFit;

    Genome QC;
    int64_t readOff = 0, emittedAll = 0, skippedAll = 0;
    bool firstChunk = true;
    while (true) {
        const int64_t nReads = rs.nextChunk(QC, (size_t)opt.chunkReads);
        if (nReads <= 0) break;
        const int64_t stride = QC.stride;
        const int64_t L = QC.readLen;
        const int64_t total = (int64_t)QC.enc.size();

        std::vector<int8_t> qRev;
        {
            const size_t n = QC.enc.size();
            qRev.reserve(n);
            useHugePages(qRev.data(), qRev.capacity() * sizeof(int8_t));
            qRev.resize(n);
            const int nt = std::max(1, opt.threads);
            std::vector<std::thread> th;
            for (int t = 0; t < nt; ++t) {
                th.emplace_back([&, t] {
                    const size_t lo = n * (size_t)t / (size_t)nt;
                    const size_t hi = n * (size_t)(t + 1) / (size_t)nt;
                    for (size_t i = lo; i < hi; ++i) {
                        const int8_t b = QC.enc[n - 1 - i];
                        qRev[i] = (b < 0) ? (int8_t)-1 : (int8_t)(3 - b);
                    }
                });
            }
            for (auto& x : th) x.join();
        }
        if (firstChunk) {
            runBasicCalib<READ_SEED_K, true>(QC, SIdx, READ_SEED_MOD, opt, cp, minFit);
            firstChunk = false;
        }

        std::vector<Anchor> an;
        {
            const ReadLayout rl{true, QC.stride, QC.readLen};
            const int perStrandChunks = std::max(1, (opt.threads + 1) / 2);
            const int nWorkers = 2 * perStrandChunks;
            std::vector<std::vector<Anchor>> perChunk((size_t)nWorkers);
            auto worker = [&](int ti) {
                const int8_t strand = (int8_t)(ti & 1);
                const int ci = ti >> 1;
                const int64_t qspan = (int64_t)QC.recs.size();
                const int64_t per = (qspan + perStrandChunks - 1) / perStrandChunks;
                const int64_t lo = (int64_t)ci * per;
                const int64_t hi = std::min(qspan, lo + per);
                if (lo >= hi) return;
                const std::vector<int8_t>& enc = strand ? qRev : QC.enc;
                auto& out = perChunk[(size_t)ti];
                out.reserve(1 << 16);
                const int64_t n = (int64_t)QC.recs.size();
                const int64_t pa = strand ? (PAD + (n - hi) * QC.stride) : (PAD + lo * QC.stride);
                const int64_t pb = strand ? (PAD + (n - lo) * QC.stride) : (PAD + hi * QC.stride);
                scanSeeds<READ_SEED_K, true>(enc, pa, pb, rl, READ_SEED_MOD, [&](uint64_t s, uint32_t mer, const Fp& fp) {
                    const uint32_t slot = tableSlot<true>(mer);
                    if (slot >= SIdx.TABLE_N) return;
                    const uint32_t st = SIdx.rStart[slot], cnt = SIdx.rCount[slot];
                    if (!cnt) return;
                    for (uint32_t t = 0; t < cnt; ++t) {
                        const Entry& e = SIdx.idx[st + t];
                        const int fit = fpFit(fp, e.fp, cp);
                        if (fit < minFit) continue;
                        out.push_back({s - (uint64_t)PAD, e.pos, (uint16_t)std::clamp(fit, 0, 65535), (uint8_t)strand});
                    }
                });
            };
            std::vector<std::thread> pool;
            std::atomic<int> next{0};
            auto runner = [&] { for (int ti; (ti = next.fetch_add(1)) < nWorkers;) worker(ti); };
            const int nthreads = std::max(1, std::min(opt.threads, nWorkers));
            for (int t = 1; t < nthreads; ++t) pool.emplace_back(runner);
            runner();
            for (auto& t : pool) t.join();

            size_t nAnchor = 0;
            for (auto& v : perChunk) nAnchor += v.size();
            fprintf(stderr, "[pass2] 锚点=%zu | %.0f ms\n", nAnchor, ms());
            an.reserve(nAnchor);
            for (auto& v : perChunk) { an.insert(an.end(), v.begin(), v.end()); std::vector<Anchor>().swap(v); }
        }
        if (an.empty()) {
            readOff += nReads;
            continue;
        }

        struct KE { uint32_t ari; uint32_t idx; };
        std::vector<KE> ke(an.size());
        {
            const int nt = std::max(1, opt.threads);
            std::vector<std::thread> th;
            const size_t per = (an.size() + (size_t)nt - 1) / (size_t)nt;
            for (int t = 0; t < nt; ++t) {
                const size_t lo = per * (size_t)t, hi = std::min(an.size(), lo + per);
                if (lo >= hi) break;
                th.emplace_back([&, lo, hi] {
                    for (size_t i = lo; i < hi; ++i) {
                        const int64_t qp = (int64_t)an[i].qpos;
                        const int64_t d = an[i].strand ? (total - L - 2 * PAD - qp) : qp;
                        int64_t r = (d >= 0) ? (an[i].strand ? ((d + stride - 1) / stride) : (d / stride)) : -1;
                        if (r < 0) r = 0;
                        if (r >= nReads) r = nReads - 1;
                        ke[i] = {(uint32_t)r, (uint32_t)i};
                    }
                });
            }
            for (auto& x : th) x.join();
        }
        std::sort(ke.begin(), ke.end(), [](const KE& a, const KE& b) { return a.ari < b.ari; });

        const int nt = std::max(1, opt.threads);
        std::vector<std::string> bufs((size_t)nt);
        std::vector<int> emittedPer((size_t)nt, 0), skippedPer((size_t)nt, 0);
        std::vector<size_t> segStart((size_t)nt + 1, 0);
        {
            const size_t n = ke.size();
            for (int t = 1; t < nt; ++t) {
                size_t p = n * (size_t)t / (size_t)nt;
                while (p < n && p > 0 && ke[p].ari == ke[p - 1].ari) ++p;
                segStart[(size_t)t] = p;
            }
            segStart[(size_t)nt] = n;
        }
        std::vector<std::thread> th;
        for (int t = 0; t < nt; ++t) {
            const size_t lo = segStart[(size_t)t], hi = segStart[(size_t)t + 1];
            if (lo >= hi) continue;
            th.emplace_back([&, t, lo, hi] {
                std::string& out = bufs[(size_t)t];
                out.reserve((hi - lo) * 96 + 256);
                char line[320];
                for (size_t p = lo; p < hi;) {
                    const uint32_t rid = ke[p].ari;
                    size_t q = p + 1;
                    while (q < hi && ke[q].ari == rid) ++q;
                    const int64_t readFwd = (int64_t)rid * stride + PAD;
                    const int64_t revBase = total - readFwd - L;
                    double bestId = -1.0;
                    int64_t bestWinLo = 0;
                    std::vector<uint8_t> bestOps, candOps;
                    const Anchor* bestA = nullptr;
                    int64_t bestStart = 0;
                    int riA = -1;

                    static thread_local std::vector<uint32_t> sel;
                    sel.clear();
                    for (size_t k = p; k < q; ++k) {
                        const uint16_t f = an[ke[k].idx].fit;
                        if (sel.size() < (size_t)opt.topK) {
                            sel.push_back(ke[k].idx);
                            size_t j = sel.size() - 1;
                            while (j > 0 && an[sel[j - 1]].fit < f) { sel[j] = sel[j - 1]; --j; }
                            sel[j] = ke[k].idx;
                        } else if (!sel.empty() && f > an[sel.back()].fit) {
                            size_t j = sel.size() - 1;
                            while (j > 0 && an[sel[j - 1]].fit < f) { sel[j] = sel[j - 1]; --j; }
                            sel[j] = ke[k].idx;
                        }
                    }
                    for (uint32_t ai : sel) {
                        const Anchor& a = an[ai];
                        const int64_t tbase = a.strand ? (revBase - PAD) : (readFwd - PAD);
                        const int64_t off = (int64_t)a.qpos - tbase;
                        const int64_t refStart = (int64_t)a.rpos - off;
                        const int64_t rEnd = refStart + L;
                        if (off < 0 || off + READ_SEED_K > L || refStart < 0 || rEnd > R.realLen
                            || readFwd + L > total) continue;
                        const int rA = locateIdx(R, refStart);
                        if (rA < 0 || rA != locateIdx(R, rEnd - 1)) continue;
                        const std::vector<int8_t>& qe = a.strand ? qRev : QC.enc;
                        const int64_t qbase = a.strand ? revBase : readFwd;
                        if (qbase < 0 || qbase + L > total) continue;
                        static thread_local std::vector<int8_t> refWin;
                        if ((int64_t)refWin.size() < L) refWin.resize((size_t)L);
                        decodeRef(R, refStart + PAD, (int)L, refWin.data());
                        NwOut o = nwBandGlobal(refWin.data(), (int)L,
                                               qe.data() + qbase, (int)L, 12,
                                               opt.msaOut ? &candOps : nullptr);
                        if (o.alen <= 30) continue;
                        const double id = (double)o.matches / (double)L;
                        if (id > bestId) {
                            bestId = id; bestA = &a; bestStart = refStart; bestWinLo = refStart; riA = rA;
                            if (opt.msaOut) bestOps.swap(candOps);
                        }
                    }
                    if (!bestA || bestId < opt.minReadId) { ++skippedPer[(size_t)t]; p = q; continue; }
                    const RecInfo& rr = R.recs[(size_t)riA];
                    const int n = snprintf(line, sizeof(line),
                        "r%lld\t%lld\t0\t%lld\t%c\t%s\t%lld\t%lld\t%lld\t%lld\t%lld\t60\tcm:i=%zu\tid:f=%.4f\ts1:i=%d\n",
                        (long long)(readOff + (int64_t)rid), (long long)L, (long long)L, bestA->strand ? '-' : '+', rr.name.c_str(),
                        (long long)rr.len, (long long)(bestStart - rr.off),
                        (long long)(bestStart - rr.off + L),
                        (long long)std::llround(bestId * (double)L), (long long)L,
                        q - p, bestId, (int)bestA->fit);
                    out.append(line, (size_t)n);
                    if (opt.msaOut && !bestOps.empty()) {
                        const int64_t base = bestWinLo - rr.off;
                        const int64_t nCol = rr.len;
                        std::vector<uint8_t>& cv = canvas[(size_t)riA];
                        const std::vector<int8_t>& qe2 = bestA->strand ? qRev : QC.enc;
                        const int64_t qb = bestA->strand ? revBase : readFwd;
                        const int64_t s0 = std::max<int64_t>(0, base / paintShard);
                        const int64_t s1 = std::min<int64_t>(1023, (base + (int64_t)bestOps.size()) / paintShard);
                        static thread_local std::vector<char> skipGap;
                        skipGap.assign(bestOps.size() + 4, 0);
                        {
                            int64_t ii = 0;
                            for (uint8_t d : bestOps) {
                                if (d == 1) { ++ii; continue; }
                                for (int64_t k = std::max<int64_t>(0, ii - opt.gapMask);
                                     k <= ii + opt.gapMask && k < (int64_t)skipGap.size(); ++k) skipGap[(size_t)k] = 1;
                                if (d == 2) ++ii;
                            }
                        }
                        int64_t newly = 0;
                        for (int64_t sh = s0; sh <= s1; ++sh) {
                            std::lock_guard<std::mutex> lk(paintMu[(size_t)sh]);
                            const int64_t cLo = sh * paintShard, cHi = cLo + paintShard;
                            int64_t i = 0, j = 0;
                            for (uint8_t d : bestOps) {
                                if (d == 1) {
                                    const int64_t pos = base + i;
                                    const int8_t bc = qe2[(size_t)(qb + j)];
                                    if (!skipGap[(size_t)i] && pos >= cLo && pos < cHi
                                        && pos >= 0 && pos < nCol && bc >= 0) {
                                        uint8_t& c = cv[(size_t)pos];
                                        if (c == 0) ++newly;
                                        const int sh2 = (int)bc * 2;
                                        if (((c >> sh2) & 3) < 3) c = (uint8_t)(c + (uint8_t)(1u << sh2));
                                    }
                                    ++i; ++j;
                                } else if (d == 2) {
                                    ++i;
                                } else {
                                    ++j;
                                }
                            }
                        }
                        paintedBases.fetch_add(newly, std::memory_order_relaxed);
                    }
                    ++emittedPer[(size_t)t];
                    p = q;
                }
            });
        }
        for (auto& x : th) x.join();
        int emittedR = 0, skippedR = 0;
        for (int t = 0; t < nt; ++t) {
            if (!bufs[(size_t)t].empty()) fwrite(bufs[(size_t)t].data(), 1, bufs[(size_t)t].size(), stdout);
            std::string().swap(bufs[(size_t)t]);
            emittedR += emittedPer[(size_t)t];
            skippedR += skippedPer[(size_t)t];
        }
        fprintf(stderr, "[out] 本块 mapped=%d skipped=%d | %.0f ms\n", emittedR, skippedR, ms());
        emittedAll += emittedR;
        skippedAll += skippedR;
        readOff += nReads;
        std::vector<int8_t>().swap(QC.enc);
        std::vector<int8_t>().swap(qRev);
        std::vector<Anchor>().swap(an);
    }
    fprintf(stderr, "[out] total mapped=%lld skipped=%lld (of %lld) | %.0f ms\n",
            (long long)emittedAll, (long long)skippedAll, (long long)readOff, ms());

    if (opt.msaOut) {
        int64_t totalCol = 0;
        for (size_t i = 0; i < R.recs.size(); ++i) totalCol += R.recs[i].len;
        const int64_t filled = paintedBases.load(std::memory_order_relaxed);
        FILE* fm = fopen(opt.msaOut, "w");
        if (!fm) { fprintf(stderr, "ERROR: cannot write %s\n", opt.msaOut); return 1; }
        std::string line;
        line.reserve(60);
        for (size_t i = 0; i < R.recs.size(); ++i) {
            fprintf(fm, ">%s\n", R.recs[i].name.c_str());
            const std::vector<uint8_t>& cv = canvas[i];
            const int64_t len = R.recs[i].len;
            line.clear();
            for (int64_t pos = 0; pos < len; ++pos) {
                const uint8_t c = cv[(size_t)pos];
                char ch;
                if (c == 0) {
                    ch = '-';
                } else {
                    const int cnt[4] = { c & 3, (c >> 2) & 3, (c >> 4) & 3, (c >> 6) & 3 };
                    int i1 = 0, m1 = cnt[0];
                    for (int b = 1; b < 4; ++b) if (cnt[b] > m1) { m1 = cnt[b]; i1 = b; }
                    int m2 = 0;
                    for (int b = 0; b < 4; ++b) if (b != i1 && cnt[b] > m2) m2 = cnt[b];
                    ch = (m1 < 2 || m1 == m2 || m2 >= 2) ? 'N' : "ACGT"[i1];
                }
                line.push_back(ch);
                if (line.size() == 60) { fprintf(fm, "%s\n", line.c_str()); line.clear(); }
            }
            if (!line.empty()) fprintf(fm, "%s\n", line.c_str());
        }
        fclose(fm);
        fprintf(stderr, "[msa] %s: %zu 条 / %lld 列，已填 %lld (%.2f%%)\n",
                opt.msaOut, canvas.size(), (long long)totalCol, (long long)filled,
                totalCol ? 100.0 * (double)filled / (double)totalCol : 0.0);
    }
    return emittedAll > 0 ? 0 : 1;
}

// ---------------------------------------------------------------- organelle pipeline (K=9; M1 逐记录索引+无坍缩候选+反转零假设)

// 读取本进程 exec 后真实峰值 RSS（优先 /proc/self/status VmHWM，避免 Linux fork 继承父进程 ru_maxrss）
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

static int runOrganellePipeline(Opt& opt) {
    auto T0 = std::chrono::steady_clock::now();
    auto ms = [&]() {
        return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - T0).count();
    };
    auto stageMs = [&]() { return ms(); };
    double loadRefMs = 0.0, indexMs = 0.0, loadQryMs = 0.0;
    double calibMs = 0.0, candMs = 0.0;
    // 未显式指定 -f 或 --fpr 时，细胞器模式启用 M5 标定默认 --fpr 5e-3（-f 显式传入仍优先）
    if (!opt.fprSet && !opt.minFitSet) {
        opt.fpr = 5e-3;
        opt.fprSet = true;
    }

    double stageStart = stageMs();
    auto refRaw = readFasta(opt.refPath);
    if (refRaw.empty()) { fprintf(stderr, "ERROR: empty ref FASTA\n"); return 1; }
    auto refRecs = buildOrgRecs(refRaw, opt.circularRef, /*needRev=*/false);
    int64_t refTotalBp = 0;
    for (const auto& r : refRecs) refTotalBp += r.len();
    std::vector<FastaRec>().swap(refRaw);
    loadRefMs = stageMs() - stageStart;
    fprintf(stderr, "[load] ref %zu 记录/%lld bp | %.0f ms\n", refRecs.size(), (long long)refTotalBp, ms());

    const int effOccCap = opt.occCapSet ? opt.occCap : 0; // 默认不限流，由 --occ-cap 控制
    OrgIndex refIdx;
    stageStart = stageMs();
    if (!refIdx.build(refRecs, opt.threads, opt.seedMod, effOccCap, opt.occMode)) {
        fprintf(stderr, "ERROR: ref 无有效 9-mer seed\n");
        return 1;
    }
    fprintf(stderr,
            "[index] K=9(mod=%u occCap=%d:%s) seeds=%llu distinct=%u bucket(p50/p95/p99/max)=%u/%u/%u/%u capped=%u(%llu) idx=%.2f MB | %.0f ms\n",
            opt.seedMod, effOccCap, opt.occMode.c_str(),
            (unsigned long long)refIdx.stats.totalSeeds, refIdx.stats.distinctKeys,
            refIdx.stats.bP50, refIdx.stats.bP95, refIdx.stats.bP99, refIdx.stats.bMax,
            refIdx.stats.cappedKeys, (unsigned long long)refIdx.stats.cappedEntries,
            refIdx.idx.size() * sizeof(OrgEntry) / 1048576.0, ms());
    indexMs = stageMs() - stageStart;

    stageStart = stageMs();
    auto qryRaw = readFasta(opt.qryPath);
    if (qryRaw.empty()) { fprintf(stderr, "ERROR: empty query FASTA\n"); return 1; }
    auto qryRecs = buildOrgRecs(qryRaw, opt.circularQry, /*needRev=*/true);
    int64_t qryTotalBp = 0;
    for (const auto& q : qryRecs) qryTotalBp += q.len();
    std::vector<FastaRec>().swap(qryRaw);
    loadQryMs = stageMs() - stageStart;
    fprintf(stderr, "[load] query %zu 记录/%lld bp | %.0f ms\n", qryRecs.size(), (long long)qryTotalBp, ms());

    OrgCalib cal;
    int minFit = opt.minFit;
    stageStart = stageMs();
    runOrgCalib(refRecs, qryRecs, refIdx, opt, cal, minFit);
    calibMs = stageMs() - stageStart;

    CandStats cs{};
    stageStart = stageMs();
    auto cands = collectOrgCandidates(qryRecs, refIdx, cal, opt, minFit, cs);
    candMs = stageMs() - stageStart;
    fprintf(stderr,
            "[cand] qSeeds=%llu rawPairs=%llu selfExcl=%llu passFit=%llu topkDrop=%llu kept=%zu | %.0f ms\n",
            (unsigned long long)cs.qSeeds, (unsigned long long)cs.rawPairs,
            (unsigned long long)cs.selfExcluded, (unsigned long long)cs.passFit,
            (unsigned long long)cs.topkDropped, cands.size(), ms());

    if (opt.dumpCand) {
        FILE* cf = fopen(opt.dumpCand, "w");
        if (!cf) { fprintf(stderr, "ERROR: cannot write %s\n", opt.dumpCand); return 1; }
        for (const auto& c : cands) {
            fprintf(cf, "%s\t%u\t%s\t%u\t%c\t%d\n",
                    qryRecs[c.qrec].name.c_str(), c.qpos,
                    refRecs[c.rrec].name.c_str(), c.rpos,
                    c.strand ? '-' : '+', c.fit);
        }
        fclose(cf);
    }
    if (opt.candOnly) {
        return 0;
    }
    if (cands.empty()) {
        fprintf(stderr, "[cand] NOTE: 无通过指纹筛选的候选 (-f %d)，将正常输出 0 块\n", minFit);
    }

    // M2 + M3：105 bp 核心校验 + 双段仿射 Gotoh 双向 Z-drop 延伸 + 环状联合预算 + 精确 CIGAR 覆盖去重 + 共线桥接 + 双轴原点切分
    const AlignParams ap = alignParamsFromOpt(opt);
    GotohWavefront wfL, wfR;
    wfL.telemetryEnabled = opt.telemetry;
    wfR.telemetryEnabled = opt.telemetry;
    ExactCoverIndex coverIdx;
    ExtendStats es{};
    std::vector<ExtendedBlock> rawBlocks;
    double coverageQueryMs = 0.0, extendCandidateMs = 0.0, acceptCandidateMs = 0.0;
    uint64_t maxExtendedSpan = 0, extendedSpanSum = 0;

    for (const auto& c : cands) {
        const int64_t rMod = refRecs[c.rrec].circular ? refRecs[c.rrec].len() : 0;
        const int64_t qMod = qryRecs[c.qrec].circular ? qryRecs[c.qrec].len() : 0;
        if (opt.telemetry) stageStart = stageMs();
        if (coverIdx.isSeedCovered(c.rrec, c.qrec, c.strand, c.rpos, c.qpos, rMod, qMod)) {
            if (opt.telemetry) coverageQueryMs += stageMs() - stageStart;
            ++es.skippedCovered;
            continue;
        }
        if (opt.telemetry) coverageQueryMs += stageMs() - stageStart;
        ExtendedBlock blk;
        if (opt.telemetry) stageStart = stageMs();
        if (!extendCandidateLinear(c, refRecs[c.rrec], qryRecs[c.qrec], opt, ap, wfL, wfR, blk, es, &coverIdx)) {
            if (opt.telemetry) extendCandidateMs += stageMs() - stageStart;
            continue;
        }
        if (opt.telemetry) {
            extendCandidateMs += stageMs() - stageStart;
            stageStart = stageMs();
        }
        const int64_t spanLen = std::max(blk.rEnd - blk.rStart, blk.qEnd - blk.qStart);
        maxExtendedSpan = std::max<uint64_t>(maxExtendedSpan, (uint64_t)std::max<int64_t>(0, spanLen));
        extendedSpanSum += (uint64_t)std::max<int64_t>(0, spanLen);
        const double id = blk.alen > 0 ? (double)blk.matches / (double)blk.alen : 0.0;
        if (spanLen < opt.minBlockLen || blk.score < opt.minBlockScore || id < opt.minBlockId) {
            ++es.finalRejected;
            if (opt.telemetry) acceptCandidateMs += stageMs() - stageStart;
            continue;
        }
        coverIdx.addBlock(blk, rMod, qMod);
        rawBlocks.push_back(std::move(blk));
        if (opt.telemetry) acceptCandidateMs += stageMs() - stageStart;
    }

    const size_t rawBlockCount = rawBlocks.size();
    stageStart = stageMs();
    auto bridged = bridgeCollinearBlocks(std::move(rawBlocks), refRecs, qryRecs, opt, ap, es);
    const double bridgeMs = stageMs() - stageStart;
    const size_t bridgedBlockCount = bridged.size();
    // M4：在整块阶段执行同位点去重 + 双轴原坐标竞争归属（1to1 含中部切割与对称 IR 歧义标记 / all）
    size_t nPrimary = 0, nSecondary = 0, nAmbig = 0;
    CompetitionTelemetry competitionTelemetry{};
    stageStart = stageMs();
    auto resolved = resolveCompetition(std::move(bridged), refRecs, qryRecs, opt, ap,
                                       nPrimary, nSecondary, nAmbig,
                                       opt.telemetry ? &competitionTelemetry : nullptr);
    const double competitionMs = stageMs() - stageStart;
    const size_t resolvedBlockCount = resolved.size();
    if (opt.assignMode == "all" && (refIdx.stats.cappedKeys > 0 || cs.topkDropped > 0)) {
        fprintf(stderr, "[assign] NOTE: --assign all 受上游限流影响 (cappedKeys=%u topkDrop=%llu)，对照请设 --occ-cap 0 --seed-topk 0\n",
                refIdx.stats.cappedKeys, (unsigned long long)cs.topkDropped);
    }
    fprintf(stderr, "[assign] mode=%s primary=%zu secondary=%zu ambiguous=%zu | %.0f ms\n",
            opt.assignMode.c_str(), nPrimary, nSecondary, nAmbig, ms());

    // 先完成整块竞争与验收，再按双轴原点并集切分输出合法 [0, L) 片段
    stageStart = stageMs();
    auto blocks = splitCircularBlocks(resolved, refRecs, qryRecs, ap);
    const double splitMs = stageMs() - stageStart;
    std::sort(blocks.begin(), blocks.end(), [](const ExtendedBlock& a, const ExtendedBlock& b) {
        if (a.primary != b.primary) return a.primary > b.primary;
        if (a.rrec != b.rrec) return a.rrec < b.rrec;
        if (a.rStart != b.rStart) return a.rStart < b.rStart;
        if (a.qrec != b.qrec) return a.qrec < b.qrec;
        return a.qStart < b.qStart;
    });

    FILE* af = nullptr;
    const double preOutputMs = ms();
    stageStart = stageMs();
    if (opt.anchorsOut) {
        af = fopen(opt.anchorsOut, "w");
        if (!af) { fprintf(stderr, "ERROR: cannot write %s\n", opt.anchorsOut); return 1; }
    }
    int emitted = 0;
    uint64_t replayFail = 0;
    for (const auto& b : blocks) {
        const auto& rr = refRecs[b.rrec];
        const auto& qr = qryRecs[b.qrec];
        const int8_t* qSeq = b.strand ? qr.rev.data() : qr.seq.data();
        const auto rep = replayCigar(rr.seq.data(), rr.len(), b.rStart, qSeq, qr.len(), b.qStart, b.cigar, ap);
        if (!rep.ok || rep.score != b.score || rep.matches != b.matches || rep.alen != b.alen) {
            ++replayFail;
        }
        const int64_t qsFwd = b.strand ? (qr.len() - b.qEnd) : b.qStart;
        const int64_t qeFwd = b.strand ? (qr.len() - b.qStart) : b.qEnd;
        const double ident = b.alen > 0 ? (double)b.matches / (double)b.alen : 0.0;
        const double div = 1.0 - ident;
        const std::string cg = formatCigar(b.cigar, opt.cigarM);
        printf("%s\t%lld\t%lld\t%lld\t%c\t%s\t%lld\t%lld\t%lld\t%d\t%d\t%d\ttp:A:%c\tAS:i:%d\tid:f:%.4f\tdv:f:%.4f\tks:i:%d\tsf:i:%d",
               qr.name.c_str(), (long long)qr.len(), (long long)qsFwd, (long long)qeFwd,
               b.strand ? '-' : '+', rr.name.c_str(), (long long)rr.len(),
               (long long)b.rStart, (long long)b.rEnd,
               b.matches, b.alen, b.ambiguous ? 0 : 255, b.primary ? 'P' : 'S', b.score, ident, div,
               b.coreScore, b.seedFit);
        if (b.blockGroup > 0) printf("\tbg:i:%d", b.blockGroup);
        if (b.ambiguous) printf("\tam:i:1");
        printf("\tcg:Z:%s\n", cg.c_str());
        if (af) {
            fprintf(af, "%s\t%lld\t%lld\t%s\t%lld\t%lld\t%c\t%d\t%d\n",
                    rr.name.c_str(), (long long)b.rStart, (long long)b.rEnd,
                    qr.name.c_str(), (long long)qsFwd, (long long)qeFwd,
                    b.strand ? '-' : '+', b.score, b.coreScore);
        }
        ++emitted;
    }
    if (af) fclose(af);

    if (opt.mafOut) {
        if (!writeMaf(opt.mafOut, blocks, refRecs, qryRecs)) return 1;
        fprintf(stderr, "[maf] %s: %d 块\n", opt.mafOut, emitted);
    }
    if (opt.msaOut) {
        if (!writeOrgMsa(opt.msaOut, blocks, refRecs, qryRecs)) return 1;
    }
    const double outputMs = stageMs() - stageStart;

    fprintf(stderr,
            "[ext] skippedCovered=%llu coreTested=%llu(trunc=%llu) coreRej=%llu extended=%llu finalRej=%llu bridged=%llu(rej=%llu) replayFail=%llu | wsPeak=%.2f MB rss=%.1f MB | total %.0f ms\n",
            (unsigned long long)es.skippedCovered, (unsigned long long)es.coreTested,
            (unsigned long long)es.coreTruncTested, (unsigned long long)es.coreRejected,
            (unsigned long long)es.extended, (unsigned long long)es.finalRejected,
            (unsigned long long)es.bridgedMerges, (unsigned long long)es.bridgeRejected,
            (unsigned long long)replayFail,
            (double)es.peakWorkspaceBytes / 1048576.0, peakRssMB(), ms());
    const char* outStatus = replayFail > 0 ? "replay_error" : (emitted > 0 ? "ok" : "no_hits");
    fprintf(stderr, "[out] blocks=%d status=%s | total %.0f ms\n", emitted, outStatus, ms());
    if (opt.telemetry) {
        fprintf(stderr,
                "[telemetry] ms(load_ref=%.3f,index=%.3f,load_qry=%.3f,calibration=%.3f,candidates=%.3f,coverage_query=%.3f,extension_incl_dp=%.3f,accept_cover_add=%.3f,bridge=%.3f,competition=%.3f,circular_split=%.3f,output=%.3f)\n",
                loadRefMs, indexMs, loadQryMs, calibMs, candMs, coverageQueryMs,
                extendCandidateMs, acceptCandidateMs, bridgeMs, competitionMs, splitMs, outputMs);
        fprintf(stderr,
                "[telemetry] dp_cells=%llu dp_ms=%.3f traceback_calls=%llu traceback_columns=%llu traceback_ms=%.3f max_diagonal_width=%llu candidate_rejections(covered=%llu,core=%llu,early_core_bound=%llu,final=%llu) raw_blocks=%zu bridged_blocks=%zu resolved_blocks=%zu emitted_blocks=%zu extended_span_bp(sum=%llu,max=%llu)\n",
                (unsigned long long)(wfL.telemetryDpCells + wfR.telemetryDpCells),
                wfL.telemetryDpMs + wfR.telemetryDpMs,
                (unsigned long long)(wfL.telemetryTraceCalls + wfR.telemetryTraceCalls),
                (unsigned long long)(wfL.telemetryTraceCols + wfR.telemetryTraceCols),
                wfL.telemetryTraceMs + wfR.telemetryTraceMs,
                (unsigned long long)std::max(wfL.telemetryMaxDiagWidth, wfR.telemetryMaxDiagWidth),
                (unsigned long long)es.skippedCovered, (unsigned long long)es.coreRejected,
                (unsigned long long)es.earlyCoreRejected, (unsigned long long)es.finalRejected,
                rawBlockCount, bridgedBlockCount,
                resolvedBlockCount, blocks.size(), (unsigned long long)extendedSpanSum,
                (unsigned long long)maxExtendedSpan);
        fprintf(stderr,
                "[telemetry] competition(input=%zu,deduped=%zu,dedup_removed=%zu,primary_without_overlap=%llu,overlap_carve_origins=%llu,secondary_originals=%llu,requeued_pieces=%llu,filtered_pieces=%llu,negative_pocket_replacements=%llu)\n",
                competitionTelemetry.inputBlocks, competitionTelemetry.dedupedBlocks,
                competitionTelemetry.inputBlocks - competitionTelemetry.dedupedBlocks,
                (unsigned long long)competitionTelemetry.primaryWithoutOverlap,
                (unsigned long long)competitionTelemetry.overlapCarveOrigins,
                (unsigned long long)competitionTelemetry.secondaryOriginals,
                (unsigned long long)competitionTelemetry.requeuedPieces,
                (unsigned long long)competitionTelemetry.filteredPieces,
                (unsigned long long)competitionTelemetry.negativePocketReplacements);
        fprintf(stderr, "[telemetry] measured_pipeline_ms=%.3f unclassified_before_output_ms=%.3f\n",
                ms(), std::max(0.0, preOutputMs - (loadRefMs + indexMs + loadQryMs + calibMs + candMs +
                    coverageQueryMs + extendCandidateMs + acceptCandidateMs + bridgeMs + competitionMs + splitMs)));
    }
    return replayFail == 0 ? 0 : 1;
}

// ---------------------------------------------------------------- main

static void printHelp() {
    fprintf(stderr,
"Usage: wga3 [options] ref.fa[.gz] query.fa[.gz]\n"
"\n[细胞器 / 长序列模式（默认 K=9, 105 bp 核心窗口；v1.1 标定参数）]\n"
"  --mod INT         9-mer 按键抽样模数 (默认 1=全保留；速度优先可用 2~3)\n"
"  -f INT            显式指定最小指纹分 (覆盖默认 --fpr)\n"
"  --fpr F           按 rev(Ref) 条件阴性分布自动定 -f (默认 5e-3；短基因组 <10 kb 提示 LOW_CONFIDENCE)\n"
"  --fdr F           --fpr 的兼容别名（实际量仍为候选级 FPR）\n"
"  --far-mode STR    远场 3-mer 打分: raw | centered | emp (默认 emp)\n"
"  --onesided        启用单侧同源峰值保护\n"
"  --onesided-alpha F 单侧峰值倍率 α (默认 1.414)\n"
"  --occ-cap INT     重复桶限流上限 (0=不限流；-c 为兼容别名)\n"
"  --occ-mode STR    重复桶限流模式: stride | drop (默认 stride)\n"
"  --seed-topk INT   单 query seed 候选保留上限 (默认 0=不限流)\n"
"  --min-near-valid INT 近场双侧合计最少有效位点数 (默认 0)\n"
"  --dump-cand FILE  导出 M1 候选对 TSV\n"
"  --cand-only       仅执行至 M1 候选收集与统计后退出\n"
"  --telemetry       输出分阶段计时、DP 单元与回溯工作量（结果不受影响）\n"
"  --wn F / --wf F   近/远指纹权重 (默认 1.0 / 1.0)\n"
"  --linear          线性序列模式 (默认)\n"
"  --circular        ref 与 query 均按环状记录处理\n"
"  --circular-ref    仅 ref 按环状记录处理\n"
"  --circular-qry    仅 query 按环状记录处理\n"
"  --match INT       匹配分 (默认 3；不占用既有 -A FILE)\n"
"  --mismatch INT    错配罚分正值 (默认 4)\n"
"  --gap-open INT    短空位开启罚分 O1 (默认 18)\n"
"  --gap-ext INT     短空位延伸罚分 E1 (默认 3)\n"
"  --gap-open2 INT   长空位开启罚分 O2 (默认 42)\n"
"  --gap-ext2 INT    长空位延伸罚分 E2 (默认 1)\n"
"  -z / --zdrop INT  ksw2 风格 Z-drop 阈值 (默认 270)\n"
"  -w / --max-band INT 自适应最大半带宽 (默认 512)\n"
"  --max-bridge INT  共线相邻块缺口最大桥接长度 (默认 1000)\n"
"  --core-score INT  105 bp 核心最低 Gotoh 得分 (默认 60)\n"
"  --core-id F       105 bp 核心最低一致率 (默认 0.55)\n"
"  --core-min-span INT 截断核心最短跨度 (默认 40)\n"
"  --frozen-core     核心边缘冻结再外延（对照模式；默认连续 DP 外延）\n"
"  --rescue-core     允许端点/截断核心按 --core-min-span 救援\n"
"  --fast-core-reject 以保守得分上界提前拒绝不可能通过核心分数的候选（默认关闭）\n"
"  --min-score INT   最终输出块最低得分 (默认 0)\n"
"  --min-len INT     最终输出块最短跨度 bp (默认 60)\n"
"  --min-block-id F  最终输出块最低一致率 (默认 0.55)\n"
"  --assign STR      竞争归属策略: 1to1 | all (默认 1to1)\n"
"  --secondary       在 1to1 模式下同时输出 tp:A:S 次级块\n"
"  --rescue-relocation 尝试从主块删除区恢复唯一移位片段 (线性 1to1)\n"
"  --rescue-short-inv 尝试恢复双侧锚定的 40–59 bp 精确倒位 (线性 1to1)\n"
"  --maf FILE        输出 UCSC MAF 格式比对（保留成对插入列）\n"
"  --msa FILE        输出参考骨架投影 FASTA（丢弃 query 插入列）\n"
"  --cigar-m         CIGAR 使用经典 M/I/D 代替 =/X/I/D\n"
"\n[通用 / 自比对 / 旧链化兼容选项]\n"
"  -t INT            线程数 (默认 min(16,cores))\n"
"  -c INT            --occ-cap 别名 (短读模式默认 200)\n"
"  -S / --self       自比对（排除同位点主对角线）\n"
"  --self-diag INT   自比对主对角线排除半径 (默认 500 bp)\n"
"  -A FILE           输出锚点明细\n"
"  -g / -n / --min-span / --ext / --lookback / --drift-frac / --drift-abs / --gap-cost / --max-blocks\n"
"                    旧链化兼容参数\n"
"\n[短读回贴模式（模板隔离 K=14, mod=7）]\n"
"  --reads INT       定长读模式\n"
"  --chunk INT       每块读条数 (默认 8000000)\n"
"  --topk INT        每读全读比对候选数 (默认 5)\n"
"  --min-id F        读定案最低 identity (默认 0.70)\n"
"  --gapmask INT     短读 MSA gap 两侧不投票列数 (默认 2)\n"
"  --selftest        运行内置对拍自检\n");
}

int main(int argc, char** argv) {
    Opt opt;
    std::vector<const char*> pos;
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        auto needStr = [&]() -> const char* {
            if (i + 1 >= argc) { fprintf(stderr, "ERROR: %s needs a value\n", a.c_str()); exit(2); }
            return argv[++i];
        };
        auto needInt = [&](auto& dst) {
            const char* v = needStr();
            using T = std::decay_t<decltype(dst)>;
            if constexpr (std::is_same_v<T, int64_t>) dst = atoll(v);
            else if constexpr (std::is_same_v<T, uint32_t>) dst = (uint32_t)strtoul(v, nullptr, 10);
            else dst = atoi(v);
        };
        auto needDbl = [&](double& dst) { dst = atof(needStr()); };

        if (a == "-f") { needInt(opt.minFit); opt.minFitSet = true; }
        else if (a == "-t") needInt(opt.threads);
        else if (a == "-c" || a == "--occ-cap") { needInt(opt.occCap); opt.occCapSet = true; }
        else if (a == "--occ-mode") opt.occMode = needStr();
        else if (a == "--mod") needInt(opt.seedMod);
        else if (a == "--seed-topk") needInt(opt.seedTopK);
        else if (a == "--min-near-valid") needInt(opt.minNearValid);
        else if (a == "--far-mode") opt.farMode = needStr();
        else if (a == "--onesided") opt.onesided = true;
        else if (a == "--onesided-alpha") needDbl(opt.onesidedAlpha);
        else if (a == "--dump-cand") opt.dumpCand = needStr();
        else if (a == "--cand-only") opt.candOnly = true;
        else if (a == "--telemetry") opt.telemetry = true;
        else if (a == "--linear") { opt.circularRef = false; opt.circularQry = false; }
        else if (a == "--circular") { opt.circularRef = true; opt.circularQry = true; }
        else if (a == "--circular-ref") opt.circularRef = true;
        else if (a == "--circular-qry") opt.circularQry = true;
        else if (a == "--match") needInt(opt.matchScore);
        else if (a == "--mismatch") needInt(opt.mismatchPen);
        else if (a == "--gap-open") needInt(opt.gapOpen1);
        else if (a == "--gap-ext") needInt(opt.gapExt1);
        else if (a == "--gap-open2") needInt(opt.gapOpen2);
        else if (a == "--gap-ext2") needInt(opt.gapExt2);
        else if (a == "-z" || a == "--zdrop") needInt(opt.zdrop);
        else if (a == "-w" || a == "--max-band") needInt(opt.maxBand);
        else if (a == "--max-bridge") needInt(opt.maxBridge);
        else if (a == "--frozen-core") opt.frozenCore = true;
        else if (a == "--rescue-core") opt.rescueCore = true;
        else if (a == "--fast-core-reject") opt.fastCoreReject = true;
        else if (a == "--core-score") needInt(opt.coreMinScore);
        else if (a == "--core-id") needDbl(opt.coreMinId);
        else if (a == "--core-min-span") needInt(opt.coreMinSpan);
        else if (a == "--min-score") needInt(opt.minBlockScore);
        else if (a == "--min-len") needInt(opt.minBlockLen);
        else if (a == "--min-block-id") needDbl(opt.minBlockId);
        else if (a == "--assign") opt.assignMode = needStr();
        else if (a == "--secondary") opt.emitSecondary = true;
        else if (a == "--rescue-relocation") opt.rescueRelocation = true;
        else if (a == "--rescue-short-inv") opt.rescueShortInv = true;
        else if (a == "--cigar-m") opt.cigarM = true;
        else if (a == "--maf") opt.mafOut = needStr();
        else if (a == "-g") needInt(opt.maxGap);
        else if (a == "-n") needInt(opt.minAnchors);
        else if (a == "-S" || a == "--self") opt.selfMode = true;
        else if (a == "--self-diag") needInt(opt.selfDiag);
        else if (a == "--min-span") needInt(opt.minSpan);
        else if (a == "--ext") needInt(opt.extLen);
        else if (a == "--lookback") needInt(opt.lookback);
        else if (a == "--drift-frac") needDbl(opt.driftFrac);
        else if (a == "--drift-abs") needInt(opt.driftAbs);
        else if (a == "--gap-cost") needDbl(opt.gapCost);
        else if (a == "--max-blocks") needInt(opt.maxBlocks);
        else if (a == "--pad-seed") opt.padSeed = (unsigned)atoi(needStr());
        else if (a == "--chunk") needInt(opt.chunkReads);
        else if (a == "--msa") opt.msaOut = needStr();
        else if (a == "--gapmask") needInt(opt.gapMask);
        else if (a == "--topk") needInt(opt.topK);
        else if (a == "--min-id") needDbl(opt.minReadId);
        else if (a == "--fpr") { needDbl(opt.fpr); opt.fprSet = true; opt.legacyFdrAlias = false; }
        else if (a == "--fdr") { needDbl(opt.fpr); opt.fprSet = true; opt.legacyFdrAlias = true; }
        else if (a == "--wn") needDbl(opt.wN);
        else if (a == "--wf") needDbl(opt.wF);
        else if (a == "-A") opt.anchorsOut = needStr();
        else if (a == "--reads") needInt(opt.readLenOpt);
        else if (a == "--selftest") opt.selftest = true;
        else if (a == "-h" || a == "--help") { printHelp(); return 0; }
        else if (!a.empty() && a[0] == '-') {
            fprintf(stderr, "ERROR: unknown option %s\n", a.c_str());
            return 2;
        } else {
            pos.push_back(argv[i]);
        }
    }
    if (opt.selftest) return runSelfTest();
    if (pos.size() != 2) {
        fprintf(stderr, "Usage: wga3 [options] ref.fa query.fa  (see -h)\n");
        return 1;
    }
    opt.refPath = pos[0];
    opt.qryPath = pos[1];

    if (opt.readLenOpt > 0) return runReadsPipeline(opt);
    return runOrganellePipeline(opt);
}
