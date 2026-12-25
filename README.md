# wga — 细胞器基因组 seed-extension 比对器（含 K=14 短读回贴模式）

单文件 C++20 实现，零外部依赖。默认运行**细胞器 / 长序列 seed-extension 模式**（`K=9`、105 bp 核心窗口、双段仿射 Gotoh 双向延伸、逐记录环状拓扑、双轴竞争与微倒位救援），可用于替代传统的“注释 → 拆分 CDS/IGS → 竞争性比对 → 拼接”成对流程；同时通过 C++20 模板隔离完整保留原有的 `--reads` 定长短读回贴模式（`K=14, mod=7`）。

---

## 核心算法设计

### 1. 细胞器 / 长序列模式（默认，`K=9`）
- **105 bp 核心窗口指纹**（`32 + 16 + 9 + 16 + 32`）：
  - 中央 **9-mer** 精确 seed（`4^9 = 262,144` 直址索引，默认 `--mod 1` 全保留，无跨记录污染，支持 `--occ-cap` / `--occ-mode stride|drop`）。
  - 近场左右各 **16 bp** 2-bit 相位编码 + 64-bit `nearValid` 有效位掩码（`N` 不编作 `A`）。
  - 远场左右各 **32 bp** 高速 **64-bit 3-mer 存在位图**，支持 `raw`、`centered` 与经验信息量加权中心化 `emp`（默认，8 KB L1 查表）三种打分，并可选 `--onesided` 单侧峰值保护。
- **`rev(Ref)` 条件反转非互补零假设标定**：在真实共享 9-mer 桶上蓄水池抽样，对综合分做实证 z-score 标准化，默认按候选级 `--fpr 5e-3` 自动定阈值 `-f`（也支持显式 `-f` 覆盖）。当真实共享阴性对数达到高置信门限（如叶绿体及 16 kb 高 AT 线粒体）时纯用条件共享对，不掺入合成密度分箱样本；对极短序列（<10 kb）显式输出 `confidence=LOW_CONFIDENCE` 警告与实测 `fullRevFPR`。
- **105 bp 完整核心验证 + 双段仿射 Gotoh 双向 Z-drop 延伸**：
  - 反对角线波前引擎采用 ksw2 等价双段仿射空位 $\min(O_1+kE_1, O_2+kE_2)$、自适应带宽中心漂移与 ksw2 `E2` Z-drop，默认在 105 bp 核心边缘校验后**连续保留 5 态 DP 状态**向两侧延伸（另提供 `--frozen-core` 与 `--rescue-core` 选项）。
  - 精确 CIGAR 覆盖索引 + 核心边界收敛检查避免重复整圈延伸；支持共线纯 indel / gapped 桥接与全量 `replayCigar` 回放检验。
- **逐记录环状拓扑**：支持 `--linear`（默认）、`--circular`、`--circular-ref`、`--circular-qry`；对短环记录（`9 ≤ L < 105`）防碱基自复用，对长环记录使用 `3*L` 连续缓冲 + $O(n_L+n_R)$ 联合消耗预算，并在竞争验收后按 ref / query 双轴原点并集切分为合法 `[0, L)` 片段（共享 `bg:i:` 组标签）。
- **双轴竞争归属与微倒位救援**：
  - 无歧义侧翼锚定块优先于对称等价重复块（防止无侧翼孤立 IR 抢占跨边界主块）；
  - 按双轴原坐标位图进行中部切割、残余重入队竞争与共线上下文支持；对无侧翼区分的对称等价 IR 显式标注 `am:i:1` 与 `MAPQ=0`；
- 负分错配口袋局部替换可救援被长共线块跨过的局部微倒位（如 120 bp 反链微倒位）。
- `--rescue-relocation` 与 `--rescue-short-inv` 是独立的**默认关闭**实验开关：前者在双侧锚定且有唯一次块证据时尝试恢复主块删除区内的移位片段；后者尝试恢复 40–59 bp 的双侧精确锚定倒位。当前仅支持线性 `1to1`，结果会重新回放并检查区间占用；未经独立数据确认前，不建议在生产流程中默认启用。

### 2. 短读回贴模式（`--reads LEN`，模板隔离 `K=14, mod=7`）
- 与原版核基因组短读模式保持模板级内存隔离：`K=14, mod=7`（28-bit 键空间、292.6 MB 直址表、4-bit 打包 ref、分块流式 `--chunk`、逐读带状全局比对 + `--msa` 多数票画布），不受细胞器 `K=9` 改造影响。

---

## 编译与自检

```bash
g++ -O2 -std=c++20 -pthread -o wga3               wga3.cpp
g++ -O2 -std=c++20          -o maskfa             maskfa.cpp
g++ -O2 -std=c++20          -o partition_baseline partition_baseline.cpp   # 传统分区基线对照工具
```

需要 GCC 13+（用到 `std::atomic<T[]>`）。运行内置暴力对拍与端到端自检：

```bash
./wga3 --selftest
```

输出 `[selftest] overall -> PASS`（13 项，覆盖 `K14-mod7` / `K9-mod{1,3,7}`、`nearValid`、`N==N` DP、40 组全矩阵 Gotoh 暴力对拍、200 bp indel 自适应漂移、环状短记录与双轴 3 段切分、中部切割 / 孤立 IR 歧义 / 负链 MAF 回取、微倒位口袋替换、无歧义优先竞争与 16 kb 高 AT 短基因组零假设校准）。

性能定位可在成对运行时加 `--telemetry`，查看阶段墙钟、实际 DP 单元、回溯列、最大反对角线宽度及筛选/竞争前后的块数；该遥测默认关闭，PAF/MAF 内容不变。`--fast-core-reject` 是默认关闭的实验开关：只有保守上界证明候选不可能达到 `--core-score` 时，才跳过另一侧核心 DP；当前仅在较高核心阈值的诊断输入上观察到减少 DP 工作量，默认阈值下没有收益证据，不能据此调高默认值或宣称默认提速。

路线图配套工具：`bench_pairwise.py` 对固定的本地/上游配置检查退出状态、输出与可回放结果；`bench_events.py` 以独立表报告重复滑移等价事件、缺口拆块断点和主/次块目标坐标召回（不替代旧严格分数）；`bench_regression.py` 支持 `quick`、`real`、`nightly` 和 `--only` 单例，交错计时后输出规范化主映射/CIGAR/歧义差异；`bench_validation.py` 提供配对整树 bootstrap、盲测配置哈希冻结和显式 dry-run/执行入口。单测建议在项目评测依赖环境运行：

```bash
/home/cirno1/miniforge3/envs/mga-co/bin/python -B -m unittest discover -v
```

小范围等价检查示例（运行目录须为新的 `bench_runs/v13_suite_test/` 子目录）：

```bash
python -B bench_regression.py --only cp_low \
  --baseline bench_runs/v13/base/wga3 --candidate bench_runs/v13/wga3_final \
  --out bench_runs/v13_suite_test/review
```

---

## 细胞器基因组比对用法

### 1. 完整环状细胞器成对比对（推荐）

```bash
# 默认已内置 v1.1 标定参数（--far-mode emp --fpr 5e-3 --match 3 --mismatch 4 --gap-open 18 --gap-ext 3 --gap-open2 42 --gap-ext2 1 -z 270 --core-score 60 --core-id 0.55 --min-len 60 --min-block-id 0.55）
./wga3 --circular -t 4 --maf out.maf --msa qry.on.ref.fa \
       ref_plastome.fa qry_plastome.fa > out.paf 2> out.log
```

- **退出码契约（细胞器模式）**：`0` = 正常完成（含合法零命中，日志输出 `[out] blocks=0 status=no_hits` 且 `replayFail=0`）；`1` = I/O、空 FASTA 或内部回放错误；`2` = 命令行参数错误。

- **PAF 输出（stdout）**：标准 12 列 + `tp:A:P|S`、`AS:i:`、`id:f:`、`dv:f:`、`ks:i:`（核心分）、`sf:i:`（指纹分）、`bg:i:`（跨原点同组片段编号）、`am:i:1`（对称重复歧义，同时 `MAPQ=0`）、`cg:Z:`（默认 `=/X/I/D`，可用 `--cigar-m` 切换经典 `M/I/D`）。
- **MAF 输出（`--maf`）**：标准 UCSC MAF，负链遵守 `start = L - e` 与反向互补序列规范，**完整保留成对插入列**。
- **参考骨架 FASTA（`--msa`）**：将 `tp:A:P` 主块按 CIGAR 投影到参考骨架，与 ref 等长，便于快速拼接观察；**会丢弃 query 插入列**（与传统保留插入列的多序列对齐不同，详见下方“已知限制”）。

### 2. 环状参考 vs 线性草图 Contigs

```bash
# Ref 视为环状，Query（草图 contigs）视为线性；加 --secondary 同时输出次级 IR 拷贝
./wga3 --circular-ref --secondary -t 4 --maf draft.maf \
       ref_plastome.fa draft_contigs.fa > draft.paf 2> draft.log
```

- 跨越 Ref 原点的草图 contig 会无缝跨越 `[L-a, L) + [0, b)` 并切为同组 `bg:i:` 主块；
- 缺乏侧翼上下文的孤立 IR contig 不会抢占带侧翼主块，并在 PAF 中显式标为 `MAPQ=0` 与 `am:i:1`。

### 3. 自比对定位 IR / 重复并屏蔽

```bash
# 1) 环状自比对找反向重复（如叶绿体 IRb <-> IRa）
./wga3 -S --circular -t 4 plastome.fa plastome.fa > self.paf 2> self.log

# 2) 按 PAF 屏蔽重复区间（maskfa 已支持超长 CIGAR 行及 id:f: / id:f= / 列10/11 回算）
./maskfa plastome.fa plastome.masked.fa self.paf --min-span 300 --min-id 0.65
```

### 4. v1.1 独立留出集与传统注释分区基线实跑对照（[bench_organelle.py](file:///home/cirno1/standalone/wga-co/bench_organelle.py)，`-t 4`）

调参集（Family T，seed `1001..1006`）与留出集（冻结 Family H `9001..9007` + 全新含 1–2 bp 微 indel 的 Family H2 `9501..9505`）完全独立；全部样例 `rc = 0`、`replayFail = 0` 且 PAF/MAF gap 列逐列一致：

| 留出场景 | Base F1 | FullCol F1 | `I` (tp/fpH/true) | `D` (tp/fpH/true) | Indel EvtF1 | 定位 Med/p95 | 1–2 bp 召回 | 微倒位 | 峰值 RSS | 耗时 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `H_cp_low(4%/12%)` | **0.9999** | **0.9997** | 413/10/423 | 344/10/354 | **1.0000** | 0/2 bp | — | 1.000 | 95.9 MB | 2.50 s |
| `H_cp_mid(12%/28%)` | **0.9997** | **0.9994** | 351/10/361 | 321/27/348 | **1.0000** | 0/6 bp | — | 1.000 | 88.3 MB | 0.96 s |
| `H_cp_high(22%/38%)` | **0.9993** | **0.9989** | 377/30/406 | 354/34/387 | **0.9091** | 1/6 bp | — | 1.000 | 97.9 MB | 1.01 s |
| `H_cp_IRexp+RC` | **0.9898** | **0.9897** | 347/20/367 | 346/11/357 | **1.0000** | 1/3 bp | — | 0.996 | 128.4 MB | 2.12 s |
| `H_mt16k(82%AT,22%)` | **0.9980** | **0.9973** | 53/8/60 | 45/4/48 | 0.8571 | 2/3 bp | — | — | 19.7 MB | 95 ms |
| `H2_cp_mid(+1-2bp)` | **0.9992** | **0.9988** | 362/30/392 | 365/39/404 | **0.9636** | 1/6 bp | **0.929** | 0.988 | 98.0 MB | 0.94 s |
| `H2_cp_high(+1-2bp)` | **0.9991** | **0.9988** | 288/38/321 | 413/23/431 | **0.8966** | 1/4 bp | **0.929** | 0.979 | 103.2 MB | 1.00 s |
| `H2_mt16k(+1-2bp)` | **0.9988** | **0.9985** | 60/3/63 | 50/2/52 | **1.0000** | 0/1 bp | **1.000** | — | 19.8 MB | 89 ms |
| 阴性对照 (153k 72%AT / 80k 85%AT) | — | — | **FP = 0 (`rc=0, status=no_hits`)** | — | — | — | — | — | 57.5 / 43.0 MB | 0.82 / 1.53 s |

- **与传统注释分区基线实跑对比（同留出集）**：无注释 `wga3` 在 `H_cp_mid` / `H_cp_high` / `H2_cp_mid` / `H2_cp_high` 上与 **110 个理想真值分区 Oracle 基线（同打分）** 的 `Base F1`（`0.9991–0.9997` vs `0.9992–0.9997`）、`FullCol F1`（`0.9988–0.9994` vs `0.9988–0.9995`）与 `MAF_I` 几乎重合，并显著优于含 2 处漏注微倒位与 10 处 ±30 bp 边界偏移的**不完美注释分区基线**（`EvtF1`: `0.90–1.00` vs `0.60–0.79`，`microInv`: `0.98–1.00` vs `0.00`）。
- **短基因组校准说明**：16 kb 82% AT 线粒体与 ≥50 kb 基因组均为 `confidence=HIGH`（实测 `fullRevFPR / targetFPR ≈ 1.00–1.07`）；极短序列（<10 kb 或低 AT 16 kb）若真实共享阴性对低于高置信门限，程序将显式输出 `confidence=LOW_CONFIDENCE` 警告，建议结合日志中的 `fullRevFPR` 酌情用 `-f` 微调。
- **速度提示**：大批量近缘叶绿体比对可使用 `--mod 2` 或 `--mod 3`，在保持 F1 基本不变的前提下大幅减少核心校验量。

---

### 5. v1.2 多面板评测

见 [评测操作说明](BENCHMARK.md)、[方案](benchmark_plan_v1_2.md) 和 [分阶段实测记录](PROGRESS.md)。评测程序保留 v1.1 默认比对参数，提供严格事件评分、真实茄科、模拟树、压力与资源测试。初次验证可在本目录执行以下命令。

```bash
conda activate mga-co
python -m unittest test_bench
python bench_suite.py tree --quick --taxa 4 --heights 0.02 --out bench_runs/demo
```

### 多记录 FASTA 星形投影（v1.4，已通过盲测验收）

`wga_star.py` 从一个多记录 FASTA 选择参考并按 `reference → query` 运行成对引擎，输出参考骨架投影（插入列不保留）。**推荐优先使用默认的 `--reference auto` 模式**（按环状序列全量去重 canonical 15-mer 距离和自动选参考，已通过 v1.4 30 树独立盲测 17/17 项验收，高分化 MAE 相对固定首叶降低 49.05%、相对随机参考降低 19.77%，详见 [v1.4 盲测交付报告](ANALYSIS_v14_BLIND_TREE_20261225.md)）；若数据有线性边界使用 `--linear`，也可用 `--reference <FASTA_ID>` 显式指定参考作为回退。程序保存 `choices.tsv`、逐对 PAF/投影和运行日志；只有全部查询均经 PAF/投影一致性验证后才生成完整 `star.fa`。

```bash
python -B wga_star.py --input samples.fa --reference auto --wga ./wga3 \
  --threads 4 --out bench_runs/star_run
python -B wga_star.py --input samples.fa --reference sp00 --wga ./wga3 \
  --threads 4 --out bench_runs/star_fixed
```

`sp00` 应替换为实际记录 ID。`projections.tsv` 的 `blocks` 是回放通过的主块数，不是比对碱基数。`no_hits` 保留全缺口行；运行或回放失败不生成完整 `star.fa`。

### 仅跑开发集星形方向与续跑（v1.4）

从 `wga-co/` 执行。`--star-only` 只接受开发种子 `21001–21003`，不运行全对、变换、单拷贝或 MAFFT。下例使用本机归档的原引擎，在 1/16 长度上跑一棵 20 叶树。没有该归档时可用已构建的 `./wga3` 做开发测试，不能与冻结版混记。

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
run=$(mktemp -d bench_runs/v13_suite_test/v14.XXXXXXXX)
star=(python -B bench_suite.py tree --star-only --quick --references sp00 auto random3
      --seeds 21001 --heights 0.10 --taxa 20 --jobs 4 --threads 4
      --wga bench_runs/v13/wga3_final --out "$run/dev")
"${star[@]}"
"${star[@]}" --resume
python -B bench_report.py "$run/dev"
python -B bench_indel.py --archive "$run/dev" --tree s21001_h0.1 --out "$run/indel"
```

`--references` 可选任意已有叶名、`auto`、`random3` 的非重复组合。随机参考按本次种子升序抽取，同种子各树高复用。`choices.tsv` 和 `star_plan.json` 在比对前锁定；相同参考的不同策略在 `tasks.tsv` 各有逻辑记录，`manifest.tsv`、`runs.tsv` 每个实际方向仅一条。`attempts.tsv` 保留所有尝试。续跑使用相同目录、参数、输入和版本；已提交任务需重新核对摘要、方向、块数、CIGAR 及投影。中断、可重试退出或损坏的结果至多补一次，超时不自动重试。

`pairs.tsv` 覆盖每个策略的所有无序叶对。`per_tree.tsv`、`summary.tsv` 分别给出逐树指标和对照减自动的配对结果；随机对照先在树内平均三个 MAE。`verification.json` 记录任务数、JC 不完整的星形数和表格摘要。无有效距离时保留 F1 分母，不报告缩小分母后的 MAE。开发结果不替代独立盲测。

`bench_indel.py` 仅读已完成的开发档案，在自动参考下检查前 200 个合规窗口，输出前后路径、坐标和跳过原因。`summary.tsv` 中 `insufficient` 表示样本不足，`stop` 表示满足本轮早停条件。这里的错配是 CIGAR `X`，不是同源真值错误；不改写引擎或比对输出。

### 参考策略树评分与独立复算（v1.4）

树面板现在实际运行 canonical 15-mer 自动参考与固定 `sp00`，另可保存诊断参考；逐对星形表核验全部叶对分母并记录 `T/P/W`、`tp/pred/truth`。报告从整棵树汇总，跨树高推断按种子聚类并使用固定减自动（正值为自动参考 MAE 改善）。对已有树面板可单独重建报告并独立复核逐对评分：

```bash
python -B bench_report.py bench_runs/v13_suite_test/my_tree_run
python -B bench_report.py --verify-legacy-star \
  bench_runs/v14_medoid_posthoc_20261218/results \
  --out bench_runs/v13_suite_test/legacy_recomputed.tsv
```

第二条不重跑比对；会验证归档的 30 棵树、固定/自动两种方法各 190 对、逐树指标以及历史逐层与跨种子 bootstrap 汇总，并输出 `legacy_recomputed.tsv` 和 `_summary.tsv`。

### v2 盲测冻结、隔离执行与独立复核（v1.4）

`panel_v14.json` 定义 v1.4 版本化面板设计（种子、随机参考表、变换、MAFFT、资源策略、统计参数和预登记判定阈值）。`bench_validation.py` 的 v2 分支支持设计冻结、哈希与环境校验、不创建目录的 `--dry-run` 预检，以及经 `bench_frozen_v2.py` 提供的跨树 4 槽调度（WGA + MAFFT 长任务优先）、真值分目录与 `spawn` 选点隔离、揭盲前锁定 `blind_manifest.json`、故障断点续跑与 `decision.tsv` 判定输出：

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -B bench_validation.py freeze --design panel_v14.json \
  --wga bench_runs/v13/wga3_final --jobs 4 --threads 4 \
  --out bench_runs/v13_suite_test/frozen_v2.json
python -B bench_validation.py check bench_runs/v13_suite_test/frozen_v2.json
python -B bench_validation.py run-frozen bench_runs/v13_suite_test/frozen_v2.json \
  --out bench_runs/v14_blind --dry-run
# 正式执行（中断后加 --resume；仅锁定盲测输出不揭盲可加 --skip-unblind）：
python -B bench_validation.py run-frozen bench_runs/v13_suite_test/frozen_v2.json \
  --out bench_runs/v14_blind
# 独立复核（验证 blind_manifest.json 摘要并从 pairs/distances/truth 重算全部逐树与汇总表）：
python -B bench_report.py --verify-frozen bench_runs/v14_blind \
  --out bench_runs/v14_blind/independent_verified.tsv
```

诊断与结构回归扩展入口：

```bash
# A.4 历史 30 选点 / 570 有向完整 CIGAR 回放与冷启动计时；B.4 回归归因；C.1 错配分层；7 份真实叶绿体交错星形计时
python -B bench_diag.py replay-history --out bench_runs/v13_suite_test/diag_replay
python -B bench_diag.py attribution    --out bench_runs/v13_suite_test/diag_attr
python -B bench_diag.py stratify       --out bench_runs/v13_suite_test/diag_strat
python -B bench_diag.py real-star-timing --wga bench_runs/v13/wga3_final --repeats 5 --threads 4 --out bench_runs/v13_suite_test/diag_star_time

# 结构救援四模式（default/move_only/inv_only/both）+ 独立随机种子（82001.. inv50 / 83001.. move200+）
python -B bench_structure.py --bin bench_runs/v13/wga3_final --baseline bench_runs/v13/wga3_final \
  --extra 20 --independent 20 --out bench_runs/v13_suite_test/structure_indep
```

## 常用参数速查

### 细胞器 / 长序列模式（默认）

| 参数 | 默认 | 说明 |
|---|---|---|
| `--linear` / `--circular` | `--linear` | 两侧按线性或环状处理（支持单侧 `--circular-ref` / `--circular-qry`） |
| `--mod INT` | `1` | 9-mer 按键抽样模数（`1`=全保留；速度优先可用 `2`~`3`） |
| `--fpr F` / `-f INT` | `--fpr 5e-3` | 按 `rev(Ref)` 阴性分布自动定 `-f`；显式传 `-f` 则覆盖 `--fpr` |
| `--far-mode STR` | `emp` | 远场 32 bp 3-mer 位图打分：`raw` \| `centered` \| `emp` |
| `--onesided` | 关 | 启用单侧同源峰值保护（`--onesided-alpha` 默认 `1.414`） |
| `--occ-cap INT` / `--occ-mode` | `0` / `stride` | 重复 9-mer 桶限流上限（`0`=不限流）与策略（`stride` \| `drop`） |
| `--match` / `--mismatch` | `3` / `4` | 匹配分与错配罚分（严格亚临界 `B/A=1.33`，长选项不占用 `-A FILE`） |
| `--gap-open` / `--gap-ext` | `18` / `3` | 短空位仿射罚分 $O_1, E_1$（抑制高分化 AT 富集区补偿性虚假 `D+I` 对） |
| `--gap-open2` / `--gap-ext2` | `42` / `1` | 长空位仿射罚分 $O_2, E_2$ |
| `-z` / `--zdrop INT` | `270` | ksw2 风格 `E2` Z-drop 终止阈值 |
| `-w` / `--max-band INT` | `512` | 自适应漂移最大半带宽 |
| `--max-bridge INT` | `1000` | 共线相邻块缺口最大桥接长度（支持纯 `I`/纯 `D`/gapped） |
| `--core-score` / `--core-id` | `60` / `0.55` | 105 bp 核心验证最低得分与最低一致率 |
| `--min-len` / `--min-block-id` | `60` / `0.55` | 最终输出块最短跨度（bp）与最低一致率 |
| `--assign STR` / `--secondary` | `1to1` / 关 | `1to1`（双轴非重叠竞争）或 `all`；`--secondary` 同时输出次级块 |
| `--maf FILE` / `--msa FILE` | — | 输出 UCSC MAF（保插入）或参考骨架投影 FASTA（丢插入） |
| `-S` / `--self-diag INT` | 关 / `500` | 自比对模式与主对角线排除半径 |
| `-t INT` | `min(16,cores)` | 线程数 |

### 短读回贴模式（`--reads LEN`，`K=14, mod=7` 模板隔离）

```bash
./wga3 --reads 150 -f 450 --topk 8 --chunk 8000000 -t 16 \
       --msa qry.on.ref.fa ref.masked.fa reads.fa > out.paf 2> out.log
```

- 沿用 14-mer `%7` 索引、4-bit 打包 ref 与分块流式扫描；`--msa` 为每列 1 字节 A/C/G/T 2-bit 多数票画布（`--gapmask 2`、`--min-id 0.70`）。大核基因组回贴前建议先用 `-S` 自比对 + `maskfa` 屏蔽高拷贝重复。

---

## 辅助工具

| 文件 | 用途 |
|---|---|
| `maskfa.cpp` | 按 PAF 屏蔽重复区间（动态整行读取，支持超长 CIGAR 与 `id:f:` / `id:f=` / 列 10/11 回算） |
| `bench_organelle.py` | v1.1 独立调参集（Family T）、冻结/全新留出集（Family H / H2）、跨尺度校准与传统分区基线对拍脚本 |
| `bench_pairwise.py` | 配对工具速度/坐标评分，含输出退出状态、真实输出回放和可回放路径限制 |
| `bench_events.py` | 保持旧严格分数不变，附加序列等价滑移、缺口拆块断点和主/次块召回指标 |
| `bench_regression.py` | 冻结 quick/real/nightly 回归、规范化映射/CIGAR/歧义差异及单核交错计时 |
| `bench_structure.py` | 移位与短倒位实验开关四模式及独立种子（`--independent`）的正反例、断点精度、回放和目标坐标召回评测 |
| `bench_validation.py` | 整树配对 bootstrap、v1/v2 盲测文件哈希冻结（`--design`）、环境检查与运行资源预算估算 |
| `bench_frozen_v2.py` | v2 盲测跨树 4 槽调度（WGA+MAFFT）、真值隔离选点、`blind_manifest.json` 锁定、断点恢复与预登记判定 |
| `bench_diag.py` | v1.4 诊断工具：A.4 历史 570 方向回放与冷启动计时、B.4 回归归因、C.1 错配分层、真实叶绿体星形交错计时 |
| `panel_v14.json` | v1.4 预登记盲测面板设计（种子 `81001–81010`、随机对照表、资源预算与 §4 判定阈值） |
| `ANALYSIS_v14_BLIND_TREE_20261225.md` | v1.4 独立全长盲测验证报告、一页决策表、边缘例审计与下一轮研发方向 |
| `bench_star.py` | `tree --star-only` 开发集参考选择、方向去重、逐任务续跑与验收 |
| `bench_indel.py` | 开发集局部插缺窗口的固定端点双段仿射评分诊断 |
| `partition_baseline.cpp` | 零依赖 C++20 传统“注释分区→双段仿射 Gotoh 全局比对→拼接”基线工具 |
| `PROGRESS.md` | M0–M5 及 v1.1（R1–R5）分阶段改造与验收进展文档 |
| `mkrnd.cpp` / `mkreads.cpp` / `mkdiploid.py` | 随机序列与定长短读/二倍体测试数据生成 |
| `check_reads.py` / `check_msa_err.py` / `check_het.py` / `uni.py` / `tpack.cpp` | 短读回贴与参考打包校验脚本 |

---

## 已知限制与后续路线

1. **v1 输出形态与插入列语义**：v1 面向**成对细胞器基因组比对**。`--maf` 与 PAF `cg:Z:` 完整保留成对插入列；`--msa` 为参考骨架投影（会丢弃 query 插入列）。如需用于系统发育建树且要求保留全部多样本插入列，请使用 `--maf` 输出并接入 MAF-to-MSA 拼接，或等待 Phase 2。
2. **多样本（≥3）保插入竞争拼接（Phase 2）**：当前 v1 未内置 ≥3 个细胞器基因组的全局多序列保插入拼接（如参考-引导图/MAF 合并）。
3. **孤立超短高度分化元件**：孤立存在的 75 bp 高分化（20%–35%）短 tRNA 若不嵌入较长同源上下文中，因缺乏无错配 9-mer 种子会有物理召回上限（实测孤立 75 bp tRNA 约 65%；嵌入完整叶绿体基因组上下文中时因双侧延伸可覆盖达 98%–100%）。
4. **超大高度重组植物线粒体**：当前默认参数面向叶绿体（120–160 kb）与典型动物线粒体（14–20 kb）；对多拷贝反复重组的超大型被子植物线粒体（>500 kb、多套 >5 kb 同向/反向重复），建议配合 `--assign all` 或 `--secondary` 分析重复介导重排。
5. **输入格式**：仅接受 FASTA（`.gz` 自动通过 `gzip -dc` 解压）。

---

## 许可

与仓库其余部分一致，见 [../LICENSE](../LICENSE)。
