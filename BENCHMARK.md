# wga-co 评测 v1.2

从 `wga-co/` 运行。实验设计见 [benchmark_plan_v1_2.md](benchmark_plan_v1_2.md)，本机实测和未测范围见 [PROGRESS.md](PROGRESS.md)。每次使用新的输出目录，重建报告可以复用原目录。

## 环境

本机使用 `mga-co`，包含 Python、NumPy、Biopython、NetworkX 和 MAFFT。另需 GNU time、curl、Git 和 C++20 编译器。上游工具放在独立路径，防止两个 `wga3` 混用。

```bash
conda activate mga-co
g++ -O2 -std=c++20 -pthread wga3.cpp -o wga3
g++ -O2 -std=c++20 partition_baseline.cpp -o partition_baseline
./wga3 --selftest
python -m unittest test_bench
git clone --filter=blob:none --no-checkout https://github.com/chaoszhang/standalone.git bench_runs/upstream
git -C bench_runs/upstream sparse-checkout set wga/cp
git -C bench_runs/upstream checkout --detach cabb1e1b47b67f50ebfafdaf5293920d51bf5a6b
CP="$PWD/bench_runs/upstream/wga/cp"
g++ -O2 -std=c++20 -pthread "$CP/wga_cp.cpp" -o "$CP/wga_cp"
g++ -O2 -std=c++20 -pthread "$CP/wga3.cpp" -o "$CP/wga3"
```

## P0 回归

```bash
python bench_organelle.py --skip-tuning --strict-out bench_runs/held
python bench_report.py bench_runs/held
```

保留旧分数。`held.tsv` 记录所有阳性、阴性和摘要。`strict.tsv` 对同一份输出给出原口径与严格口径，`events.tsv` 逐事件记录真值及匹配坐标。I/D 事件必须满足双方记录名、链向、类型和长度相同。最大化匹配数后最小化双轴最大误差之和。严格 gap 列要求缺口锚点和消耗碱基都相同。锚点按正链 0 起点计，线性末端保留序列长度。精确口径会惩罚重复区等价滑移。

## P1 真实叶绿体

```bash
python bench_suite.py real --cp "$CP" --threads 1 --jobs 4 --timeout 600 --out bench_runs/real1
python bench_suite.py native --cp "$CP" --threads 4 --out bench_runs/native1
python bench_report.py --merge-real bench_runs/real1
```

`real` 首次从 NCBI 获取七个版本化记录，检查 FASTA、GenBank 与 SHA-256，默认缓存在 `bench_runs/data`。`--quick` 使用前三个样本作比较。`ir.tsv` 记录两个起点和长度，保留第一份 IR，删除后一份 `[b,b+n)`。其余碱基起点和方向保持原样，单 IR 坐标 `i>=b` 时加回 `n`。上游两引擎使用 `-f 400`，`upstream.tsv` 只给出参考跨度并集。`native` 独立执行上游默认和 `--no-prep` 流程，包含选骨架开销。

`reference.tsv`、`distances.tsv` 和 `leave_one_out.tsv` 按参考报告投影与独立 MAFFT 的一致性。逐一移除分析在两个已比对矩阵中同时删去一个非参考样本，重新建树。`genes.tsv` 按同名唯一基因及外显子坐标统计，缺失或多拷贝单列。对称 IR 的 `mirror_allowed_f1` 仅作为逐碱基诊断，主指标为 `strict_f1`。

出现超时会返回非零状态。`--retry-from` 只选取指定目录 `runs.tsv` 中超时的本地比较，`--only` 可进一步限定任务 ID。下面将单次时限从默认的 600 秒放宽到 3,600 秒。若仍有超时，下次将 `--retry-from` 指向这次的输出目录，并使用新的 `--out` 目录。

```bash
python bench_suite.py real --cp "$CP" --threads 1 --jobs 2 --retry-from bench_runs/real1 --timeout 3600 --out bench_runs/real2
python bench_report.py --merge-real bench_runs/real1 bench_runs/real2
```

合并时将首轮目录放在最前，随后按时间顺序列出所有重试目录。工具核验数据清单、IR 和本地引擎摘要，在 `attempts.tsv` 中保留每次尝试，每项只采用首个有效输出。`ir_effects.tsv` 的 `path_change` 为双 IR 回贴后遮掉后一份 IR 与单 IR 输入之间的 JC 差，`repeat_weight` 为同一次双 IR 回贴中保留两份与保留一份的 JC 差。缺失值保留为 NA。

## P1b 公平单任务对比

固定比较对象为本项目 `wga3` 与上游固定提交 `cabb1e1b47b67f50ebfafdaf5293920d51bf5a6b` 的 `wga_cp`、`wga3`。要求上游 checkout 与二进制均存在；脚本会校验提交、记录源码和二进制 SHA-256。三个工具均使用 1 线程，串行运行并绑到同一个可用 CPU 核；每个输入/工具先预热一次，再交错执行 3 次，报告中位数。默认每次任务限时 3,600 秒。输入在计时前生成并固定，命令、状态、墙钟、CPU、峰值 RSS 和输入摘要归档。

速度分成两组。合成组包含 153 kb 叶绿体样式低/中/高分化与 16 kb、82% AT 线粒体样式输入。真实组使用 P1 冻结的三个单 IR accession 对，只报告速度和参考跨度，不把无真值的真实数据冒充准确率结果。本地采用 v1.2 线性模式内建默认值；上游使用其评测脚本约定 `-f 400`。算法阈值定义不同，结果比较的是各工具此配置下的端到端工作表现，不声称打分参数等价。

准确率使用固定随机种子、零 indel 的合成序列，真值精确到 `(ref_pos, strand, query_pos)`，包含连续反向片段。报告精确坐标映射 Precision、Recall、F1。上游只输出块坐标，不含逐列 CIGAR，所以该组输入特意不含 indel；无法从上游结果公平地评分 gap 列或 indel 事件。真实数据的覆盖率也仅作辅助指标。原始运行及每次结果见 `bench_runs/fair_pairwise_20261213d/`。参数仅匹配线程/资源与上游既有 `-f 400` 评测配置，不同算法的筛选分数无等价映射；准确率反映各自配置整体表现。

```bash
python bench_pairwise.py --out bench_runs/fair_pairwise_YYYYMMDD --repeats 3 --timeout 3600
```

## P2 模拟树

```bash
python bench_suite.py compat --cp "$CP" --threads 4 --seeds 20261210 --out bench_runs/upstream_sim
python bench_suite.py tree --quick --seeds 21001 --threads 1 --jobs 4 --out bench_runs/dev1
python bench_suite.py tree --heights .02 .05 .10 --seeds {31001..31010} --threads 1 --jobs 4 --out bench_runs/test1
```

最后一条是完整盲测，使用 Bash 展开种子，计算量很大。`compat` 调用上游 `sim_cp.py` 和 `cp_tree.py`，低、高、旋转三组只用于兼容性检查。`tree` 使用本地 Yule 模拟器，默认 20 叶。`--quick` 将祖先长度缩至 1/16，保留每叶 10 段低复杂度序列，`--no-repeats` 可关闭这些额外片段。本地 indel 长度采几何分布，概率 0.35，上限 50，和上游生成器有差别。每叶变换使用独立于演化的随机流，固定首叶，其他叶分别旋转、反向或两者组合。

各树目录保存 `truth.nwk`、`history.tsv`、`sites.npz`、叶端序列及可建树的方法输出。正 ID 从 1 开始，负号表示镜像 IR，`labels[abs(id)-1]` 标明区域。`history.tsv` 记录事件发生时的偏移与位点 ID。`lost.tsv` 计至少两叶共有且参考缺失的位点。`effects.tsv` 分离以下矩阵的差异。

| 矩阵 | 构造 |
|---|---|
| T | 沿树继承的同源 ID 构成的完整真值列 |
| P | 仅保留参考存在碱基的真值列 |
| D | 每个无序对直接比对，按叶名固定方向 |
| W | 每个样本分别投影到同一参考后堆叠 |
| single | 真值去掉镜像 IR，线性输入，单独比较 MAFFT 和本地投影 |

每对仅取双方均为 A/C/G/T 的列，记录有效列数、p 距离、JC 距离和真实树上路径长度。无有效列或 p 达到 0.75 时 JC 为 NA，不对缺失矩阵填零建树。报告以树为单位重采样 2,000 次，单棵树无区间。距离差和归一化无根 RF 分别解释。树高、位置及分化率均为模拟参数。

## P3 压力与资源

```bash
python bench_suite.py stress --threads 1 --jobs 4 --seeds {21001..21005} --out bench_runs/grid1
python bench_suite.py refine --threads 1 --jobs 6 --seeds {42001..42020} --out bench_runs/fine1
python bench_report.py --rescore-stress bench_runs/grid1
python bench_suite.py scale --quick --threads 4 --out bench_runs/small1
python bench_suite.py scale --threads 24 --repeats 5 --out bench_runs/full1
python bench_suite.py batch --threads 4 --quick --out bench_runs/batch1
```

`stress` 全量额外加入 30 个种子的独立阴性。`cases.tsv` 给出重复均值、区间、严格事件 F1 和召回。`seed9` 是元件内同源坐标上完全相同的 9-mer 数。长缺口测试用右侧同源区衡量侧翼召回，事件按一个等长、同链、双轴误差至多 10 bp 的 I/D 计。`worst.tsv` 列出最长的十个连续误配或漏配区间。重评分重新生成并核对输入后读取原始 PAF，不重跑比对。

`scale` 串行交错运行每个配置，预热一次，默认计时五次，快速模式两次。`--sizes` 单位 bp。高重复组每 2,000 bp 的前 200 bp 取自同一模板。线程表在可用核数和 `--threads` 内截取，另用最大线程数测 `--mod` 和 `--occ-cap 4`。`pairs_hour` 是串行中位耗时换算的理论值。并发压力下的数据只作诊断。

`refine` 加密扫描 70% AT 下 35% 至 45% 替换率及无关侧翼中的 75 至 150 bp 短元件。第三位偏倚将 80% 的替换优先放到第三位，直到该类位置用尽。此试验模拟相位偏倚，未建模真实密码子选择。

`batch` 将 `--threads` 作为工具的总线程预算，改变并发数和单任务线程。完整模式默认 `--counts 5 10 20 50`，使用同一随机祖先独立替换生成的组装。按平均 p 距离最小选择骨架，固定骨架、全对全选骨架和回贴分开计时。`batch.tsv` 的墙钟含读写、校验与评分，`backbones.tsv` 的自动模式含选骨架和重新回贴。此工作流与上游原生流程采用不同选点规则。

## 归档与失败

`bench_suite.py` 将参数、软件摘要、命令行、输入摘要、原始标准流和每次资源记录写入 `config.json`、`manifest.tsv`、`logs/` 和 `runs.tsv`。`--jobs` 控制并发数，`--threads` 控制工具线程，`--timeout` 以秒计，MAFFT 和上游原生流程单独限时两小时。资源口径为 GNU time 的 CPU 秒和最大 RSS，单位 KiB，未加总并行子进程内存。下载、生成、评分时间单列在比对之外。

进程成功后若校验失败，另记 `errors.tsv` 并令整次评测返回非零。`no_hits` 为合法结果，在阳性压力样例计入漏检。超时不参与成功样本分数，需同时报告任务总数和失败率。`python bench_report.py 目录` 可重建报告。本轮原始输出在本机 `bench_runs/` 下，默认不纳入 Git。
