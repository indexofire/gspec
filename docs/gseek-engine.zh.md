# gseek 对齐引擎

gseek 是 gspec 唯一的对齐引擎。所有 BLAST、minimap2 与 reads 模式比对都由
[gseek](https://github.com/indexofire/gseek) 规划和解析；它是必需的运行时依赖
（`gseek>=0.10.6`），随 `pip install gspec` 自动安装。`GSPEC_ENGINE` 开关以及原有的
legacy/shadow 双路径均已移除；设置 `GSPEC_ENGINE` 不再选择任何实现。

外部二进制 —— BLAST+（`blastn`、`blastx`、`makeblastdb`、`blastdbcmd`）、`minimap2`
和 `mash` —— 仍然必须在 `PATH` 上：gseek 为 gspec 规划并调用它们。数据库构建、typing、
格式、MCP 与 CLI/输出契约仍由 gspec 自己实现。

## 哪些路径经过 gseek

| 路径 | gseek 调用 |
| --- | --- |
| contig 筛查 BLAST | `gseek.align(backend="blast")` |
| 蛋白筛查 | `gseek.align(backend="blast", task="blastx-fast")` |
| reads 筛查 | 优先流式 `gseek.iter_align(backend="minimap2")`，否则 `gseek.align` |
| reads 筛查，短读段比对器（`GSPEC_READS_ALIGNER`） | `gseek.align(backend="bwa-mem2"\|"bowtie2")` |
| cluster 筛查 | `gseek` minimap2，`preset="asm20"`、`cs=True` |
| `--jobs > 1` 的多文件 FASTA 筛查 | 每个基因组在 worker 进程中一次 `gseek.align_many` |

基因 BLAST 时，gspec 把面板在 `screen.json` 中要求的搜索参数交给 gseek：

- `blast_task`（`blastn`、`megablast`、`dc-megablast`）与设置时的 `blast_word_size`；
- `min_identity` 来自 `--minid`，`dust=False`、`evalue=1e-20`、`max_target_seqs=10000`；
- 只在覆盖度模型为 `best_hsp` 时加 `culling_limit=1`（`coverage="union"` 需要断裂位点的
  每个块，不能 culling）；
- 蛋白数据库使用 `task="blastx-fast"`、`seg=False`，并省略 `min_identity`（保持 abricate
  兼容行为，打印 `--minid is not applied to protein databases`）。

桥接层每个进程复用一个 `ToolResolver`/`Executor`/`IndexStore` 会话，并按文件内容缓存
target 的 InputRef。当安装的 gseek 提供外部 BLAST 数据库钩子且数据库已有 BLAST 索引
前缀时，gspec 让 gseek 直接使用该索引，而不是再建一份。

坐标与记录映射保留 gspec 的边界模型：gseek 的 0-based 半开区间记录映射成 1-based
闭区间 `BlastRow`（链方向与蛋白 `sstrand=N/A` 约定），以及含 `NM`、`cs` 标签的 PAF 记录。
VFDB 的重复 target ID 会保留。CARD 中超过 255 字符的 target 名使用直接 FASTA target
（`index="none"`），因为 minimap2 的 `.mmi` 索引会把这类名字替换成数字序号。gseek 返回
确定性排序的记录；gspec 的折叠阶段再排序/聚合最终报告。

cluster minimap2 的 target 由 gseek 在其内容寻址缓存中建索引（默认 `~/.cache/gseek`，
`GSEEK_CACHE_DIR` 可改位置）。数据库目录中不再写入 `.mmi`。

## reads 模式的短读段比对器 {#short-read-aligners}

reads 模式默认经 gseek 用 minimap2 比对。`GSPEC_READS_ALIGNER` 可改选短读段比对器：

```bash
GSPEC_READS_ALIGNER=minimap2   # 默认
GSPEC_READS_ALIGNER=bwa-mem2   # gseek SAM 后端
GSPEC_READS_ALIGNER=bowtie2    # gseek SAM 后端
```

`bwa-mem2` 与 `bowtie2` 使用各自默认参数并忽略 `--read-type`；非法值抛出类型化的
`INVALID_READS_ALIGNER`。两者都通过 gseek 比对 primary 记录，并把 SAM 行映射到 gspec 的
PAF 边界模型（`nmatch = alen - NM`），因此聚合、`gspec.reads/2` 的 identity/MAPQ 过滤与输出
契约都和 minimap2 共用。SAM 比对器会去掉 mate 的 `/1`、`/2` 后缀，所以 `reads_mapped`
统计读段名（双端输入即配对数），与 minimap2 在 Illumina 1.8 表头上的行为一致。cluster
筛查始终使用 minimap2 的 `asm20` preset 和 `cs` 走查。

## 安装

```bash
pip install gspec
```

`gseek>=0.10.6` 是必需依赖；`pip install "gspec[gseek]"` 仍作为兼容别名接受。pixi 的
`default` 环境与 conda recipe 也包含 gseek。安装损坏而缺少 gseek 时，比对启动会抛类型化
`MISSING_DEPENDENCY`。

## 诊断

`--debug` 向 stderr 回显原生归一化步骤以及一行 gseek 参数摘要（例如
`gspec: gseek blast: db=tinyamr dbtype=nucl task=blastn culling_limit=1 min_identity=80.0 dust=False`，
或 `gspec: gseek minimap2: preset=sr cs=on paired=False reads=...`）。它不改变 stdout。

## 性能与缓存

首次 gseek 调用会在其内容寻址缓存中建立所需的 BLAST/minimap2 索引，后续调用复用。
索引 key 包含 target 内容、语义参数、adapter 版本和工具版本；删除缓存是安全的。reads 与
cluster minimap2 在有 `iter_align` 时流式产出 PAF 记录。`--jobs > 1` 且多个输入均为
FASTA 时，`gseek.align_many` 每个 worker 进程处理一个基因组，并按输入顺序流式输出报告。

## 验证

单元测试覆盖 gseek 参数映射、坐标/链方向转换、PAF/NM/cs 标签、分派、会话/缓存复用，以及
类型化的依赖/输入错误。CLI 集成测试与 `tests/test_short_reads_integration.py` 端到端覆盖
BLAST、minimap2 和短读段比对器。
