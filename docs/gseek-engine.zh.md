# gseek 引擎（可选）

gspec 可以把对齐子进程切到 [gseek](https://github.com/indexofire/gseek)，但原有
子进程实现仍是默认值，并且始终可用。

## 开关

```bash
GSPEC_ENGINE=legacy   # 默认：原有 blastn/blastx/minimap2 调用
GSPEC_ENGINE=gseek    # 由 gseek 规划并解析同样的对齐
GSPEC_ENGINE=shadow   # 两套都跑，记录粗粒度差异，返回 legacy
```

`GSPEC_ENGINE` 每次调用时读取。非法值会在任何对齐启动前报错。`shadow` 是验证
模式，不是第三条生产路径：它始终返回 legacy 结果。

## 影响范围

| 路径 | legacy | gseek |
| --- | --- | --- |
| contig 筛查 BLAST | `blastn`/`blastx` + 表格解析 | `gseek.align(backend="blast")` |
| 蛋白筛查 | `blastx -task blastx-fast` | `gseek.align(backend="blast", task="blastx-fast")` |
| reads 筛查 | 流式 `minimap2` PAF | `gseek.align(backend="minimap2")` |
| reads 筛查，短读段比对器（`GSPEC_READS_ALIGNER`） | —（没有 legacy 配方） | `gseek.align(backend="bwa-mem2")` / `"bowtie2"` |
| cluster 筛查 | `minimap2 -x asm20 --cs` | `gseek.align(backend="minimap2", preset="asm20", cs=True)` |

基因 BLAST 方面，桥接层把面板要求的搜索原样交给 gseek：`screen.json` 里的 `blast_task` 与
`blast_word_size`（`megablast`、`dc-megablast`），以及只在覆盖度模型为 `best_hsp` 时才加的
`-culling_limit 1`——与 legacy 命令行同一条 culling 策略，所以 `coverage: union` 的面板
（sen_sero）在 gseek 下同样不做 culling，两个引擎返回相同的行（在 sen_sero 的 12 基因组
检查集上表逐字节一致）。2026-12 之前，逐文件桥接拒绝非 `blastn` 任务，批处理桥接则静默地用
`blastn` 并 culling，丢掉等位基因级别的证据和断裂位点的每一个块。

gseek 模式保留 gspec 的阈值、坐标约定和输出契约，只改变命令规划与行解析。
gseek 模式下 minimap2 PAF 由 gseek API 按 lane 物化，legacy 路径则是流式的。
gseek 返回确定性的排序视图，因此原始 PAF 行序可能与 minimap2 不同；gspec 的
reads/cluster 消费者会聚合/排序，最终报告不变。bridge 还保留两个消费者兼容
处理：VFDB 的重复 subject ID 由 gseek 全量保留；CARD 中超 255 字符的 target
名改用直接 FASTA target（`index="none"`），因为 minimap2 的 `.mmi` 索引会把
这类名称替换成数字序号。

## reads 模式的短读段比对器 {#short-read-aligners}

reads 模式默认用 minimap2 比对。`GSPEC_READS_ALIGNER` 可以改选短读段比对器：

```bash
GSPEC_READS_ALIGNER=minimap2   # 默认：与其他路径一样遵循 GSPEC_ENGINE
GSPEC_READS_ALIGNER=bwa-mem2   # 仅 gseek 后端
GSPEC_READS_ALIGNER=bowtie2    # 仅 gseek 后端
```

`bwa-mem2` 与 `bowtie2` 在 gspec 中只作为 gseek 后端存在：没有可切换的 legacy 子进程
配方，因此要求 `GSPEC_ENGINE=gseek`（在默认的 `legacy` 下抛出说明原因的类型化
`MISSING_DEPENDENCY`），非法值抛出 `INVALID_READS_ALIGNER`。gseek 只为数据库构建一次
索引，并从内容寻址缓存复用；两个比对器使用各自的默认参数（`--read-type` 是 minimap2
的预设，会被忽略），且只产生 primary 比对。

它们的 SAM 行被映射到 gspec 的 PAF 边界模型（`nmatch = alen - NM`），因此聚合、
gspec.reads/2 的 identity 过滤与输出契约都和 minimap2 走同一套代码。有一处报告上的
差异：SAM 比对器会去掉 mate 的 `/1`、`/2` 后缀，所以 `reads_mapped` 统计的是读段
*名字*——双端输入即配对数——这与 minimap2 在 Illumina 1.8 表头上的行为一致。cluster
引擎消费 minimap2 的 `cs` 走查，始终使用 minimap2。

## 安装

gspec 要求 Python >= 3.12，所有支持的环境都包含 gseek：

```bash
pip install "gspec[gseek]"
```

pixi 的 `default` 环境（启用 `py312` feature）使用 Python 3.12，并包含 `gseek>=0.10.6`。
没有 gseek 时，`GSPEC_ENGINE=gseek` 会抛类型化的 `MISSING_DEPENDENCY` 错误；
`legacy` 和所有现有命令不受影响。

## 为什么保留 legacy

切换本身使用 `gseek.compat.Engine`，与其他消费者共享 legacy/gseek/shadow
选择与回退逻辑；gspec 只保留自己的 legacy 实现、gseek 调用和结果语义。

这是有意的双路径设计：

- `legacy` 是所有安装的默认值；
- 每条已迁移路径都保留原实现，仍可正常使用；
- `shadow` 同时跑两套，记录粗粒度差异，并返回 legacy 结果；
- legacy 是 parity 基准，也是 gseek 不可用时的回退；
- 数据库构建、typing、格式、MCP 与 CLI 行为 **不** 经过 gseek。

## 性能特征

两套引擎优化的环节不同，所以哪个更快取决于数据库类型：

- **基因 BLAST（contig 模式）。** legacy 直接用数据库已有的 BLAST 索引逐文件调用
  `blastn`/`blastx`。gseek 在 `~/.cache/gseek` 下维护自己的内容寻址 BLAST 索引，并且
  每个查询仍要做规划/解析。gseek >= 0.10.2 只探测当前任务需要的工具版本；bridge 还会
  按进程复用同一个 `ToolResolver`/`Executor`/`IndexStore`（`PATH` 或 `GSEEK_*` 变化会
  重建会话），因此两层都不会逐文件重复探测所有 BLAST 二进制。如果安装的 gseek 暴露
  预计算 refs/外部 DB 钩子，bridge 只哈希一次 target，并让 gseek 直接用 gspec 现有的
  BLAST DB；较旧版本仍使用自己的索引。如果 gseek 还暴露 `align_many` 且所有输入都是
  FASTA，gspec 对每个基因组调用一次 `align_many`（`CHUNK_GENOMES`），在 `--jobs` 的
  worker 进程里完成折叠和全基因组注释；在带新 batch 选项的 gseek 上，gspec 还会跳过
  query 输入哈希和 gseek 的 canonical 排序，因为它自己会折叠并排序 hits。否则仍逐文件
  执行。在 48 个 `sen_sero` 基因组（megablast、allele sketch、mash）上实测，`--jobs 6`：
  legacy 11.1 s，gseek 11.3 s，表逐字节相同。过去拉开两个引擎差距的不是比对器——两者
  跑的是同一个 BLAST——而是折叠和 gseek 的记录对象构建（每基因组约 0.15 s 的 Python）
  在线程池的 GIL 上串行，以及批处理路径在整个批次比对完后在主线程里逐基因组做注释。
  16 个基因组一块的分块会让一个 worker 的折叠无法与下一个 worker 的 BLAST 等待重叠：
  线程池 `-j 3` 下 35.7 s，对每基因组一次调用的 30.9 s。
- **reads 与 cluster minimap2。** 有 `iter_align` 时，gseek bridge 直接流式产出 PAF
  记录给 gspec 的 breadth/cluster 计算，不再先由 `gseek.align` materialize。
- **基因簇 minimap2（assembly 模式）。** cluster 构建（以及 `db setup`）会写出
  `<db>/sequences.asm20.mmi`；legacy 在索引新鲜时直接使用它，不再为每个文件重建 locus
  FASTA 索引。gseek 则在 `~/.cache/gseek` 维护自己的内容寻址 `.mmi`，所以两条路径都能
  跨文件复用索引；gseek 每次调用仍有规划开销。没有预建索引时，legacy 回退到 FASTA
  target，并逐文件在内存中重建。在有新鲜索引的数据库上，legacy 可以与 gseek 持平甚至
  更快；没有索引时，多文件运行通常 gseek 更快。
- **缓存冷热。** gseek 第一次运行要建索引，后续运行复用缓存。索引 key 包含 target
  内容、语义参数、adapter 版本和工具版本；`GSEEK_CACHE_DIR` 可以改变缓存位置，诊断
  陈旧索引时可以直接删除。
- **`--jobs`。** 每个 worker 有自己的 aligner 进程，但 gseek 会话和索引缓存是共享的。
  比较两种引擎时请使用热缓存，并保持相同的 `--threads`/`--jobs`。

## 验证

bridge 单测覆盖 `GSPEC_ENGINE`、坐标/链方向映射、蛋白任务选择、PAF/NM/cs
标签、分派和 shadow 回退。真实 parity 测试会构建小型核酸/蛋白 BLAST 数据库
和 minimap2 target，逐行比较 legacy 与 gseek；缺少 gseek 或外部二进制时 skip。
短读段比对器用平铺的 `tetx` 读段与 minimap2 做同样的对照
（`tests/test_short_reads_integration.py`）。
