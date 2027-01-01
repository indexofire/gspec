# contig 筛查

`gspec screen` 用 BLAST 把 contig 文件比对到基因数据库并报告哪些基因存在。默认
contig TSV 保持 15 列 abricate 表格形状，同时带有 gspec 自己的行为（保留完整 product
标点、蛋白库强制执行 `--minid`、数据库边车，以及复杂数据库输出）。JSON 和 Markdown
是一等替代格式（见 [./outputs.md](./outputs.md)）；需要严格旧版逐字节兼容时用
`--compat abricate`（见下文）。

stdout 默认是 15 列 TSV；使用 `--output PATH` 时文件名后缀选择格式（`.tsv`/`.csv`/`.md`），
`.json` 或不可识别后缀写 JSON。显式 `--format` 始终优先。数据库的搭建见
[./databases.md](./databases.md)；完整的上手演练在 [./quickstart.md](./quickstart.md)。

## 选项

转写自 `gspec screen --help`（gspec 0.13.0）。标记为 *reads 模式* 的参数只在传入
`--r1`/`--r2` 时生效，记录在 [./reads.md](./reads.md)。

每个选项都接受 **短** 列给出的单横线短形式（例如 `--db` 的 `-d`）；长形式仍是规范写法，
布尔否定形式（如 `--no-merge-fragments`）保持只有长形式。`--db` 还单独带一个词风格的
短别名：`-db ncbi`（需空格分隔；连写 `-dbncbi` 仍会绑定到 `-d` 加值）。位置参数若是一个
已知数据库名但在磁盘上不存在，将以指明 `--db` 的用法错误被拒绝。

| 参数 | 短 | 类型 | 默认值 | 说明 |
|---|---|---|---|---|
| `FILE...` | — | 路径 | 必填* | 要筛查的 contig 输入文件。全 FASTQ 的通配符进入 reads 模式并按文件名自动配对样本（见 [./reads.md](./reads.md)）。 |
| `--db` | `-d`, `-db` | str | 必填 | 用于筛查的数据库（数据目录的子目录）。没有默认数据库；指名内置数据库会在首次使用时自动物化它（非 `--quiet` 时 stderr 有提示），其他名字必须已经 fetch/build 好（`gspec db list`）。 |
| `--datadir` | `-D` | path | `$GSPEC_DATADIR`，然后 `$XDG_DATA_HOME/gspec/db`，最后 `~/.local/share/gspec/db` | 数据库目录。 |
| `--minid` | `-i` | float | `80.0` | 最小一致性百分比，`0 < x <= 100`。在 BLAST 内部通过 `-perc_identity` 强制执行。 |
| `--mincov` | `-c` | float | `80.0` | 最小覆盖度百分比，`0 <= x <= 100`。对未取整的浮点值做后置过滤。 |
| `--threads` | `-t` | int | `1` | 比对工作线程数（BLAST `-num_threads` / minimap2 `-t`）。 |
| `--jobs` | `-j` | int | `1` | 并发筛查 N 个输入文件（基因 contig、基因簇 assembly 或通配符 reads 样本）。输出顺序始终是输入顺序。 |
| `--merge-fragments` | `-m` | 开关 | 关闭 | 合并被 contig 边界拆开的基因片段（gspec 扩展；见下文）。 |
| `--compat` | `-P` | `abricate` | 关闭 | 仅基因库 contig 筛查：恢复冻结的 abricate 15 列输出/怪癖（忽略 gspec 边车/扩展；仅 tsv/csv；见下文）。 |
| `--fofn` | `-F` | path | 无 | 文件名列表文件；取代位置参数 FILE。 |
| `--quiet` | `-q` | 开关 | 关闭 | 静默 stderr 诊断。 |
| `--noheader` | `-n` | 开关 | 关闭 | 不输出 `#FILE ...` 表头行。 |
| `--nopath` | `-p` | 开关 | 关闭 | FILE 列只保留文件名。 |
| `--debug` | `-v` | 开关 | 关闭 | 详细的 stderr 诊断；回显原生归一化步骤与 gseek BLAST 参数。 |
| `--format` | `-f` | tsv\|csv\|json\|md | stdout 默认 tsv，`--output` 按后缀 | 输出格式；显式选择始终优先。否则 stdout/终端默认 tsv（reads 模式每完成一个文件或样本就流出对应的表格行/分块）；`--output` 时按后缀选择 `.tsv`/`.csv`/`.md`（不可识别后缀默认 json，单一文档）；md 是 Markdown 报告。 |
| `--output` | `-o` | path | stdout | 把报告写入 PATH 而不是 stdout（截断已存在的文件）；未指定 `--format` 时后缀选择 `.tsv`/`.csv`/`.md`，不可识别后缀默认 json。流式格式逐文件刷新；此时 stdout 不输出任何数据。 |
| `--aligner` | `-a` | blastn\|minimap2 | 按输入决定 | 比对引擎（默认：contig 文件用 blastn，`--r1`/`--r2` reads 用 minimap2）。`--aligner minimap2` 把位置参数给出的 FASTA 装配体送进 minimap2 引擎（要求 FASTA 内容；见 [./reads.md](./reads.md)）。 |
| `--r1` | `-1` | str | 无 | *reads 模式。* reads 或 assembly FASTA 文件，逗号分隔，每条 lane 一个。 |
| `--r2` | `-2` | str | 无 | *reads 模式。* 逗号分隔的 mate FASTQ 文件；数量必须与 `--r1` 一致。 |
| `--read-type` | `-x` | sr\|map-ont\|map-hifi | FASTQ 用 `sr`，FASTA 用 `map-ont` | *reads 模式。* minimap2 预设；省略时按检测到的输入解析。 |
| `--min-breadth` | `-b` | float | `90.0` | *reads 模式。* 判定存在的最小广度百分比。 |
| `--min-identity` | `-I` | float | `0.0` | *reads 模式。* 每条比对的最小一致性百分比，`0 <= x <= 100`；`0` = 关闭。任何非零值都会输出 `gspec.reads/2`（见 [./outputs.md](./outputs.md)）。 |
| `--min-mapq` | `-M` | int | `0` | *reads 模式。* 每条比对的最小 MAPQ；`0` = 关闭。任何非零值都会输出 `gspec.reads/2`。 |
| `--min-depth` | `-e` | float | `0.0` | *reads 模式。* 判定存在的最小平均深度；`0` = 关闭。 |
| `--min-relative-depth` | `-R` | float | `0.0` | *reads 模式。* 基因:对照基因平均深度比的最小值（`0 <= x <= 1`）；`0` = 关闭。 |
| `--relative-to` | `-r` | str | `lpxA` | *reads 模式。* `--min-relative-depth` 的对照基因。 |
| `--min-gene-cov` | `-g` | float | `90.0` | *仅基因簇数据库。* 基因判定为 `present` 的最小覆盖度百分比。 |
| `--min-gene-id` | `-G` | float | `90.0` | *仅基因簇数据库。* 基因判定为 `present` 的最小一致性百分比。 |
| `--min-cluster-cov` | `-C` | float | `96.0` | *仅基因簇数据库。* 最佳位点判定的最小位点覆盖度百分比。 |

\* 位置参数 FILE 或 `--fofn`，或经 `--r1` 进入 reads 模式。位置文件与 `--r1`/`--r2`
互斥。

数据库可以携带 `screen.json`（`gspec.screen/1`）声明自己的 reads/contigs 默认值。
优先级是 **CLI 显式参数 > `screen.json` > 全局 CLI 默认值**；未显式传入的选项由数据库
边车补齐。见 [databases.zh.md](./databases.zh.md#screenjson)。

`gspec.screen/2` 的 `contigs` 键还配置比对证据模型与搜索本身（`coverage`、`dedup`、
`min_aligned_len`，键表见 [screen.md](./screen.md)）。其中 `blast_task`（默认 `blastn`）与
`blast_word_size` 直接选择 BLAST 搜索：`megablast` 单线程下快约五倍（4.8 Mb 基因组
0.45 s 对 2.5 s），但返回的比对形态不同——交叉反应只报保守核心、identity 99–100%，而不是
延伸过错配后的约 95%，后续所有阈值读到的数字都会变。只有在有分型语料支撑时才为某个面板
切换，并且即使血清型判定不变，**screen 表本身也会变**。

并集是把一条参考的比对块加起来，所以每条比对块先得属于它将被加进去的那个基因。对于
类型文档同时声明了两个鞭毛相（`h1`、`h2`）的面板，这一步是**在求任何和之前、按一段一段
DNA 判定**的。每条鞭毛参考都会在保守末端匹配*两个*鞭毛基因，否则一条参考的并集会把一段
`fliC` 和一段 `fljB` 拼成一条 100 % 覆盖的命中——而在冻结的表里，交叉反应与被组装打断的
基因看上去是一样的。筛查阶段还知道每个比对块在哪里，于是按基因组片段（同一条 contig 上
相互重叠的比对块，不论出自哪些参考）来处理：

- 每个相在该片段上的最佳参考是**解释该片段最多**的那一条：先看比对上的碱基数，再看
  identity；
- 片段属于解释得较多的那个相。两者解释得一样多时（只由保守末端构成的片段），两个匹配
  相差 3 个及以上错配则由 identity 决定，其次看哪个相拥有只出现在该相的抗原，再看任意
  1 个错配的差异。两个相都分不开的片段不属于任何一方。

另有两条规则是从类型文档的公式表里**读出来**的，不是选出来的。抗原只能**在它出现过的
相里被命名**：SISTR 的 fljB 库里有 46 条参考标着 `l,v`、`l,z13` 或 `l,z28`，没有任何血清型
在第二相带有它们，所以它们完全不参与。以及**每个相只有一个基因**，因此没有基因的相会
得到没人能认领的片段：面板里没有的鞭毛等位（对两个库的匹配差不多），或者两个库都 100 %
匹配的位点。随后每条相位参考只保留落在本相片段上的比对块。在 1,124 株的语料上实测：一条
`i` 参考曾靠两个基因各两段拼出 100 % 覆盖、99.29% 一致性；加上这一步后有 4 株判定变化，
全部变好——两株 fliC 没组装出来的基因组不再报出由 `fljB` 基因撑起来的第一相抗原，另有
两株升为 high 置信度。

`union` 模式下，同一参考序列的两个比对块若重叠超过较短者的三分之一，就视为同一位点的
**两种放置**（旁系同源残基或第二份拷贝），只保留较好的一个：一致性相差超过 5 个百分点取
更一致者，否则取更长者。例外是基因在 **contig 末端被打断**的情形：一条比对块到达所在
contig 的末端（相差不超过 10 bp），另一条从下一条 contig 的开头起、落在前者的重叠区内，
二者同向且一致性相差不超过 5 个百分点，则它们是同一个基因的两侧，都计入。没有这个例外
时，一株 `wzx` 被这样打断的甲型副伤寒，在 A 群参考上只有 84.45% 覆盖，而在一致性 99% 的
D2 参考上是 100%，被判成 Detmold。

重叠不到这个程度的比对块会作为同一个基因被组装切碎的片段**相加**。哪些片段属于这个
基因，取决于位置而不取决于一致性。被组装打断的基因，其片段要么伸到 contig 末端，要么
在同一条 contig 上隔着一段缺口；而同一基因的各片段的一致性**并不**相同：某条参考等位
序列可能只在基因的一端与基因组的等位序列不同。在一株 Typhimurium 上，被切断的 `fljB`
的 5′ 端 289 bp 对某条 `1,2` 参考的一致性是 96.19%，而对同一基因的其余部分是 99.50%；
丢弃这种片段的规则把该菌株判成了 Lagos（`1,4,[5],12:i:1,5`）。因此，伸到 contig 末端
的比对块，或在锚点所在 contig 上与之相接（相距不超过 5 kb）的比对块，无论一致性如何
都保留。伸不到 contig 末端的比对块属于另一个位点，只有当它带着锚点自身的证据
（一致性相差不超过
5 个点）时才保留；否则它就是旁系同源基因的保守区段，予以丢弃。实测于一株
Typhimurium：分布在三条 contig 上的 `fljB` `1,2` 片段（99.9–100%）把第四条 contig
中部一段 428 bp、一致性 85.6% 的比对块并入并集，整体读成 100% 覆盖、95.7% 一致性——
低到让它自己的相输给一个一致性 98%、覆盖一半的交叉反应。
锚点是比对碱基数最多的块，而不是一致性最高的块，所以保守片段不可能反过来让基因的
主体块显得"外来"。

## 输入文件

归一化是原生的（不依赖外部 `any2fasta`）：plain FASTA、gzip 和 bzip2 压缩的 FASTA、
FASTQ、GBK、EMBL 都可以。转换出的 FASTA 缓冲在内存里（基因组规模的装配体也只有几
MB），经 stdin 喂给 blastn。如果归一化失败（不是序列文件），gspec 在 stderr 打印
`gspec.error/1` 信封并以退出码 5 结束。

归一化之前有一条例外：当**每个**位置参数文件都是 FASTQ（`.fastq`/`.fq` ± `.gz`，
或扩展名含糊时按内容嗅探为 FASTQ）且未指定 `--aligner` 时，整条命令改走 reads 引
擎 —— `gspec screen -d eco_dec *.gz` 把 glob 按自动配对的样本筛查，而不是当作
contig。FASTA 与 FASTQ 位置参数混用是用法错误，错误信息点名 reads 文件。配对规则
与按样本输出见 [./reads.md](./reads.md)。

`--fofn` 文件每行列一个路径，完全取代位置参数。

## 实战示例

`tinyamr` 夹具数据库在仓库测试数据里（三个短 AMR 基因）。把它复制到临时数据目录、
建索引，再把 `$GSPEC_DATADIR` 指过去。实验时千万别写进
`~/.local/share/gspec/db`。

```console
$ mkdir -p /tmp/gspec-demo/datadir
$ cp -r tests/data/db/tinyamr /tmp/gspec-demo/datadir/
$ gspec db setup --datadir /tmp/gspec-demo/datadir
Indexed tinyamr (3 sequences, nucl)
$ export GSPEC_DATADIR=/tmp/gspec-demo/datadir
```

### 默认 TSV

```console
$ gspec screen tests/data/contigs/full.fa --db tinyamr
Processing: tests/data/contigs/full.fa
Found 1 genes in tests/data/contigs/full.fa
#FILE	SEQUENCE	START	END	STRAND	GENE	COVERAGE	COVERAGE_MAP	GAPS	%COVERAGE	%IDENTITY	DATABASE	ACCESSION	PRODUCT	RESISTANCE
tests/data/contigs/full.fa	contig1	1	79	+	tetA	1-79/79	===============	0/0	100.00	100.00	tinyamr	NC_000913.3:100-900	tetracycline efflux pump TetA	TETRACYCLINE
```

`Processing:` 和 `Found N genes` 行走 stderr；表头和命中行走 stdout。丢弃 stderr 后
输出就是纯数据：

```console
$ gspec screen tests/data/contigs/full.fa --db tinyamr 2>/dev/null
#FILE	SEQUENCE	START	END	STRAND	GENE	COVERAGE	COVERAGE_MAP	GAPS	%COVERAGE	%IDENTITY	DATABASE	ACCESSION	PRODUCT	RESISTANCE
tests/data/contigs/full.fa	contig1	1	79	+	tetA	1-79/79	===============	0/0	100.00	100.00	tinyamr	NC_000913.3:100-900	tetracycline efflux pump TetA	TETRACYCLINE
```

### JSON

```console
$ gspec screen tests/data/contigs/full.fa --db tinyamr --format json
{
  "schema": "gspec.report/1",
  "tool": {
    "name": "gspec",
    "version": "0.13.0"
  },
  "created_at": "2026-09-19T01:12:04Z",
  "params": {
    "db": "tinyamr",
    "minid": 80.0,
    "mincov": 80.0,
    "threads": 1
  },
  "files": [
    {
      "file": "tests/data/contigs/full.fa",
      "hits": [
        {
          "sequence": "contig1",
          "start": 1,
          "end": 79,
          "strand": "+",
          "gene": "tetA",
          "coverage": "1-79/79",
          "coverage_map": "===============",
          "gaps": "0/0",
          "coverage_pct": 100.0,
          "identity_pct": 100.0,
          "database": "tinyamr",
          "accession": "NC_000913.3:100-900",
          "product": "tetracycline efflux pump TetA",
          "resistance": "TETRACYCLINE"
        }
      ]
    }
  ]
}
```

字段名是 snake_case，单位显式（`identity_pct`、`coverage_pct`）。schema 可自省：
`gspec schema report`。见 [./outputs.md](./outputs.md)。

### `--mincov` 如何过滤

`tests/data/contigs/partial.fa` 只携带 88 bp 的 `blaTEM-1` 参考的前 44 个碱基，覆盖度
是 50%。默认阈值会丢弃它：

```console
$ gspec screen tests/data/contigs/partial.fa --db tinyamr --quiet
#FILE	SEQUENCE	START	END	STRAND	GENE	COVERAGE	COVERAGE_MAP	GAPS	%COVERAGE	%IDENTITY	DATABASE	ACCESSION	PRODUCT	RESISTANCE
```

降低阈值就能保留：

```console
$ gspec screen tests/data/contigs/partial.fa --db tinyamr --mincov 50 --quiet
#FILE	SEQUENCE	START	END	STRAND	GENE	COVERAGE	COVERAGE_MAP	GAPS	%COVERAGE	%IDENTITY	DATABASE	ACCESSION	PRODUCT	RESISTANCE
tests/data/contigs/partial.fa	contig1	1	44	+	blaTEM-1	1-44/88	========.......	0/0	50.00	100.00	tinyamr	J01749.1:1-861	class A beta-lactamase TEM-1	BETA-LACTAM
```

### 压缩输入、CSV、路径与表头控制

```console
$ gzip -c tests/data/contigs/gap.fa > /tmp/gspec-demo/gap.fa.gz
$ gspec screen /tmp/gspec-demo/gap.fa.gz --db tinyamr --quiet --nopath
#FILE	SEQUENCE	START	END	STRAND	GENE	COVERAGE	COVERAGE_MAP	GAPS	%COVERAGE	%IDENTITY	DATABASE	ACCESSION	PRODUCT	RESISTANCE
gap.fa.gz	contig1	1	97	+	sul1	1-94/94	========/======	1/3	100.00	96.91	tinyamr	U12338.4:1-940	sulfonamide-resistant dihydropteroate synthase Sul1	SULFONAMIDE
$ gspec screen tests/data/contigs/full.fa --db tinyamr --format csv --quiet --nopath
#FILE,SEQUENCE,START,END,STRAND,GENE,COVERAGE,COVERAGE_MAP,GAPS,%COVERAGE,%IDENTITY,DATABASE,ACCESSION,PRODUCT,RESISTANCE
full.fa,contig1,1,79,+,tetA,1-79/79,===============,0/0,100.00,100.00,tinyamr,NC_000913.3:100-900,tetracycline efflux pump TetA,TETRACYCLINE
```

### 多文件：`--fofn` 与 `--jobs`

```console
$ printf '%s\n' tests/data/contigs/full.fa tests/data/contigs/gap.fa > /tmp/gspec-demo/files.txt
$ gspec screen --fofn /tmp/gspec-demo/files.txt --db tinyamr --quiet
#FILE	SEQUENCE	START	END	STRAND	GENE	COVERAGE	COVERAGE_MAP	GAPS	%COVERAGE	%IDENTITY	DATABASE	ACCESSION	PRODUCT	RESISTANCE
tests/data/contigs/full.fa	contig1	1	79	+	tetA	1-79/79	===============	0/0	100.00	100.00	tinyamr	NC_000913.3:100-900	tetracycline efflux pump TetA	TETRACYCLINE
tests/data/contigs/gap.fa	contig1	1	97	+	sul1	1-94/94	========/======	1/3	100.00	96.91	tinyamr	U12338.4:1-940	sulfonamide-resistant dihydropteroate synthase Sul1	SULFONAMIDE
$ gspec screen tests/data/contigs/full.fa tests/data/contigs/gap.fa --db tinyamr --jobs 2 --quiet
#FILE	SEQUENCE	START	END	STRAND	GENE	COVERAGE	COVERAGE_MAP	GAPS	%COVERAGE	%IDENTITY	DATABASE	ACCESSION	PRODUCT	RESISTANCE
tests/data/contigs/full.fa	contig1	1	79	+	tetA	1-79/79	===============	0/0	100.00	100.00	tinyamr	NC_000913.3:100-900	tetracycline efflux pump TetA	TETRACYCLINE
tests/data/contigs/gap.fa	contig1	1	97	+	sul1	1-94/94	========/======	1/3	100.00	96.91	tinyamr	U12338.4:1-940	sulfonamide-resistant dihydropteroate synthase Sul1	SULFONAMIDE
```

用 `--jobs 2` 时两个文件并发筛查，但 stdout 仍按输入顺序排列，输出与串行运行完全
一致。worker 是**进程**，每个 job 一个，各有自己的解释器和自己的面板副本（约 250–350 MB）：
筛查已不再是子进程绑定的工作——一个基因组约 60 % 的时间是纯 Python（union 折叠、位点分配、
等位基因 sketch 注释、subspecies 扫描），线程会把它们串行在 GIL 上。在 48 个 `sen_sero`
基因组（megablast + mash 初筛）上实测：单流 42.5 s，`-j 3` 19.2 s，`-j 6` 11.1 s
（线程池时分别是 22.6 s 和 25.1 s）。`GSPEC_JOBS_WORKERS=threads` 让 worker 留在同一个
进程里，供内存放不下每个 job 一份面板的机器，或需要在进程内给 screen 打补丁的调用方使用。
在 `--jobs` 大于 1 且输入全为 FASTA 时，每个基因组在一个 worker 进程里是一次
`gseek.align_many` 调用；输出与逐文件路径逐字节相同，并仍按输入顺序流式输出。

### 长批量任务的进度条

在交互式终端上（stderr 为 TTY 且未用 `--quiet`）多文件批量筛查会在 **stderr** 上显示
rich 进度条 —— 转轮、当前文件基名、进度条、M/N 计数、百分比、已用时间 —— 并在其运行
期间取代逐文件的 `Processing:`/`Found N genes` 提示（`--jobs × --threads` 超订用提示
仍然打印）。stderr 被管道或重定向、以及 `--quiet` 时，保持与今天逐字节相同的纯文本
提示 —— 日志里的进度条只是噪音。进度条完全生存在 stderr 一侧：开与关的 stdout 字节
完全一致。在真实终端上它用 ANSI 滚动区域固定在终端最底行：本进程或 shell 管道下游
`gspec typing` 输出的结果行都在其上方滚动，而进度条保持不动；写 stdout 数据块不会重绘
或重启进度条。进度条只在进度状态变化时原地刷新一帧（没有后台转轮定时刷新）。当
**stdout** 是交互式终端时，TSV 流还会用整行 `─` 作为视觉分隔：表头正下方一条、样本块
之间各一条、最后一个样本结束后一条（`--noheader` 只抑制表头下方那条）。CSV、JSON、
Markdown、管道输出以及 `--output FILE` 永远不会包含分隔线，机器可读字节保持不变。位置
参数 FASTQ 通配符批量（[./reads.zh.md](./reads.zh.md)）与 `gspec db fetch -d all` 使用
同一条进度条。

### typed 基因数据库：判定是第二条命令

当 `--db` 指向带 `typing.json` 构建的基因数据库（捆绑的 `eco_dec`，或任何
`gspec db build --typing` 构建）时，筛查是纯基因检测：每种格式的输出都是逐字节相同
的冻结 15 列 abricate 表——typed 与 untyped 基因数据库在筛查面上无法区分。判定来自
两阶段流水线的第二阶段：用 `--output dec.tsv`（后缀选择 TSV；`--format tsv --output` 等价）
写出结果表，或重定向默认 TSV 的 stdout，再对它运行
[`gspec typing`](./typing.zh.md#two-stage-workflow)——或者直接经管道送入，规范一行式：

```console
$ gspec screen dec_s3_stx2a_escV_aggR_uidA.fasta dec_s2_pic_astA_uidA.fasta --db eco_dec --format tsv --output dec.tsv --nopath --quiet
$ gspec typing dec.tsv --quiet
FILE	SCHEME	PHENOTYPE	FORMULA	GENES	CONFIDENCE	SCORE	RUNNER_UP	NOTES
dec_s3_stx2a_escV_aggR_uidA.fasta	gb4789_6	EHEC	-	aggR;escV;stx2a;uidA	high	1.0000	EAEC (1.0000)	GB 4789.6-2016: EHEC = stx (any subunit) + escV (LEE); severity order EHEC>STEC/EPEC>ETEC>EIEC>EAEC: rules are declared in severity order so hybrids surface as runner_up
dec_s3_stx2a_escV_aggR_uidA.fasta	risk_monitoring	EHEC	-	aggR;escV;stx2a;uidA	high	1.0000	EAEC (1.0000)	GB 4789.6-2016: EHEC = stx (any subunit) + escV (LEE); severity order EHEC>STEC/EPEC>ETEC>EIEC>EAEC: rules are declared in severity order so hybrids surface as runner_up
dec_s2_pic_astA_uidA.fasta	gb4789_6	EAEC	-	astA;pic;uidA	high	1.0000	EHEC (0.0000)	GB 4789.6: any of aggR/pic/astA
dec_s2_pic_astA_uidA.fasta	risk_monitoring	non-DEC	-	astA;pic;uidA	low	0.0000	STEC (0.0000)	GB 4789.6-2016: EHEC = stx (any subunit) + escV (LEE); severity order EHEC>STEC/EPEC>ETEC>EIEC>EAEC: rules are declared in severity order so hybrids surface as runner_up
```

管道形式完全省去中间文件——screen 的 stdout 就是 typing 的 stdin（两侧都保持
stdout 纯净：数据走管道，诊断信息走 stderr）：

```console
$ gspec screen dec_s3_stx2a_escV_aggR_uidA.fasta --db eco_dec --nopath --quiet | gspec typing --quiet
```

只要 stdin 不是终端，`gspec typing` 就从中读取；`gspec typing -` 是显式 stdin
标记（挂着终端也有效——读取直到 EOF）。完整的输入契约见
[typing 页面](./typing.zh.md#two-stage-workflow)。

同一条管道也能喂给矩阵视图。一次筛查多个 assembly 会把所有行汇入一张表（每行
携带同一个 `DATABASE`；`FILE` 列横跨整个批次），因此
[`gspec summary`](./summary.zh.md) 可以直接从管道读取并折叠成基因×文件存在矩阵：

```console
$ gspec screen -d eco_dec *.fna --quiet | gspec summary
```

基因簇数据库是例外：其判定集成在筛查本身（typed 基因簇 TSV 的 `PHENOTYPE` 列，
见[下文](#cluster-db)）。

## 流式输出与 `--output`

长时间的批量筛查可以边跑边反馈，报告也可以直接落盘：

- **tsv/csv/md 按文件流式输出。** 表头（或 Markdown frontmatter）在筛查开始时打印
  一次，每个文件的行/小节在该文件完成的那一刻打印 —— 顺序始终是输入顺序。
  `--jobs N > 1` 时采用队头阻塞式发射：第 *i* 个文件的输出要等文件 1..*i* 全部完成
  才流出（线程池按输入顺序产出），因此 stdout 字节与串行运行完全一致。位置参数
  FASTQ 通配符路径（`screen -d db *.fastq.gz`，见 [./reads.md](./reads.md)）按样本遵
  循同一契约：`--jobs` 并行各样本，md 先流出静态 frontmatter、每完成一个样本即流
  出其 `## <样本>` 小节，批量中途失败时 `--output` 保留已流出的前缀。复合数据库
  （`--db <composite>`）遵循表格契约：每个输入在其全部阶段完成后立即流出融合行，
  `--jobs` 并行各基因组；复合数据库不支持 `--format md`。
- **管道 TSV/CSV 的逐文件边界。** 非 compat 的多文件运行中，每个已完成的非空文件分
  块之后会跟一行注释 `# gspec: file-end`（单文件运行、`--compat abricate` 以及
  FILE 标签冲突的运行从不写它）。表格消费方会跳过 `#` 开头的行，而这个边界让
  `gspec typing` 在下一个文件仍
  在筛查时就先输出该文件的判定 TSV——因此 `gspec screen ... | gspec typing` 按文件
  流式输出。
- **md 流式输出；json 在结束时一次性写出。** Markdown frontmatter 是**静态**元数据
  （schema、tool、`created_at`、db、阈值 —— 不含运行总数），因此可以先行输出，每个
  文件的小节随文件完成即时流出，与 tsv 行完全一致。基因簇数据库的每个文件小节自带
  该文件的摘要行和基因表。运行总数（`files`、`hits` 等）由 JSON 文档承载 —— json 是
  单一对象，在结束时一次性写出。
- **`--output PATH`**（所有引擎，含 reads 模式）把报告写入 PATH 而不是 stdout：文
  件在第一个输出字节时打开（截断已存在的文件 —— v1 为覆盖语义，不追加），每个流
  式分块都刷新落盘，此时 stdout **不输出任何数据**（stderr 诊断不变）。未指定
  `--format` 时按后缀选择格式（`.tsv`/`.csv`/`.md`）；不可识别后缀默认写 json 文档。
- **批内出错。** 若文件 1..*k-1* 已流出后第 *k* 个文件失败，已发射的输出原样保留
  —— stdout 上已打印；`--output` 文件里保留表头/frontmatter 和文件 1..*k-1* ——
  然后在 stderr 打印类型化的 `gspec.error/1` 信封并按文档退出码退出。在任何输出产
  生之前就失败的运行（用法、依赖、数据库错误）根本不会创建 `--output` 文件。

### `--output`

```console
$ gspec screen tests/data/contigs/full.fa tests/data/contigs/gap.fa --db tinyamr --format tsv --output report.tsv
Processing: tests/data/contigs/full.fa
Found 1 genes in tests/data/contigs/full.fa
Processing: tests/data/contigs/gap.fa
Found 1 genes in tests/data/contigs/gap.fa
$ cat report.tsv
#FILE	SEQUENCE	START	END	STRAND	GENE	COVERAGE	COVERAGE_MAP	GAPS	%COVERAGE	%IDENTITY	DATABASE	ACCESSION	PRODUCT	RESISTANCE
tests/data/contigs/full.fa	contig1	1	79	+	tetA	1-79/79	===============	0/0	100.00	100.00	tinyamr	NC_000913.3:100-900	tetracycline efflux pump TetA	TETRACYCLINE
# gspec: file-end
tests/data/contigs/gap.fa	contig1	1	97	+	sul1	1-94/94	========/======	1/3	100.00	96.91	tinyamr	U12338.4:1-940	sulfonamide-resistant dihydropteroate synthase Sul1	SULFONAMIDE
```

`.tsv` 后缀选择表格（`--format tsv` 等价）；`.json` 或不可识别后缀写入单个
`gspec.report/1` JSON 文档（回退默认）。`Processing:`/`Found` 行走 stderr；stdout 为空，
`report.tsv` 的内容与同一 tsv 运行打印的字节完全相同。

### `--debug`

把原生归一化步骤和 gseek BLAST 参数回显到 stderr：

```console
$ gspec screen tests/data/contigs/full.fa --db tinyamr --debug 2>&1 >/dev/null
Processing: tests/data/contigs/full.fa
gspec: normalize: tests/data/contigs/full.fa (fasta)
gspec: gseek blast: db=tinyamr dbtype=nucl task=blastn culling_limit=1 min_identity=80.0 dust=False
Found 1 genes in tests/data/contigs/full.fa
```

`--debug` 不改变 stdout；它是纯 stderr 参数。

## 片段合并（`--merge-fragments`）

草图装配体常把一个基因切断在 contig 边界上：每个 contig 只携带基因的部分片段，每
个片段单独都过不了 `--mincov 80`，基因于是漏报。`--merge-fragments`（gspec 扩展，
默认关闭；仅限 blastn contig 模式：reads 模式或 `--aligner minimap2` 下是用法错
误）正好挽救这类基因：

- 常规的单命中过滤之后，gspec 把某个基因的低于 `--mincov` 的片段归组：这些片段已在
  `(contig, start, end)` 上去重，并通过了 `--minid`。
- 如果片段的受试区间**并集**覆盖了基因的 `>= mincov`（`100 * union_length / slen`，
  按未取整浮点比较，边界规则与单命中过滤相同），**且**至少涉及两个片段，就报告一
  条合并命中。
- 已经有一条单独及格命中的基因永远不会被合并，它的零散部分会被忽略。并集仍低于
  `mincov` 的组依旧什么都不报。

合并行的语义：

- `%COVERAGE` 是并集覆盖度；`%IDENTITY` 是按比对长度加权的片段一致性均值；`GAPS`
  和 `COVERAGE_MAP` 的 `/` 标记来自求和后的缺口数，map 按区间并集分箱（与普通行相
  同的 15 字符算术）。
- `SEQUENCE` 是携带这些片段的 contig 名的逗号串接（已排序）。TSV 保留原始逗号；CSV
  按 RFC 4180 加引号，两种方言都能正确回读。
- `START`/`END`/`STRAND` 取自**锚点**片段：比对长度最大的那个（平局取 `(contig, start)`
  顺序的第一个）。`COVERAGE` 是并集的包围跨度。
- JSON（`gspec.report/1`）额外携带 `"merged": true` 和一个 `fragments` 数组，每个片
  段一项 `{contig, start, end, strand, identity_pct, coverage_pct}`：可选的累加字
  段，非合并行一律不出现。Markdown 会在表下为每个合并基因加一行细节。

不带这个参数时整条路径都不会运行；与 abricate 的冻结逐字节一致由独立的
`--compat abricate` 模式提供。

## mash 初筛（`--mash-library`） {#mash-prescreen}

抗原基因库回答基因组携带哪些因子；带标签的参考基因组 **sketch 库**回答基因组像其中哪一个。给了库，`screen`
就对每个基因组跑 `mash dist`（每个不到一秒，不做比对），把最近的标签追加进表；定型那一步在面板声明了 `neighbours`
规则时使用它们——随包的 `sen_sero` 面板有（见[各菌种基因面板](./databases.zh.md)）。

```console
$ gspec screen -d sen_sero *.fna        # 数据库目录里有 mash.json 时自动做初筛
mash prescreen: sen_sero_candidates (3405 labelled sketches), up to 10 neighbour labels per genome
$ gspec screen -d sen_sero -L /path/to/sketch_library *.fna     # 指定另一个库
$ gspec screen -d sen_sero -N *.fna                              # 跳过初筛
$ gspec screen -d sen_sero -K 3 *.fna                            # 每个基因组记录 3 个邻居标签
```

sketch 库是一个目录，放一份 `mash.json` 文档（`gspec.sketchdb/1`）、mash sketch 文件和标签表：

```json
{
  "schema": "gspec.sketchdb/1",
  "name": "sen_sero_candidates",
  "sketches": "sen_sero_candidates.msh",
  "labels": "labels.tsv",
  "label_column": "serovar",
  "k": 21,
  "hashes": 1000,
  "note": "…", "attribution": "…"
}
```

| 字段 | 含义 |
|---|---|
| `sketches` | sketch 文件（`mash sketch` 的输出），相对文档所在目录或绝对路径 |
| `labels`、`label_column` | 制表符分隔的标签表：一列 `sketch`，另一列给出每个 sketch 的标签（血清型，按面板的写法） |
| `k`、`hashes` | sketch 的 k-mer 长度和哈希数。`mash dist` 的 k-mer 长度继承自所给的 sketch，查询基因组按库的哈希数取 sketch，所以用别的参数做的库也能正确比较 |
| `note`、`license`、`attribution` | 来源说明；文档放在数据库目录里时由 `gspec db info` 报告 |

库的查找顺序：先是选项指定的，然后是数据库目录下的 `mash.json`（`<datadir>/<db>/mash.json`）。随包的 `sen_sero` 自带库——
480 个血清型、3,405 个带标签的参考基因组，在 wheel 里以 gzip 压缩（2.7 MiB，解压后 27 MiB），数据库首次物化时解压到
`<datadir>/sen_sero/mash/`，所以全新安装无需自备库就能做初筛；`gspec db info -d sen_sero` 会列出它。`-N` 把两者都关掉；
选项和 `-N` 同时给是用法错误。

**表里多了什么。** 每个基因组在基因行之后、每个邻居标签一行——每个标签取最近的那个代表，每个基因组最多 10 行
（`-K`，或数据库 `screen.json` 的 `contigs.mash_neighbours`）：

```console
#FILE   SEQUENCE  START  END  STRAND  GENE                COVERAGE      COVERAGE_MAP  GAPS  %COVERAGE  %IDENTITY  DATABASE  ACCESSION                              PRODUCT         RESISTANCE
g.fna   *         1      1    +       mash__Typhimurium   1-990/1000    =             0/0   99.00      99.90      sen_sero  culture_GCA_007762235.2__SGSC_2187.fna  mash neighbour  mash
g.fna   *         1      1    +       mash__Enteritidis   1-700/1000    =             0/0   70.00      96.90      sen_sero  GCF_016028495.1_ASM1602849v1_genomic.fna  mash neighbour  mash
```

这一行不是基因，和旁边的亚种行一样：`%IDENTITY` 是 mash 的一致度估计 `100 x (1 - 距离)`，`COVERAGE` 是共享的哈希数
`1-<matching>/<total>`，`ACCESSION` 是代表菌株的 sketch 名；标签写在基因名里 `mash__` 之后，因为 15 列的表里没有
别的文字能被定型那一步读到。基因组本身就是库里的代表时，会在距离 0 处看到自己的 sketch，这是合理的：它就是自己
最近的参考。`gspec typing` 把这些行折进判定的证据里（见[分型方案](./typing.zh.md)）；对面板没有 `neighbours` 规则
的表定型时，这些行被忽略。

`mash` 是 gspec 的依赖（缺失时退出码 3，`MISSING_DEPENDENCY`）。某个基因组上 `mash dist` 失败是 `MASH_FAILED`
（退出码 5）；文档或标签表读不出来、或指向不存在的文件，是 `SKETCHLIB_MALFORMED` 或 `SKETCHLIB_NOT_FOUND`
（退出码 4）。

## 复合数据库（`gspec screen -d <composite>`）

**复合数据库**是一类数据库，其 `composite.json` 规划一份分析——多个数据库与方法
（blastn 面板、minimap2 位点、k-mer 集合、模拟 PCR、mash sketch 库）融合成一次分型
结果。它不是逐面板筛查：`screen` 看到 `KIND=composite`，拒绝单数据库专用选项并运行
整份计划：

```console
$ gspec db build NAME -C scheme.json [--bundle]
$ gspec screen -d cje_penner -t 16 -j 8 *.fna
FILE                  PHENOTYPE  TIER  STAGE     SCORE    EVIDENCE
GCF_000009085.1.fna   HS2        B     marker    1.0000   marker=HS2(1.0000)|…
$ gspec screen -d cje_penner -f json *.fna
$ gspec screen -d cje_penner -i 95 *.fna
gspec.error/1 USAGE_ERROR  --minid apply to database screening; 'cje_penner'
is a composite database — configure its stages in its own document
```

与普通数据库的区别：`-t/-j/-n/-p/-o/--format` 适用；`--minid`、`--mincov`、
`--min-gene-cov`、`--min-gene-id`、`--min-cluster-cov`、`--merge-fragments`、
`--aligner`、`--detail` 以及 `gspec.screen/2` 证据模型选项**不**适用（每个阶段在
文档中自带配置）。已安装方案列表见 `gspec db list`，未知名称会在错误中列出可用项。
文档与阶段类型的细节见[复合数据库](./composites.zh.md)。

## 基因簇数据库（`kind: cluster`） {#cluster-db}

当 `--db` 指向一个基因簇数据库时（经 [`gspec db build`](./databases.md) 从 GBK/GFF
构建，或从 kaptive 提供商抓取），`gspec screen` 会分发到**基因簇引擎**而不是
blastn 基因流水线。基因路径没有任何变化：cluster 分发是累加式的，gene 类筛查与
cluster 功能引入前逐字节一致。

工作方式：

- 每个输入文件一次 **minimap2 `asm20`** 调用（query 是文件的 contig，target 是数据
  库的位点 FASTA，`--cs` 短格式比对轨迹）。
- 每个**位点**的并集覆盖度与一致性来自跨全部主比对的 cs walk：来自多条 contig 的
  记录做**并集**，所以被 contig 边界打碎的位点仍能筛查为完整存在。
- 每个注释的**基因**得到一个判定：`present`（覆盖度 ≥ `--min-gene-cov` 且一致性 ≥
  `--min-gene-id`）、`partial`（覆盖度 ≥ 50% 但未达 present 阈值）或 `absent`。
- 位点按覆盖度、一致性、覆盖碱基数、id 排序；排名第一的位点在覆盖度达到
  `--min-cluster-cov`（默认 96，kaptive 风格的置信下限）时成为该文件的最佳判定。
  低于下限则不做判定。

### 输入：仅支持 assembly FASTA（不支持 FASTQ） {#cluster-input}

基因簇比对只接受 **assembly FASTA**。未携带可选 k-mer 底物的 cluster 数据库会拒绝
`--r1/--r2` 或 `--aligner minimap2`：v1 没有经过校准的比对 reads 路径；携带
`kmer.json` 的 cluster 数据库可通过无比对的 k-mer containment 路径处理 `--r1/--r2`
（见[自定义数据库](./custom-db.zh.md)）。

原因在 locus 本身，而不是少了一个 flag。基因簇位点常有几十到上百 kb，且富含重复
序列；locus 覆盖度/一致性阈值是在连续 assembly 证据上校准的，完整 locus 才能给出
稳定的 breadth。reads 比对需要不同的 minimap2 preset、深度/MAPQ 过滤、多重比对处理，
以及用已知血清型校准过的 reads 专用阈值，breadth 判定才可信。请先把 reads 组装成
assembly，再筛查 assembly；基因数据库仍然保留 reads 模式（对 gene 数据库使用
`--r1/--r2`）。

`--jobs N` 会并发筛查 N 个 assembly：每个 worker 对共享的 locus FASTA 运行自己的
minimap2 `asm20`（`--threads` 作用于每次调用），stdout 仍按输入顺序输出（队头阻塞：
第 i 个文件等文件 1..i）。常规的 `--jobs × --threads` 超订提示同样生效。

cluster 构建不会在数据库目录里写 minimap2 索引：gseek 管理自己的内容寻址索引缓存
（`GSEEK_CACHE_DIR` 可改变缓存位置）。

守卫（用法错误，退出码 2）：`--minid`/`--mincov`/`--merge-fragments`/`--aligner`
是基因引擎参数，在基因簇数据库上会被拒绝；三个 `--min-gene-*`/
`--min-cluster-cov` 参数是 cluster 专属，在其他地方一律拒绝，包括 reads 模式
（v1 中基因簇筛查只接受 assembly FASTA——见[输入](#cluster-input)）。

### 表型判定（`typing.json`）

基因簇数据库可以携带一份 `gspec.typing/2` 或 `/3` 评分规范（用 `gspec db build --typing
FILE` 安装）。有它时，每个文件的最佳判定都会注释上一个**表型**：

- 各规则独立打分：`weighted_genes`（基因存在性，带一致性下限和可选负标记）、
  `cluster_match`（位点覆盖度/一致性/关键基因的加权分量，各分量带下限）或
  `learned_linear`（在命名特征上训练出的 sigmoid 模型）；决策层再应用文档的
  `cutoff` 和 `ambiguity_margin`：胜者明确时以 `high` 置信度给出判定，两条规则落在
  容差内则给出 `ambiguous` 判定（表型为 null，两个候选都列出），最佳分低于 cutoff
  时回退到文档的 fallback 字符串。
- JSON（`gspec.cluster/1`）携带 `best.phenotype` 以及一个累加的
  `best.phenotype_detail` 块：`{score, confidence, components[], runner_up,
  ambiguous[]}`，即逐规则、逐分量的可解释分解。
- TSV/CSV 表头在 TYPE 之后多出 **PHENOTYPE** 列（歧义或未判定时为 `-`）；无 typing
  的基因簇数据库表头保持逐字节不变。
- 规则引用了数据库没有的基因/位点时，会在开头失败并给出 `TYPING_UNKNOWN_GENE`
  类型化错误（`db build --typing` 时同样强制检查）。

其余无 typing 的基因簇数据库（逐位点 Kaptive 抓取 `ecoli_kps`）只报告位点判定，即
kaptive 风格的输出，`phenotype` 为 null。抓取的合并数据库（`kpn_ok`、`kox_ok`、
`aba_ok`）自带抓取时生成的双家族 typing 文档，渲染 `gspec.cluster/2`，给出独立的家族
判定以及前置的 `SEROTYPE` / `MOLECULAR_SEROTYPE` compose 列
（见[databases.zh.md](./databases.zh.md)）。

<a id="compat-abricate"></a>

## abricate 兼容（`--compat abricate`）

`gspec screen --compat abricate ...` 为迁移和回归比对重新启用冻结的 abricate 输出面与
怪癖。它是可选项，仅适用于普通基因数据库的 contig 筛查且 `--format` 为 `tsv` 或 `csv`：

- 忽略数据库边车与 gspec 专属命中扩展（`screen.json`、`floors.json`、`snp.json`、
  mash 预筛/邻居、subspecies 签名、等位基因 sketch、证据模型设置），始终走经典的
  best-HSP/query-dedup `blastn` 路径。
- 去掉 `PRODUCT` 中的逗号，并在蛋白数据库上忽略 `--minid`（打印下面的旧提示），
  与 abricate 逐字节一致。
- 在该参数下，`--merge-fragments`、`--mash-library`/`--mash-neighbours`、`--no-mash`、
  reads 模式、`--aligner minimap2`、基因簇/复合数据库以及 `--format json|md` 都是用法
  错误。

默认 gspec 路径不受这些怪癖约束：保留 product 逗号、对蛋白命中后置过滤执行
`--minid`，并启用 gspec 边车与扩展。

## 注意事项

- **覆盖度过滤基于未取整浮点。** `%COVERAGE = 100 * (length - gaps) / slen` 在取整
  前与 `--mincov` 比较，显示用 `%.2f`。79.996% 的命中会打印成 `80.00` 但过不了默认
  `--mincov 80`，从而被丢弃。这是刻意的 abricate 一致性，不是取整 bug。
- **一致性从不过滤。** `%IDENTITY` 就是 BLAST 的 `pident`，按 `%.2f` 打印。
  `--minid` 在 blastn 内部经 `-perc_identity` 强制执行（蛋白 `blastx` 命中在默认 gspec
  路径中由对 `pident` 的后置过滤执行；`--compat abricate` 恢复旧版忽略行为）。
- **去重，不合并。** 拥有相同 `(contig, start, end)` query 跨度的 BLAST 行会折叠，
  第一行胜出。*不同*跨度的重叠命中全部报告；gspec 不合并重叠区间。这与 abricate 完
  全一致，是特性而非缺陷。（上文可选择的 `--merge-fragments` 是唯一经认可的例外；
  默认路径永不合并。）
- **蛋白质数据库。** `dbtype prot` 的数据库（例如 `bacmet2`）经 `blastx` 筛查，而
  blastx 不接受 `-perc_identity`。默认 gspec 在比对后丢弃低于 `--minid` 的命中。在
  `--compat abricate` 下则改为在 stderr 打印
  `--minid is not applied to protein databases (abricate parity)` 并保留全部命中，以
  匹配旧 abricate 怪癖。
- **排序。** 单个文件内，行按 SEQUENCE 再按 START 稳定排序。一个文件的行在该文件完
  成后输出（或刷新到 `--output`）；即使 `--jobs > 1`，文件仍按输入顺序输出（队头
  阻塞：第 i 个文件等文件 1..i）。
- **退出码。** 2 用法错误，3 缺依赖，4 数据库错误，5 输入错误，1 意外错误。失败时
  在 stderr 打印 `gspec.error/1` JSON 信封；见 [./outputs.md](./outputs.md)。
