# 常见问题

对实践中常出现的问题给出简短回答。每个论断都有源码或真实运行支撑。

## gspec 是 abricate 的即插即用替代品吗？

gspec 默认 contig TSV 保持 15 列 abricate 表格形状，但走自己的契约（原生
JSON/Markdown、reads、基因簇与 composite 引擎、分型、gspec 原生数据库）。需要严格
旧行为时用 `gspec screen --compat abricate`：它恢复冻结的 abricate 怪癖（去逗号的
product、蛋白库忽略 `--minid`、忽略边车、仅限基因库 contig 的 tsv/csv），而不去约
束 gspec 的默认功能。parity 校验（`pixi run -e parity parity`）只作为该表面的回归
参照。gspec **不读取** abricate `~~~` 数据库或无 manifest 目录；请用 `gspec db build`
转换。反过来也不成立：abricate 读不了原生 `gspec/v1` 数据库。细节：`./databases.md`。

## 显示 80.00% 覆盖度的命中为什么被过滤了？

`--mincov 80` 的比较在未取整浮点上运行；TSV 列是显示取整。真实案例：1000 nt 基因
在 25000 nt 参考上有 1 nt 缺口，得到 100*(20000-1)/25000 = 79.996%，打印成 `80.00`
但被丢弃。这与 abricate 完全一致。背景见 `./screen.md`。

## 为什么我得到零命中？

检查阈值。默认 `--minid 80`（在 blastn 内部经 `-perc_identity` 强制）和
`--mincov 80`（对未取整覆盖度做后置过滤，见上一个问题）。分歧大或部分的基因请调
低。注意零匹配的输入不是错误：表头行照常打印，退出码为 0。

```console
$ gspec screen none.fa --db tinyamr
Processing: none.fa
Found 0 genes in none.fa
#FILE	SEQUENCE	START	END	STRAND	GENE	COVERAGE	COVERAGE_MAP	GAPS	%COVERAGE	%IDENTITY	DATABASE	ACCESSION	PRODUCT	RESISTANCE
$ echo $?
0
```

## 如何更新数据库？

用 `--force` 覆盖旧库重新抓取：

```console
$ gspec db fetch -d ncbi --force
```

不带 `--force`，抓进已存在的数据库会失败而不是覆盖。

## 我的数据目录在哪里？

解析顺序：命令行 `--datadir`，然后 `$GSPEC_DATADIR`，然后
`$XDG_DATA_HOME/gspec/db`，最后 `~/.local/share/gspec/db`。`gspec db path` 只打印路径、
不创建；`gspec db list` 与 `gspec db setup` 会自动创建缺失的根目录；
`db outdated`、`db search` 等严格查询仍要求它存在，否则以 `DATADIR_NOT_FOUND`
（退出码 4）失败。若要把数据库放进当前激活的 conda 环境，可设置
`GSPEC_DATADIR="${CONDA_PREFIX}/db/gspec"`（home 默认值能跨环境重建保留，并被所有
环境共享）。见 `./databases.md`。

## 能用现有的 abricate 数据库吗？

不能。旧的 `~~~` 表头和无 manifest 目录已不再支持：gspec 会忽略无 manifest 目录，
并对 `~~~` FASTA 表头报 `HEADER_MALFORMED`。请从 FASTA 原生重建数据库——plain
基因 id 和原生 `gspec|` 表头都接受：

```console
$ gspec db build ncbi_local /path/to/abricate/sequences --datadir ./db --tsv my_meta.tsv
```

如果旧流水线需要与 abricate 完全一致的输出，用
`gspec screen --compat abricate` 筛查转换后的原生数据库。abricate 仍读不了
`gspec/v1` 数据库。

## 如何筛查基因簇或 Kaptive 位点？

基因簇数据库是第二种数据库，用 `gspec db build NAME loci.gbk` 从 GenBank/GFF 构建
（可选 `--typing FILE` 获得表型判定），或从十个 Kaptive 提供商（`kpsc_k`、`kpsc_o`、
`kosc_k`、`kosc_o`、`ab_k`、`ab_o`、`ecoli_kps`，即 Kaptive v3 官方安装关键字；
外加三个 O+K 合并单库 `aba_ok`、`kpn_ok`、`kox_ok`）抓取。
`gspec screen assembly.fa --db kpsc_k`（或 `--db aba_ok`）会分发到
minimap2 基因簇引擎，每文件报告一个最佳位点判定，附逐基因判定，typed 数据库上还有
表型。细节：`./screen.md` 和 `./databases.md`。

## 可以用 FASTQ 筛查基因簇数据库吗？

v1 不支持。基因簇筛查只接受 assembly FASTA；对 `kind: cluster` 数据库使用
`--r1/--r2` 或 `--aligner minimap2` 会返回用法错误。locus 覆盖度/一致性阈值是在
assembly 上校准的，而几十到上百 kb、富含重复的 locus 需要 reads 专用 preset、深度/
MAPQ 过滤和真实数据校准。请先把 reads 组装成 assembly 再筛查；基因数据库仍然保留
reads 模式。原因见 `./screen.zh.md#cluster-input`。

## 如何判定致病型或血清群？

基因数据库上的判定是两阶段的：先用 typed 数据库筛查，再把报告读回来。内置的
`eco_dec` 面板携带双方案 DEC 判定：`gspec screen -d eco_dec sample.fna -o
result.json`，然后 `gspec typing result.json`（stdout 默认 TSV；`--output result.tsv`
按后缀选择 TSV，`.json` 或不可识别后缀写 JSON）——或者直接用管道把一步送进另一步。基因簇数据库是
例外：其判定集成在筛查本身（`PHENOTYPE` 列）。细节：`./typing.md`。

## `gspec summary` 与 `gspec typing` 功能重复吗？

不重复。`summary` 把筛查表折叠成基因 × 文件的存在矩阵，用于比较性总览，不做数据库
评分；`typing` 则对同样的行评估数据库的 `typing.json`，产出表型判定。两者可以消费
同一张表（也都支持 stdin），但回答的是不同问题，互相不可替代。

## `gspec screen` 和 `gside scan` 是一回事吗？

不是。`gside scan` 是物种鉴定；`gspec screen` 是用数据库筛查已知基因。名称不同是
因为操作本身不同，而且 `screen` 是稳定的 CLI 名称——改名会破坏现有流水线和 MCP
客户端，也不会让两者的语义变得一致。

## `--threads` 和 `--jobs` 有什么区别？

`--threads` 是一次筛查运行内部的 BLAST 工作线程（传给 `-num_threads`，默认 1）。
`--jobs` 是并行筛查的输入文件数（默认 1）。N 个单 contig 文件，`--jobs N` 能扩展；
一个巨型文件，靠 `--threads`。

## reads 模式输出什么格式？

stdout/终端默认 TSV；`--output` 按后缀选择格式（`.tsv`/`.csv`/`.md`，`.json` 或不可识别
后缀写 JSON），MCP 工具返回 JSON，显式 `--format` 始终优先。reads 结果是逐基因的
广度/深度行，流式表格把样本名放在第一列 `#SAMPLE`；
`--format json`（或 `md`）则给出版本化的 `gspec.reads/1` 文档：

```console
$ gspec screen --r1 tests/data/reads/tetx_full.fq --read-type sr --db tinyreads
#SAMPLE	GENE	BREADTH%	DEPTH	READS	PRESENT	DATABASE	ACCESSION	PRODUCT
tests/data/reads/tetx_full.fq	tetX	100.00	2.30	12	yes	tinyreads	SYN-001	extended resistance determinant tetX
$ gspec screen --r1 tests/data/reads/tetx_full.fq --read-type sr --db tinyreads --format json
{"schema": "gspec.reads/1", ...}
```

reads 模式：`./reads.md`。

## 能用通配符一次筛查多个 FASTQ 文件吗？

能：当所有位置参数文件都是 FASTQ 时，`gspec screen` 进入 reads 模式，并按文件名
（`_R1`/`_R2`、`_1`/`_2` 约定）自动配对样本，所以 `gspec screen -d eco_dec *.fq.gz
-j 4` 一条命令就能并发筛查全部样本。FASTA 与 FASTQ 位置参数混用是用法错误；配对
约定与按样本输出见 `./reads.md`。

## 什么是逐基因一致性下限（floors）？

数据库侧的 `floors.json`（`gspec.floors/1`）为 reads 模式和 contig 模式的存在判定
声明每个基因的最小比对一致性：低于下限的比对在广度/深度聚合之前被丢弃，于是"接近但不完全相同"
的同源基因不再过量判定。催生它的真实案例：内置 `eco_dec` 面板中的 SPATE 同源基因
`pic` 在约 86.6% 一致性、97.6% 广度时越过了 90% 存在阈值，而 blastn contig 路径
正确地拒绝了它；随库发布的下限（`pic` 90）让 reads 模式与之一致。用 `gspec db
build --floors FILE` 安装，或直接把文件放进数据库目录；没有该文件的数据库筛查输出
与之前逐字节一致。细节：`./reads.md` 和 `./databases.md`。

## 什么是每数据库筛查默认值？

不同参考集需要不同阈值：62 bp 的 amplicon、857 bp 的基因、带 `lpxA` 对照的面板
不可能共用一套全局 identity/MAPQ/depth 规则。数据库可以携带 `screen.json`
（`gspec.screen/1`）声明自己的 reads/contigs 默认值（identity 预过滤、MAPQ、
depth、相对深度对照、contig identity/coverage、merge-fragments）。优先级是
CLI 显式参数 > `screen.json` > 全局默认值。内置 `cje_cps` 使用 MAPQ 20、depth 5、
10% `lpxA` 相对深度门控，以及 `floors.json`（默认 90%，`lpxA`/`HS12` 80%）。
用 `gspec db build NAME INPUT --screen FILE` 安装；细节见
`./databases.zh.md#screenjson`。

## 这个 "MISSING_DEPENDENCY" 错误是什么？

某个外部二进制（blastn、makeblastdb、blastdbcmd、minimap2、mash）不在 PATH 上。gspec 以
退出码 3 结束，信封指明是哪个二进制。缺的是 `mash` 时，消息还会说明是哪个 sketch 库需要它
（随包库会自动开启初筛）以及出路：安装 `mash`，或加 `-N`/`--no-mash` 不带初筛筛表：

```text
{"schema":"gspec.error/1","code":"MISSING_DEPENDENCY","message":"required binary not found on PATH: blastn","context":{"binary":"blastn"}}
```

安装 BLAST+ 及其伙伴（pixi 会替你装好），并确保它们在 PATH 上。

## 数据库适用哪些许可证？

gspec 本身以 MIT 许可。五个由 gspec 策划、许可宽松的内置库随 wheel 发布（公有领域的
`cje_cps`、`eco_dec`、`lmo_sero` 面板，以及 MIT 的 `vpa_ok` typed-cluster
快照），首次使用时物化进数据目录；每个提供商——`ncbi`、`card`、`ecoh`、
`resfinder` 以及其余所有提供商——都在抓取时从上游下载，内容保留其原始许可证（CARD 的 McMaster 非商业条款、VFDB 的
CC BY-NC、CGE、Kaptive 的 GPL-3.0 等），gspec 不重新授权。声明了许可证的提供商会在
`gspec db list --json` 中暴露它。细节见 SPEC.md §9 与数据库指南的
[内置数据库一节](./databases.zh.md)。

## 如何向默认集合添加新数据库？

写一个提供商模块并按名字抓取：每个提供商都在抓取时从上游下载、变换记录、本地构建。
除五个由 gspec 策划的内置库之外，wheel 不携带任何内容（CARD、VFDB 等上游许可禁止
随 MIT 许可的发行版再分发，而且提供商快照还有许可证文本之外的来源风险）。表头格式、变换和构建流水线见 docs/databases.md。
