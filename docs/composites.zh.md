# 复合数据库：一个数据库中组合多个面板与方法

复合数据库是一个数据库目录，其中的 `composite.json` 描述的是一份分析计划，而不是
单个面板：多个数据库、多种方法融合成一次分型结果。它会被 `gspec db list` 发现
（`KIND=composite`），通过 `gspec screen -d NAME` 调用，并用
`gspec db build NAME -C composite.json [--bundle]` 构建。真实的血清型分型流程需要
多个证据层，它们使用的工具、阈值和数据库各不相同：标记面板（blastn、严格一致性、
短参比序列）、全位点比对（blastn 并集覆盖度，或 minimap2）、可选的 PCR/SNP 层、
带标签参考基因组的 mash sketch 库。

**复合文档**（`gspec.composite/1`）把融合策略声明化：一组有序的阶段，每个阶段
指定一个数据库（以及可选的其中一个 scheme），并给出该阶段判定的接受规则。阶段
按顺序评估，**第一个被接受的判定获胜**；每个阶段的原始判定都保留为证据，因此
两层判定也带有完整审计轨迹。

```json
{
  "schema": "gspec.composite/1",
  "name": "cje_penner",
  "fallback": "untypeable (atypical/novel CPS locus or non-jejuni)",
  "stages": [
    {"name": "marker",  "db": "cje_hs_marker", "scheme": "hs_marker_vote",
     "tier": "B", "min_score": 0.30},
    {"name": "locus_a", "db": "cje_cps_locus",  "scheme": "tier_a",
     "tier": "A", "min_score": 0.85},
    {"name": "locus_b", "db": "cje_cps_locus",  "scheme": "tier_b",
     "tier": "B", "min_score": 0.50},
    {"name": "locus_c", "db": "cje_cps_locus",  "scheme": "tier_c",
     "tier": "C", "min_score": 0.30}
  ]
}
```

```console
$ gspec db build cje_penner -C composite.json --bundle
$ gspec screen -d cje_penner -t 16 -j 8 *.fna
FILE                  PHENOTYPE  TIER  STAGE     SCORE    EVIDENCE
GCF_000009085.1.fna   HS2        B     marker    1.0000   marker=HS2(1.0000)|locus_a=HS4c (HS4/13/43/50/62/65 complex)(0.9957)|…
GCF_000163975.1.fna   HS37       B     locus_b   0.7042   marker=-|locus_a=-|locus_b=HS37(0.7042)|locus_c=HS37(0.7042)
```

`--format json` 输出 `gspec.composite_result/1`：融合判定加上逐阶段的 `evidence`
映射（`phenotype`、`score`、`confidence`、`scheme`），下游可以在不重新比对的情况下
审计或重新融合。

`--format tsv`（默认）和 `--format csv` 会在每个基因组完成所有阶段后立即流式输出一行
融合结果 —— 表头只打印一次，行按输入顺序到达，`--output FILE` 会持久化已流出的行。
`--format json` 仍是在结束时一次性写出的单一文档。使用 `--jobs N` 时独立基因组在并行
worker 中运行；每个基因组仍经过全部阶段，因此最终行与串行运行逐字节一致。

## 阶段字段

| 字段 | 含义 |
|---|---|
| `name` | 证据标签；在复合数据库中必须唯一 |
| `kind` | 方法族：`db`（默认）、`kmer`、`pcr`、`mash`（或 `mash` 阶段） |
| `db` | 要筛查并分型的已安装数据库（`pcr` 阶段的 `db` 只是标签；`mash` 阶段自带 `library` 时同样只是标签） |
| `scheme` | 数据库内部的 scheme 名；数据库只有一个 scheme 时可省略 |
| `tier` | 流入结果 `TIER` 列的标签（`A`、`B`、`C`、…） |
| `min_score` | 低于该分数的阶段判定被拒绝（0..1） |
| `require_confidence` | `any`（默认）或 `high`（只接受高置信度判定） |
| `min_cluster_cov` / `min_gene_cov` | 仅 cluster 数据库：该阶段的 `-C`/`-g` 门槛，使一个位点数据库可服务多个 tier |
| `library` | 仅 `mash` 阶段：sketch 库（`mash.json` 或其目录），相对于文档或绝对路径；省略则使用 `db` 数据库自身旁声明的库 |
| `max_distance` / `strong_distance` / `margin` / `min_shared` | 仅 `mash` 阶段：接受规则，见 [Mash 阶段](#mash-stages-the-genomes-nearest-labelled-reference) |
| `primers` / `max_mismatches` / `max_edits` / `rules` / `report_all_products` | 仅 `pcr` 阶段：引物集与有序细化规则 |
| `sets` | 仅 `kmer` 阶段：`{"set": ..., "phenotype": ..., "min_fraction": ...}` 映射 |

## 构建与安装（`<datadir>/<name>`）

复合数据库**就是**数据库：一个文档规划多个面板，因此与其他数据库一样创建、列出
和寻址：

```console
$ gspec db build NAME -C cje_penner.json          # 校验 + 复制（含引物边车）
~/.local/share/gspec/db/<name>/composite.json
$ gspec db list
cje_penner	marker_a(db:cje_hs_marker), …, pcr(pcr:primers)
$ gspec screen -d cje_penner -t 16 -j 8 *.fna
```

布局（每个复合数据库一个目录，所以相对引物文件可随行）：

```text
<datadir>/<name>/composite.json
<datadir>/<name>/<primer files>
<datadir>/<name>/<sketch library>/   # mash 阶段：mash.json、sketch 与标签表
```

`gspec db build NAME -C composite.json` 校验文档，将其作为 `composite.json` 复制
安装，并把文档引用的每个相对引物文件与相对 sketch 库一并复制，同时检查每个
`kind: "db"` 阶段的数据库已安装（`pcr` 阶段的 `db` 是标签而不是数据库；`mash`
阶段只有在未自带 `library` 时才指向数据库）。`--force` 替换已有数据库，改名使用
`gspec db rename OLD NEW`，按名字用 `gspec screen -d NAME` 调用。

### 自包含 bundle（`--bundle`）

复合数据库经常需要交给别人，而它引用的面板才是随行内容的主体。`--bundle` 把这些
面板复制进来并固定 `db_root`，因此在没有任何其他数据库的机器上也能运行：

```console
$ gspec db build NAME -C cje_penner.json --bundle
$ find ~/.local/share/gspec/db/cje_penner -maxdepth 2 -type d
…/cje_penner
…/cje_penner/dbs
…/cje_penner/dbs/cje_hs_marker
…/cje_penner/dbs/cje_cps_locus
```

```json
{"schema": "gspec.composite/1", "name": "cje_penner", "db_root": "dbs", "stages": [ … ]}
```

复合数据库目录因此包含 `composite.json`、其引物边车、清单，以及（`--bundle` 时）
`dbs/`。把整个目录复制进 datadir——或者用 `-D` 指向包含它的目录——就够了。

阶段 `db` 的解析顺序：先找 bundle 内的 `dbs/<name>`，再找 datadir。把目录复制到
任何地方、用空 datadir 运行，结果完全一致（与已安装数据库逐字节验证）。`db_root`
必须是相对于文档的路径且不能向上穿越。

`mash` 阶段的相对 `library` 与引物文件一样随行：其 `mash.json`、sketch 与标签表
复制进 `<name>/<library>/`，所以文档中的相对路径在安装后仍可解析。没有 `library`
的 `mash` 阶段读取其 `db` 数据库旁声明的库；`--bundle` 会复制该数据库目录，但不会
复制其 `mash.json` 指向外部路径的 sketch 文件——请给这类文档写绝对路径，或把库复制
进来并用相对路径命名。

打包**不是**把数据库合并成一个：各层（tier scheme、PCR 阶段、冲突规则、逐阶段
证据）都保留，只是分发单元变成一个目录。

## 运行过程

1. **按数据库分组。** 命名同一数据库的阶段共享一次筛查运行，所以带
   `tier_a`/`tier_b`/`tier_c` 的位点数据库只比对一次、分型一次（三个阶段一次比对）。
   cluster 阶段只在门槛覆盖不同时才重新筛查。`mash` 阶段不做筛查——它读取 sketch
   库——所以只由 mash 阶段组成的复合数据库完全不做比对。
2. **筛查。** 每个阶段的数据库通过与 `gspec screen` 相同的路径筛查，因此其自身
   `screen.json` 默认值（包括 `gspec.screen/2` 证据模型：`coverage: "union"`、
   `dedup: "subject"`、`min_aligned_len`）以及数据库旁声明 `mash.json` 时的 mash
   初筛都会生效（邻居行随表进入分型阶段；见[分型方案](./typing.zh.md)）。
3. **分型。** 基因数据库通过其 typing 文档逐文件判定；cluster 数据库已由筛查本身
   判定（`gspec.cluster/1` 或 `/2`），复合流程直接读取该 scheme 的判定。
4. **融合。** 阶段按文档顺序访问，第一个被接受的判定获胜。复合文档不包含阈值或
   表型逻辑——它只决定哪个阶段的判定获胜并保留每个阶段的证据。

## 为什么不合成一个数据库？

三个结构性原因：

- **一个数据库是一种引擎、一种输入类型。** 基因数据库是 blastn 扫描 FASTA 面板；
  cluster 数据库是 minimap2 扫描注释位点。在一个数据库中融合两者意味着混合引擎
  或不兼容的证据模型。
- **cluster 规则没有位点作用域。** `cluster_match` 对每条规则都评分报告的**最佳
  位点**，无法说"只评估 HS4c 参考"，逐 tier 的特异性属于基因数据库加 `best_hit`。
- **回退需要顺序。** 基本原语（`cutoff`、`ambiguity_margin`、`compose`）只在单个
  scheme 内部排序。"先标记、再 tier、否则不可分型"是跨 scheme 与数据库的顺序——
  这正是复合文档声明的内容。

## PCR 阶段：用扩增检测细化判定

`kind: "pcr"` 阶段是复合流程的细化层。它不从零判定：它运行模拟 PCR
（`gseek.ispcr`，纯标准库——不需要 exonerate 或 ipcress），并覆盖级联判定（检测
具有权威性）或把复杂型别括进亚型。全部声明化：引物集、错配预算与有序规则。

```json
{"name": "pcr", "kind": "pcr", "db": "primers", "tier": "PCR",
 "primers": "cje_penner_primers.json", "max_mismatches": 2,
 "rules": [
   {"products": [{"name": "HS55_target", "min_size": 300, "max_size": 400}],
    "set": "HS55"},
   {"when": ["HS4c"],
    "products": [{"name": "HS4B_target", "min_size": 625, "max_size": 680}],
    "set": "HS4c (HS16/64)"}
 ]}
```

| 字段 | 含义 |
|---|---|
| `primers` | `gseek.primers/1` JSON 或 TSV 表（`name`、`forward`、`reverse`，可选 `min_size`、`max_size`、`max_mismatches`）；相对路径按复合文档所在目录解析 |
| `max_mismatches` | 每条引物的替换预算（引物表中可按对覆盖） |
| `rules` | 有序规则；第一条适用者获胜，模拟已发表检测的 if/elif 级联 |
| `rules[].products` | 每个列出的产物都必须在自己尺寸窗口内扩增 |
| `rules[].when` | 只对基础型别匹配的判定生效（`HS4c (HS4 … complex)` 匹配 `"HS4c"`）——括号细化 |
| `rules[].set` | 字面新表型，保留括号 |
| `report_all_products` | 扫描整组引物寻找证据，而不是只扫描规则命名的引物对（默认关闭：减少全基因组扫描） |

语义说明：

- **默认只扫描规则命名的引物对**，所以 30 对参考面板只付出规则实际使用的 7 对的
  运行时间。
- **PCR 阶段不会凭空创造判定**：没有匹配产物时，级联的判定、tier 与阶段保持不变，
  `EVIDENCE` 显示 `pcr=-`。
- **判定的证据可审计**：`EVIDENCE` 渲染为 `pcr=HS55_target(334bp)`。
- **`when` 按基础型别把关**，括号规则不会错误作用在无关判定上，括号判定保留检测的
  阶段/tier（`PCR`）。
- **仅替换错配**：引物匹配允许每条引物 `max_mismatches` 个替换；含 indel 的引物
  位点（ipcress 会比对）未建模。

## 阶段类型：一个方案可以混合的方法

复合文档是一份**分析方案**：有序证据阶段，每个阶段一种方法，融合成一个判定。目前
可用五种方法族，文档可自由组合：

| `kind` | 方法 | 引擎 | 贡献的证据 |
|---|---|---|---|
| `db`（gene） | 标记/等位基因面板 | blastn（+ `gspec.screen/2` 覆盖度模型） | 逐基因覆盖度/一致性 → `weighted_genes` / `exact_set` / `best_hit` |
| `db`（cluster） | 全位点分型 | minimap2（asm20） | 位点覆盖度/一致性 + key genes/k-mers → `cluster_match` |
| `kmer` | 无比对 k-mer 基底 | 无（纯 Python，进程并行） | 差异 k-mer 集命中比例 → 表型 |
| `pcr` | 模拟 PCR | `gseek.ispcr`（纯标准库） | 每对引物的产物尺寸 → 覆盖/亚型括定 |
| `mash` | 带标签参考基因组的 sketch 库 | `mash dist`（MinHash，无比对） | 最近标签 + mash 距离 → 表型，或平局则延后 |

`kmer` 阶段读取数据库的 `gspec.kmerdb/1` 边车（与 `spn_sero` 用于 SNP 级配对的
同一基底），并声明式地把集合映射到表型：

```json
{"name": "snps", "kind": "kmer", "db": "cje_cps_kmer", "tier": "K",
 "sets": [{"set": "HS4.diff", "phenotype": "HS4c (HS4/13/43/50/62/65 complex)",
           "min_fraction": 0.5}]}
```

同一方案因此可以按符合检测实现的顺序读取 blastn 标记、blastn 位点、minimap2 位点、
k-mer 集合、PCR 产物与全基因组 sketch。

## 实战配方：*C. jejuni* Penner（`cje_penner`） {#cje-penner}

> **专门协议教程：**[空肠弯曲菌 Penner 分型 —— `cje_penner`](./cje_penner.zh.md)
> 详细说明复合设计的理由、各 stage 的含义与接受规则、Poly 2015 PCR 括号规则表、
> 结果列解读、使用方法和限制。

wheel 自带一个现成配方的复合数据库 `cje_penner`（`src/gspec/data/dbs/cje_penner/`）：
`cje_cpsv2` 提供保守的全位点类别，`cje_cps` 是位点不可分型时的回退，Poly 2015 多重
PCR 引物（CjejuniTyper 第 4 步使用的同一引物表）为成功位点判定加上括号。无需下载：
复合数据库与其两个面板在首次使用时从 wheel 物化。

```console
$ gspec db setup -d cje_penner        # 可选：立即安装配方与面板
$ gspec screen -d cje_penner assembly.fna -f json
```

文档分为三层：

```json
{"schema": "gspec.composite/1", "name": "cje_penner",
 "fallback": "untypeable (atypical/novel CPS locus or non-jejuni)",
 "stages": [
   {"name": "locus", "db": "cje_cpsv2", "scheme": "penner_cps_v2", "tier": "A"},
   {"name": "amplicon", "db": "cje_cps", "scheme": "penner_cps", "tier": "AMP",
    "require_confidence": "high"},
   {"name": "pcr", "kind": "pcr", "db": "primers", "tier": "PCR",
    "primers": "cje_penner_primers.tsv", "max_mismatches": 2,
    "rules": [
      {"when": ["HS4c"], "products": [{"name": "Mu_HS4B", "min_size": 625, "max_size": 680}],
       "set": "HS4c (HS16/64*)"},
      {"when": ["HS45c"], "products": [{"name": "Mu_HS32", "min_size": 400, "max_size": 440}],
       "set": "HS45c (HS32*)"}
    ]}]}
```

`amplicon` 阶段是**回退而非第二基础判定**：只有位点阶段没有判定时才被接受，结果
报告 `TIER=AMP`、`STAGE=amplicon`。它服务于草图组装中断裂或仅部分覆盖的 15–42 kb
CPS 位点；不覆盖成功的位点判定，也不增加复杂型别内部的解析度。物种鉴定仍在上游
（`gside`）：`lpxA` 是面板的扩增/质控对照，不是物种门槛。

代表性判定：

```text
HS4c (HS16/64*)     HS4c 位点上 HS4B PCR 阳性
HS45c (HS32*)       HS32 条带
HS45c (HS60*)       HS60 条带
HS15c (HS58*)       HS58 条带
HS1c (HS1/44*)      Poly 2015 HS1/HS44 条带（gspec 扩展）
HS5_31c (HS31*)     HS5/31 + HS15 条带
HS4c (…)            无括号条带；保留保守位点类别
HS15                仅扩增回退（位点不可分型）
HS64                仅扩增回退（HS4 位点断裂）
```

**FASTA vs FASTQ。** `cje_penner` 只接受组装：`gseek.ispcr` 需要序列，基础判定需要
15–42 kb 位点。短读长直接使用扩增子面板，处于扩增子水平：

```console
$ gspec screen -d cje_cps -1 R1.fq.gz -2 R2.fq.gz -f json
```

要从 FASTQ 得到 `HS4c (HS16/64*)`，先组装再走 FASTA 路径。`gspec db info -d cje_penner`
给出出处、引物表与注意事项；文档和引物边车随 `src/gspec/data/dbs/cje_penner/` 发货，
安装时放在复合数据库旁。

## Mash 阶段：基因组最近的带标签参考 {#mash-stages-the-genomes-nearest-labelled-reference}

`kind: "mash"` 阶段问的是不同问题：不是"哪个基因在那里"，而是"这个基因组是哪个
带标签参考基因组"。`mash dist` 将全基因组 MinHash sketch 与 sketch 库
（`gspec.sketchdb/1`：每个参考基因组一个 sketch，加一个标签表说明每个是什么——血清型、
序列型、物种）比较，无比对且运行时间不随库大小增长。这使它成为抗原级联的自然
**回退**，以及每次判定的廉价**证据列**。

```json
{"name": "near", "kind": "mash", "db": "sen_sero", "tier": "N",
 "max_distance": 0.05, "strong_distance": 0.002, "margin": 0.002, "min_shared": 0.5}
```

| 字段 | 含义 |
|---|---|
| `library` | sketch 库：`mash.json` 或其目录，按文档相对（安装时复制到旁边）或绝对路径解析。省略：读取阶段 `db` 数据库旁声明的库（`<db>/mash.json`）——普通 `gspec screen` 拿邻居行的同一个库 |
| `max_distance` | 最近标签的 mash 距离 ≤ 该值（默认 `0.05`）时成为判定；更远时仅为证据 |
| `strong_distance` | 距离 ≤ 该值（默认 `0.002`）时置信度 `high`；在它与 `max_distance` 之间为 `medium`。不得大于 `max_distance` |
| `margin` | 另一个标签的距离与最近者相差 ≤ 该值（默认 `0.002`）时判定为平局 |
| `min_shared` | 共享哈希比例低于该值（默认 `0.5`）的邻居不构成证据：少量共享哈希上的小距离意义不大 |

阶段判定遵循一条规则，三种结果：

- **近且唯一的邻居**——在 `max_distance` 内、无平局、共享哈希足够——就是判定：标签，
  `strong_distance` 内置信度 `high`，之外 `medium`，`score` 为 mash 一致性估计
  （`1 − distance`）。它像其他阶段判定一样进入级联，`min_score` 与
  `require_confidence` 照常适用。
- **平局**——第二个标签在 `margin` 内——读作 `A or B`，置信度 `low`，级联永不接受，
  由下一阶段决定。双胞胎与相变异共享基因组，sketch 无法区分，阶段如实报告而不是
  猜测。
- **过远或共享不足的邻居**读作其标签但置信度 `low`：仅为证据。远离库中所有参考的
  基因组（另一物种、污染组装）不命名任何东西。

标签仍会在 `EVIDENCE` 中显示（`near=Typhimurium(0.9990)`、
`near=Typhimurium or Typhimurium monophasic variant(0.9990)`），所以后续阶段做出的
判定也带着邻居的说法。

值得了解的语义：

- **每个基因组每阶段一次 `mash dist`**，无论库多大。`-t` 传给它，`-j` 个基因组并行
  运行，与 BLAST 阶段相同；不缓存，因为运行只需数秒而非比对的数分钟。
- **`scheme` 是 `mash`**，在证据映射中。阶段的 `db` 指名读取哪座数据库的库；自带
  `library` 时只是标签。
- **库是边车，不是面板**：`db fetch` 从不下载它。它位于所属数据库旁（内置 `sen_sero`
  自带其库，首次使用时解压到安装的数据库目录），或复合文档旁，标签就是阶段能叫出的
  词汇表——按血清型标注的库叫出血清型，按物种标注的库叫出物种。
- **它不同于 `db` 阶段的邻居行。** 声明 `mash.json` 的基因数据库会在筛选表中获得
  `mash__<label>` 行，其 typing 文档的 `neighbours` 规则只用来*补全*面板自身的
  判定（[分型方案](./typing.zh.md)）；邻居本身从不单独命名血清型。`mash` 阶段则会
  在规则内单独命名一个——这正是回退阶段所需的。

## 通过 `screen` 运行方案

已安装的方案也可作为数据库名访问：

```console
$ gspec screen -d cje_penner -t 16 -j 8 *.fna     # 融合分型结果
```

`screen` 拒绝为方案使用数据库专用选项（每个阶段的阈值都在文档中），并输出与
`gspec screen` 相同的表（`--format json` 下为 `gspec.composite_result/1`）。用
`gspec db build NAME -C FILE` 构建或替换方案，`gspec db list` 列出，`gspec db rename`
改名。

## 与 `gspec typing` 的关系

`gspec typing` 为单个数据库的筛选表分型，并按（文件, scheme）渲染一行。
`gspec screen` 编排多个数据库并在每个文件渲染一行。一个面板就能回答问题时用 `typing`，
需要多层证据时用复合数据库。

复合数据库命名的是*计划*而非面板：`screen -d <composite>` 端到端运行它。若想用同内容
的单面板替代，把各面板构建进一个数据库——那是以分层换取普通 `screen`/`typing` 组合。
