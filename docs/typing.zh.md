# 分型方案（typing）

分型文档（typing document）是数据库侧的评分规范，把筛查命中转换为表型判定——血清型、血清群、致病型。通过 `gspec db build --typing FILE` 安装后，该数据库即可对筛查过它的任何样本作出判定。本页面是 `gspec.typing/2` 的完整参考，外加一份实战手册（cookbook）：六个经调研的鉴定方案，全部编码为经过校验、自带测试的示例文档。

- 数据库侧机制（`--typing`、校验、manifest）见
  [数据库](./databases.md) 的 typing.json 一节。
- 判定输出文档（`gspec.typing_result/1`）见 [输出](./outputs.md)。
- 分型文档的 JSON Schema 用 `gspec schema typing` 打印。

## 两阶段判定工作流 {#two-stage-workflow}

基因类判定是两阶段流水线（权利方设计）：**`gspec screen` 检测基因，`gspec typing`
从结果中获得型别。**

```console
$ gspec screen contigs.fa --db eco_dec --format tsv --output result.tsv --quiet
$ gspec typing result.tsv --quiet
FILE	SCHEME	PHENOTYPE	FORMULA	GENES	CONFIDENCE	SCORE	RUNNER_UP	NOTES
contigs.fa	gb4789_6	EHEC	-	escV;stx2a;uidA	high	1.0000	EAEC (1.0000)	...
contigs.fa	risk_monitoring	EHEC	-	escV;stx2a;uidA	high	1.0000	EAEC (1.0000)	...
```

第一阶段是纯基因检测：typed 基因数据库与 untyped 的筛查输出逐字节相同——每种格式
都是冻结的 15 列 abricate 表。第二阶段读取一份或多份 gspec/abricate 筛查结果表
（TSV 或 CSV），从所有行共享的 `DATABASE` 列解析数据库，把每个 `(FILE, GENE)` 折叠
为其 `(%IDENTITY, %COVERAGE)` 最佳的行（并列时首行获胜——与报告命中原有的逐基因
折叠一致），再对该 FILE 的基因评估数据库的 `typing.json`。

`gspec screen --format json` 生成的文档（`--output FILE` 以 `.json` 或不可识别后缀结尾时
也会写出该文档）也可以直接输入，而且这是**抗原面板**推荐的输入形态。抗原参考序列按设计就高度相似（`fliC` 的 `e,h` 与 `e,n,x`、`fljB` 的 `1,2`
与 `1,2,7`），因此某个族的比对分可能落在文档的 `margin` 之内，而正确的等位是第二名。
面板的 screen 默认值打开了 `allele_sketch: true`：为每条命中锚定一个与比对无关的分数
——该命中基因组窗口的 k-mer 与每个参考**等位**的包含度——JSON 报告以 `sketch_pct` 携带。
TSV 表格看不到这个分数（15 列已冻结），所以 `gspec typing results.json` 会用 sketch
裁决 margin 内的平手，而 `gspec typing results.tsv` 仍会将其放宽为候选列表。sketch
也无法分开的平手仍然是平手：候选保持可见。表格的冻结列仍携带命中的位点
（`SEQUENCE`/`START`/`END`/`STRAND`），因此把同一个物理鞭毛基因排除在两个 H 族之外的
相位保护，对表格与 JSON 文档同样生效。以下四条规则裁决单凭分数分不清的情况。

1. **某个族以近乎相同（≥ 98% identity）命中的位点就是该族的基因。** 另一族在此处的
   命中是鞭毛蛋白保守中段的交叉反应，无论命名的是哪个抗原都要让位。若两个族在同一
   位点都过了这条线，则完整的基因拥有该位点，另一族只覆盖其参考序列一部分的命中要
   让位——一个基因不可能一半嵌在另一个基因里面——除非该部分命中的一致性整整高出一个
   点，那才是它所属族的基因被组装打断的情形。在 8 株 Paratyphi B var. Java 上，`fljB`
   `l,v` 以 98.23% identity、52.63% 覆盖完全落在完整的 `fliC` `b` 之内，却占得了第二
   相，使这些菌株被判为 Wien（`1,4,12,[27]:b:l,v`）；抗原工具都找不到第二相基因
   （实为 `1,4,[5],12:b:-`）。
2. **近乎相同但未被首尾覆盖的命中——被组装切断在多个 contig 上的基因——按其显示的
   identity 排名**，95% identity 的全长交叉反应无法压过它。
3. **解释参考序列较少的命中，只有明显（整整一个点）比覆盖最完整的候选一致性更高时才
   保留 identity 排名，且覆盖差必须真实存在（5 个点）。** 这个候选是族内最宽的覆盖度，
   以及与它相差不超过覆盖差的命中里一致性最高的那一条——而不是覆盖最宽的单条命中：
   在 Bristol 参考株上，一条 `1,2` 交叉反应覆盖 98.25%、identity 96.49%，比真正的
   `1,7`（99.57%）多覆盖 0.03 个点；以它为标准，一条以 98.96% identity 覆盖保守中段
   74.70% 的 `e,n,z15` 参考就被算作"一致性更高"。在分歧处截断的搜索会让交叉反应在
   真实等位基因自己的位点上得到 100% identity，却只覆盖其参考序列保守的 64%。
4. **完全低于覆盖度下限的命中（文档的 partial 规则）是否保留 identity 排名，只看它自身的
   数字。** 族内没有完整命中时，它自身必须近乎完美：一致性不低于 99.5%。旁边有完整命中
   时，它必须领先对方——近乎完美时领先整整一个点，否则领先五个点。低于此线，它就是一个
   "在半个位点上带着高一致性的交叉反应"：在单相 Typhimurium 变异株上，`fljB` `1,7` 以
   97.72% identity 覆盖 46%，比一致性 94.63% 的 `1,2` 交叉反应高出三个点，于是给基因组
   安上了一个它并不具备的第二相。在 18,970 株 RefSeq 组装上，一致性在 95–99.5% 之间的
   部分命中有 55 次命名抗原，其中 13 次正确；不低于 99.5% 的 94 次中有 90 次正确。
   低于这条线却领先完整命中 1–3.5 个点的，17 次中一次都不对；领先 5 个点及以上的，
   2 次中 2 次都对。近乎完美的部分命中在完整命中面前也没有豁免：领先不足一个点而由此
   决定了抗原的 5 次中，只有 1 次对（`i` 覆盖 49–59%、旁边是 `r`，把一株 Heidelberg 和
   两株 Infantis 判成了 Typhimurium 和 Oritamerin）。

一个抗原有若干条参考序列同分时——一致性排名让一个只覆盖 78% 的基因与一个覆盖 96% 的
基因得分完全相同——以展示参考序列最多的那条命中作为它的证据，与参考序列的先后顺序无关。
按基因顺序记录时（实测），一株 Typhimurium 上某条 `1,2` 参考以 100% identity、78% 覆盖
成了该抗原的证据，完整命中守卫便把这个抗原读成只观察了一半的基因，一个 99.18% identity、
95.92% 覆盖的 `1,5` 交叉反应趁机命名了这一相（`1,4,[5],12:i:1,5`，Lagos）。

规则 3、4 判断的是单条命中，抗原则取过关命中中最好的那一条——而不只是守卫之前得分最高的
那一条。被截短的命中按 identity 排名，往往是它所属抗原得分最高的参考；以前因为这条命中
给整个抗原降分时，会把这个抗原自己的完整命中一并丢掉。在一株 RefSeq Heidelberg 基因组上，
`1,2` 有一条参考 100% identity、覆盖 93.29%，另两条 99.94% identity、覆盖 100%：按第一条
记录，又因为解释得不如首尾覆盖、99.88% 的 `1,2,7` 多而被降分，得分 0.9329，这一相读成
`1,2,7`，基因组未能定名。两处改动之后，在 18,970 株 RefSeq 组装上有 24 株判定变化——
19 株去掉了一个同属假象的近平局，从 `medium` 升为 `high`；2 株按其最宽命中的
identity × 覆盖度从 `high` 降为 `medium`；3 株改名——而 124 株保藏菌株和 1,124 株本地
基因组的判定一个不变。

O 族对表格另有一条平手裁决：经 sketch 裁决后仍然平手的候选中，完整的较长基因（真正的
`wzx`/`wzy`）胜过较短的交叉反应旁系同源基因——但**只在两条命中落在同一个基因上时**，
因为这时较长的参考展示的是该基因的更多部分。落在两个不同基因上时，每条命中都是各自
基因的全部，长度只是位点本身的长度（`wzx` 基因约 1.1 kb，`wzy` 约 1.5 kb）：实测一株
O:11 参考菌株，一条 O:11 参考以 100% 一致、1,080 bp 命中，却输给了 6 kb 之外另一个基因
上 99.72% 一致、1,445 bp 的 O:6,7 参考。两个基因之间的调和同理：二者指向不同血清群时，
由更匹配的那条命中决定；差距在裕度之内则两个名字都保留，交给区分基因裁决（一株
Senftenberg 参考菌株：E4 以 100% 一致、1,191 bp 命中，E1 为 99.87%、1,539 bp）。截断的
命中不参与——被截断的参考序列的长度说明不了 contig 上那个基因的长度（一个 99.50%
identity、覆盖 52% 的 F 参考领先于一个 100% identity、覆盖 55% 的 C1 参考，使一株
Rissen 读成 O:11）。

公式表同时也是"**某个抗原属于哪个相**"的依据。在 `sen_sero` 公式表列出的抗原里，46 个
只出现在第一相，8 个只出现在第二相（`1,2`、`1,5`、`1,6`、`1,7` 及其变体、`z53`、
`z57`），13 个两相都可能出现（`e,n,x`、`e,n,z15`、`k`、`l,w`、`z10`、`z35`、`z39`
等）；没有任何一行在两个相里是同一个抗原。`coverage: "union"` 的筛查在把一条参考的比对
块加起来之前，也按同一张表来判断（见[筛查](./screen.zh.md)）：某条参考的抗原如果从未出现
在它所属族的那个相里，它在那相就什么也命名不了——SISTR 的 fljB 库里有 46 条这样的参考，
标着 `l,v`、`l,z13`、`l,z28`。

reads 模式的表也可以直接输入：`gspec screen --r1/--r2 ... | gspec typing` 会折叠
`#SAMPLE`/`BREADTH%` 表，以 `#SAMPLE` 作为 FILE 键、breadth 作为覆盖度，并跳过
`--all-genes` 加入的 `PRESENT=no` 行。reads/1 不携带一致性，因此无法检查 identity
下限，gspec 仅按 breadth 判定；如果方案依赖一致性（例如等位基因探针），请传入非零的
`--min-identity`，让表带上 reads/2 的 `IDENTITY%` 列，从而执行每条规则的
`identity_floor`。

两个阶段也可以直接经管道衔接——规范一行式：

```console
$ gspec screen 1.fna --db eco_dec --quiet | gspec typing --quiet
```

只要 stdin 不是终端（管道或重定向），`gspec typing` 就从 stdin 读取结果表；在终端
下裸调用仍然打印帮助。显式 `-` 标记——`gspec typing -`——即使挂着终端也从 stdin
读取，直到 EOF；`-` 与文件参数混用是用法错误（v1 只取其一，stdin 或文件，不可兼得）。
管道输入的 JSON `source` 渲染为 `["-"]`。

多文件 `gspec screen` TSV/CSV 运行会在每个已完成的非空文件（最后一个除外）之后写入
`# gspec: file-end` 边界注释；单文件运行与 `--compat abricate` 从不写它。`gspec typing`
逐行解析 stdin，因此该文件的 TSV 判定在边界到达时立即输出，不必等到 EOF（没有边界的
流仍在 EOF 折叠，与文件输入完全一致）。TSV 与 CSV 按文件流式输出；JSON 与 Markdown
是单一文档，在结束时渲染。

用法：`gspec typing RESULT.tsv [RESULT2.tsv ...] [-D datadir] [-f tsv|csv|json|md] [-o FILE]
[-l en|zh] [-s NAME ...] [-q]`，或如上经管道输入（`-` 为显式 stdin）。显式 `--format`
始终优先；否则 stdout 默认 tsv，`--output` 文件按后缀选择格式（`.tsv`、`.csv`、`.md`；
`.json` 或不可识别后缀写 json）。多 scheme 数据库默认评估所有 scheme；`--scheme NAME`（`-s NAME`，可重复）用于只渲染指定
的 scheme：例如 `gspec typing result.tsv --scheme risk_monitoring` 只输出 `eco_dec` 的
食品安全监测方案，而 `--scheme gb4789_6 --scheme risk_monitoring` 按数据库声明的顺序
输出两者（内部仍评估全部 scheme，因此 compose scheme 可以正常解析；未声明的名字以
`TYPING_UNKNOWN_SCHEME` 退出码 5 失败并列出可用 scheme）。可用
`gspec db info -d eco_dec` 查看数据库的 scheme 列表（TSV 中为 `SCHEME` 行，JSON 中为
`schemes` 字段）。默认 TSV 按 (FILE, scheme)
一行，列为
`FILE`、`SCHEME`、`PHENOTYPE`、`FORMULA`、
`GENES`、`CONFIDENCE`、`SCORE`、`RUNNER_UP`、`NOTES`——歧义判定的表型（与 runner-up）
渲染为 `-`，候选对写入 NOTES；`FORMULA` 在血清型判定上给出抗原式，其他 scheme 为 `-`；
`GENES` 紧跟其后，列出该 FILE 的 present 基因名
（排序后、`;` 串接），且在该 FILE 的每个 scheme 行上重复——即驱动该判定的命中，
一目了然。对排序抗原面板（`gspec.serotype/2`，如 `sen_sero`），present 指每个
抗原家族一个代表性胜出等位基因（`o_C2-C3;h1_d__31;h2_1_2__79`，与逐家族备注点名的
等位基因相同）——而非一个位点交叉命中的上百个兄弟等位基因。
`tsv`（stdout 默认）与 `csv`（其逗号拼写）输出同样的九列表；`json` 输出
`gspec.typing_result/1`（完整分数分解外加同样的逐文件 `genes` 列表；
`gspec schema typing_result`）；`md` 在标明数据库与来源表的 frontmatter 下渲染同样的
九列表。类型化错误：`DATABASE` 值混杂为 `DATABASE_MISMATCH`，无数据行的表为
`TYPING_NO_DATA`（要评估的数据库只能从数据行得知），无 `typing.json` 的数据库为
`TYPING_NO_SCHEME`，未声明的 `--scheme` 名为 `TYPING_UNKNOWN_SCHEME`，基因簇数据库为
`TYPING_CLUSTER_DB`——基因簇判定不经过该命令。

`SCHEME` 是 typing 文档声明的 **scheme 名，不是数据库名**：每个 (FILE, scheme) 一行，
因为一个数据库可以声明多个 scheme（`eco_dec` 声明 `gb4789_6` 与 `risk_monitoring`；
`sen_sero` 只声明一个 `serotype`）。数据库在 JSON 文档的 `db` 字段与筛查表的
`DATABASE` 列里，一次调用内恒定。

血清型判定的 `PHENOTYPE` 对肠道亚种（*S.* enterica subsp. enterica）是血清型名
（`Kapemba`，与 SISTR、SeqSero2 输出的裸名一致），对其他亚种是 Kauffmann-White 抗原式
/罗马数字（`IIIb 47:l,v:-`，这些行大多没有血清型名）。筛查的差示 k-mer 签名以合成的
`subspecies_<name>` 行给出亚种判定，分型再将其与抗原式结合，使非肠道亚种使用各自的抗原式行。
`FORMULA` 对所有亚种都给出观测到的
`O:H1:H2`：WHO 表能唯一确定数字 O 时写数字（`D1` → `9,12`）；联合键唯一确定一个血清型时写
该血清型自己的 KW O 式（`B:l,v:e,n,z15` → `4,[5],12`，保留括号）；联合键对应多个 O 式不同的
血清型时保留群字母（Litchfield/Pakistan、Hindmarsh/Bovismorbificans）——回填双胞胎中任一个的
O 都是猜。`oafA` 只作为备注报告（`O:5 may be positive`），不改写表里的 `[5]`。正式命名：肠道
亚种为 `Salmonella enterica subsp. enterica serovar <PHENOTYPE>`，其余亚种为罗马数字加抗原式
（`Salmonella enterica subsp. diarizonae 47:l,v:1,7`）。

血清型名默认使用英文。`--serovar-lang zh`（别名 `--lang zh`）按面板可选的
`serovar_names_zh` 对照表输出简体中文名——内置 `sen_sero` 携带 gspec 整理的对照表
（`scripts/salmonella/serovar_names_zh.tsv`，覆盖面板全部 1,534 个有名称的血清型及变种：
`Typhimurium` → `鼠伤寒`、`Enteritidis` → `肠炎`、`Heidelberg` → `海德堡`）。本地化覆盖
`phenotype`、`runner_up`、`ambiguous`、`neighbours` 标签以及 `notes` 中出现的血清型名，
对 TSV、JSON、Markdown 一致生效；备注其余英文说明与未收录名称保持英文。默认 `en`
与不传该参数时逐字节相同，`gspec.typing_result/1` 的字段结构不变。
`--serovar-lang` 对非血清型 scheme 和 cluster JSON 不生效（后者的判定已生成，不带
面板名称表）。

肠道亚种表里有一个没有血清型名的公式由面板命名：`1,4,[5],12:i:-`，即 Typhimurium 的单相变异株，
报告为 `Typhimurium monophasic variant`（SeqSero2 只打印公式；RefSeq 的标签和 SISTR 都写作
`Typhimurium`）。这个改名写在 `import_upstream.py` 的 `SEROVAR_RENAMES` 里，并同步到面板中所有
以该名字为键的地方，因此为这一行写的 oafA 检查仍然生效；`FORMULA` 列不因改名而变化。

**基因簇例外。** 基因簇数据库的判定保持集成在 `gspec screen` 内：其判定单元是最佳
*位点* call，只有 minimap2 基因簇引擎能算。紧凑的 cluster TSV 不是基因表，也没有
重新判定所需的 scheme 元数据；请使用 cluster JSON：`gspec typing result.json` 可读取
`gspec.cluster/2` 或 `gspec.locus_map/1`，把已经算好的 phenotypes 渲染成
`gspec.typing_result/1`，不重新运行比对。筛查 typed 基因簇数据库会直接注释簇文档——单 scheme 数据库注释 `gspec.cluster/1`（仅限 typed 的 TSV
`PHENOTYPE` 列、JSON/MD 中的 `best.phenotype` + `best.phenotype_detail`），多 scheme
数据库渲染 `gspec.cluster/2`（每个 scheme 一个 call 装进 `phenotypes` 映射，TSV 为
每方案的胜出位点证据列）。数据库 profile 还可以保留同家族 fallback 证据，并在
cluster/2 的 `phenotypes` 中给出 `locus_status`（`known` / `unknown_locus` / `none`）
和 `locus_confidence`（`typeable` / `untypeable`），从而区分 Kaptive 风格的
`Typeable unknown (KLUxx)` 与“完全没有 locus”。

## 一份文档，两个引擎

`gspec.typing/2` 文档是一组命名的 **scheme**；每个 scheme 是一组 **rule** 加上作用于
这些规则的判定阈值：

```json
{
  "schema": "gspec.typing/2",
  "schemes": [
    {
      "name": "serogroup",
      "rules": [ /* 每个候选表型一条 rule */ ],
      "cutoff": 0.9,
      "ambiguity_margin": 0.05,
      "fallback": "NG"
    }
  ]
}
```

由哪个引擎评估文档取决于数据库类型：

| 数据库类型 | 输入 | 引擎 | 判定出现的位置 |
|---|---|---|---|
| **gene（基因）** | 标记 FASTA | blastn 基因路径 | 对筛查结果运行 `gspec typing`：`gspec.typing_result/1`（JSON）与九列 TSV/MD 表 |
| **cluster（基因簇，单 scheme）** | GBK/GFF 位点 | minimap2 位点路径 | 集成在 `gspec screen` 内：`gspec.cluster/1` 的 `best.phenotype` + `best.phenotype_detail`，以及仅限已分型数据库的 TSV `PHENOTYPE` 列 |
| **cluster（基因簇，多 scheme）** | GBK/GFF 位点 | minimap2 位点路径 | 集成在 `gspec screen` 内：`gspec.cluster/2` 的 `files[].phenotypes`（每个 scheme 一个 call，compose 由兄弟 scheme 渲染），以及每方案的胜出位点证据 TSV 列 |

按类型区分的两条硬约束：

- **基因数据库**只评估 `weighted_genes` 与 `exact_set` 规则（不存在位点可供
  `cluster_match`/`learned_linear` 使用）。
- **基因簇数据库**按 scheme 数量在两份契约中二选一：恰含**一个** scheme 的文档
  （单方案 `gspec.typing/2` 或 `/3` 文档）渲染字节冻结的 `gspec.cluster/1`——每个文件一个
  表型槽位，`best.phenotype`；含**多个** scheme 的文档渲染 `gspec.cluster/2`：
  每个 scheme 都给出判定（即使没有最佳位点 call，scheme 也照常评估，fallback
  始终渲染），每个文件携带按文档顺序以 scheme 名为键的 `phenotypes` 映射，
  `best` 不再带表型字段，TSV/CSV 的列由方案文档派生：compose 方案的取值列在前
  （`SEROTYPE`），随后每个非 compose 方案携带其判定列与胜出位点的证据列
  （`<SCHEME>_LOCUS/_COVERAGE/_IDENTITY/_PRESENT/_PARTIAL/_MISSING`，`o_group` 的
  证据前缀缩短为 `O`），无胜出位点的判定渲染为 `-``/2` 构建保证基因 id 全局唯一：跨位点重复的
  `/gene` 名在构建时解析为其 `/locus_tag`，没有空闲 locus_tag 时解析为
  `locus:id@start`。单个 compose-only scheme 无法解析（其占位符必须引用一个
  非组合兄弟 scheme），因此 scheme 数量本身就是契约判据。

## rule 与 scheme 原语

每条 rule 由其 `model` 判别。完整细节见 `gspec schema typing`；这里是工作参考。

### rule 模型

| 模型 | 打分 | 关键字段 |
|---|---|---|
| `weighted_genes` | 基因存在计分求和，按正权重总和归一到 [0, 1] | `weights`、`negative`（存在时反向计分）、`identity_floor`（必填）、`coverage_floor`（可选）、`require_any`（任一不满足则整条规则归零） |
| `exact_set` | 当且仅当每个 `requires` 基因都在、`requires_any` 非空时其中至少一个在、且每个 `excludes` 基因都不在时为 1.0，否则 0.0 | `requires`、`requires_any`（任一满足门控）、`excludes`、阈值默认 90/90 |
| `cluster_match` | 对覆盖最佳的位点做加权 coverage + identity + key genes 组合分，各分量带阈值；可选的 `alignment` 按匹配参考碱基 × key-gene 比例 / `scale_bp` 排序（Kaptive 风格，较长的位点优先） | `coverage{weight,floor}`、`identity{weight,floor}`、`key_genes{weight,genes}`、`alignment{weight,scale_bp}` |
| `learned_linear` | 命名特征的加权求和加 bias 过 sigmoid | `features`（`gene:<id>:<cov\|ident\|present>`、`cluster:<locus>:<coverage\|identity>`）、`weights`、`bias`、`trained_on` |

基因对 `weighted_genes`/`exact_set` "算作存在"，要求其最佳存活命中（基因簇路径上则是
gene call）清过该规则的阈值。`cluster_match` 规则的 `coverage + identity` 权重之和请
保持在 cutoff 以下：应当由 key genes 决定胜负，这样完整覆盖但缺 key genes 的位点无法
窃取判定。

### scheme 字段

| 字段 | 含义 |
|---|---|
| `name` | `[a-z0-9_]+`，文档内唯一；判定输出以它为键 |
| `cutoff` | 最高分规则必须达到才判定，否则走 fallback |
| `ambiguity_margin` | 第一名与第二名的分差必须达到，否则判定为 `ambiguous`（表型为 null，列出前两名） |
| `fallback` | 低置信度输出字符串（`NT`、`NG`、`OUT`、`KUT` 等） |
| `locus_prefix` | 基因簇方案：只对 id 或源注释 label 以该前缀开头的位点打分并选择 fallback 证据（`OL`/`KL` 让合并的 O+K panel 保持家族独立） |
| `control_gene` | 门控：该基因缺失时 scheme 输出 fallback 并附 `control gene absent` 注记 |
| `unique_group` + `mixed_phenotype` | 组内多于一个基因存在时，调用 `mixed_phenotype` 并把这一对列入 `ambiguous`（混合感染信号） |
| `compose` | `"{o_group}:{k_group}"`：无规则的 scheme，在兄弟 scheme 判定后由其结果渲染——fallback 字符串原样流入，ambiguous 成分则产生携带其变体的 null 组合 |
| `compose_source` | `"phenotype"`（默认）或 `"winner_locus"`：compose 占位符取自兄弟 scheme 的表型判定，或（分子血清型列）取其胜出位点 id（无胜出位点时 `-`） |
| `notes`（规则级） | 原样呈现在获胜判定上的自由文本——警示、引文、标记 |

一个并列例外：涉及满足条件的 `exact_set` 的 1.0 并列按**声明顺序**裁决，而非
margin（标记表按构造互斥，并列意味着两行都命中，先声明者胜）。非 exact 并列保持
ambiguous。

## 实战手册（cookbook）

六份示例文档位于
[`tests/data/typing/schemes/`](https://github.com/indexofire/gspec/tree/main/tests/data/typing/schemes)，
每份配一个标记 FASTA 或 GBK 位点文件。每份文档都通过当前 schema 校验，
`tests/test_typing_schemes.py` / `tests/test_typing_schemes_cluster.py` 会构建每个夹具
数据库并断言下文的表型判定。**所有序列均为合成序列**——它们编码的是方案逻辑而非
策展内容；按各提供商的许可条款，真实策展是未来的工作。两个策展例外就放在它们
旁边：内置的 `lmo_sero` 面板（真实公共领域 INSDC 序列）与内置的 `cje_cps` 荚膜
面板（取自公共领域 INSDC 收录的扩增子），各自有独立测试模块，见下文头两节。

### 空肠弯曲菌 Penner 荚膜型 —— 内置 cje_cps 面板（基因库）

`cje_cps`（42 条记录）是更新版 Penner 多重 PCR 的荚膜部分，Poly 等 2015
（PLoS ONE 10(12):e0144349，CC0）：36 个扩增子 —— 每个已发表引物对的**实际 PCR
产物**，从论文标明的收录号中切片 —— 外加 `lpxA` 作为阳性对照（QC）的 `control_gene`。
47 个 Penner 血清型折叠为 35 个荚膜型，因此方案给出的是"型/复合型"：

| 判定 | 需要 | 说明 |
|---|---|---|
| `HS4 complex (HS4/13/43/50/62/65)` | `HS4A` | 六个血清型共享位点；单型区分需抗血清 |
| `HS4/13/64 (CG8486)` | `HS4B` | CG8486 参考；`HS4B` 也会出现在 HS16/HS64 中 |
| `HS16` / `HS64` | `HS4A`+`HS4B`+`HS52` / `HS4A`+`HS4B` | 只靠 HS52 带区分 |
| `HS5/31` | `HS5/31`+`HS45` | 共享 CPS 位点；HS45 带属非预期 PCR 产物 |
| `HS58` | `HS15`+`HS58` | HS15 带与 HS15 共享 |
| `HS32` / `HS60` | `HS32`+`HS45` / `HS45`+`HS60` | HS45 带加位点特异扩增子 |
| `HS6/7`、`HS8/17`、`HS23/36`、`HS33/35` | 各一个扩增子 | 设计上即复合型判定 |
| 其余各型 | 自己的扩增子 | 如 `HS2`、`HS3`、`HS10`、`HS41`、`HS45` |

规则为 `exact_set`（当且仅当列出的扩增子全部存在、其余全部缺失时得 1.0），一致性
下限 95、覆盖下限 90 —— HS5/31 规则的下限为 90，因为它的 HS45 带是分化扩增子。
`lpxA` 是前置门：缺失时判定为回退值并注明 `control gene absent`。回退值
`untypeable (atypical CPS profile or non-jejuni)`。

论文记录的每条注意事项都写在获胜规则的 `notes` 里（已声明的非预期扩增、HS1 的
607 与 610 bp 长度差异、复合型分组），因此一次判定自带限定条件，而不必回头翻论文。

### 李斯特菌血清群 —— 内置 lmo_sero 面板（基因库）

`lmo_sero` 是一个内置数据库：取自公共领域 INSDC 记录的 Doumith 标记，加上
`doumith_serogroup` 方案（`gspec.typing/2`）——与 LisSero 相同的五标记多重 PCR
语义，`prs` 为属级 `control_gene`，每条规则 95/95 阈值（Doumith 等 2004，J Clin
Microbiol 42:3819）：

| 判定 | requires | excludes |
|---|---|---|
| `IVb-v` | `ORF2819`、`ORF2110`、`lmo0737` | `lmo1118` |
| `IVb`（4b、4d 或 4e） | `ORF2819`、`ORF2110` | `lmo0737`、`lmo1118` |
| `IIb`（1/2b、3b 或 7） | `ORF2819` | `lmo0737`、`lmo1118`、`ORF2110` |
| `IIc`（1/2c 或 3c） | `lmo0737`、`lmo1118` | `ORF2819`、`ORF2110` |
| `IIa`（1/2a 或 3a） | `lmo0737` | `lmo1118`、`ORF2819`、`ORF2110` |

`IVb-v`——携带谱系 II `lmo0737` 盒的 4b 变体（Huang 2011 "unusual 4b"；FDA 4bV；
ST382/ST554 新发克隆）——声明在 `IVb` **之前**，使携带 `lmo0737` 的
ORF2819+ORF2110 谱式判给变体。大写基因名（`ORF2819`、`ORF2110`）在构建、筛检与
分型全程原样传递。两阶段使用，零网络（首次筛检时自动物化）：

```console
$ gspec screen isolates.fa --db lmo_sero --format tsv --output lm.tsv --quiet
$ gspec typing lm.tsv --quiet
FILE	SCHEME	PHENOTYPE	FORMULA	GENES	CONFIDENCE	SCORE	RUNNER_UP	NOTES
lmo_sero_iia.fa	doumith_serogroup	IIa	-	lmo0737;prs	high	1.0000	IVb-v (0.0000)	...
lmo_sero_ivb.fa	doumith_serogroup	IVb	-	ORF2110;ORF2819;prs	high	1.0000	IVb-v (0.0000)	...
```

fallback 为 `untypeable (4a/4c, atypical profile, or non-Lm Listeria)`；缺 `prs` 时
控制基因门触发（`control gene absent`）。已知局限以 notes 随判定输出：4b/4d/4e
共享所有标记、EGD-e 判为 IIc（Doumith 2004 原文记载）、ORF 标记的水平转移可能
伪造 IIb 谱式——详见数据库指南中的
[lmo_sero 一节](./databases.md)。

### 李斯特菌血清群 —— Doumith 表（基因库）

`doumith.json` + `doumith.fa`：Doumith 等 2004（J Clin Microbiol 42:3819）五标记多重
PCR 完整表——`prs` 作为 scheme 的 `control_gene`，`lmo0737`、`lmo1118`、`orf2819`、
`orf2110` 上各血清群一条 `exact_set` 规则：

| 血清群 | requires | excludes |
|---|---|---|
| `1/2a-3a` | `lmo0737` | `lmo1118`、`orf2819`、`orf2110` |
| `1/2c-3c` | `lmo0737`、`lmo1118` | `orf2819`、`orf2110` |
| `1/2b-3b-7` | `orf2819` | `lmo0737`、`lmo1118`、`orf2110` |
| `4b-4d-4e` | `orf2819`、`orf2110` | `lmo0737`、`lmo1118` |

fallback `NT`（4a/4c 与非典型谱式）。4b 规则携带警示注记，包括 4b*（IVb-v1）水平
基因转移陷阱：4b* 菌株获得了谱系 II 的 `lmo0737` 盒，不匹配任何朴素谱式，落入
`NT`——测试套件钉住了这一判定（J Clin Microbiol 2022, PMID 36472431）。

### 志贺菌 / EIEC —— ShigaTyper 语义（基因库）

`shigella.json` + `shigella.fa`：ShigaTyper（Wu 等 2019，Appl Environ Microbiol
85:e00165-19）的骨架，`ipaH_c` 为控制基因，各 wzx 变体接成一个 `unique_group`
（`mixed_phenotype: "mixed Shigella serotypes"`——ShigaTyper 的 "multiple wzx" 检查点
变成混合感染判定）。要点：

- **S. sonnei form I**（`Ss_wzx`/`Ss_wzy` 的 `exact_set`）声明在 **form II** 规则
  （`Ss_methylase` 的 `weighted_genes`）**之前**：抗原相变异的 form I 样本两条都拿
  1.0，exact 并列例外裁决为 form I。
- **S. dysenteriae 1** 要求 `Sd1_wzx` + `Sd1_rfp`，注记说明 rfp 阴性变异在完整
  panel 中需要自己的规则。
- **S. flexneri** 血清型转换是 `gtr`/`Oac` 上的精确集合（`2a`、`2b`、`3a`），外加
  `Y/novel` 兜底规则（`requires` Sf 基底、`excludes` 已列出的转换基因）——完整 panel
  下该规则会拆分为 Y 与 ShigaTyper 的 "novel serotype"。
- **EIEC** 近似 ShigaTyper 检查点 3：`exact_set` 要求 `EclacY` 并 `excludes` 豁免基因
  `Sb9_wzx`/`Sb15_wzx`；cadA 与 ipaB 质粒覆盖度细节作为未建模项写入注记。

### 脑膜炎奈瑟菌血清群 —— meningotype panel（基因库）

`meningotype.json` + `meningotype.fa`：`ctrA` 控制基因，每个血清群一条
`weighted_genes` 规则，基于 Mothershed 等 2004（J Clin Microbiol 42:320–328）的实时
PCR panel（`sacB`/A、`synD`/B、`synE`/C、`xcbB`/X、`synF`/Y，按 meningotype 工具的
命名）——W/Y 则通过 **EX7E 等位基因探针** `synG_EX7E_P` / `synG_EX7E_G` 以
`identity_floor` 99.5 判定（见下文）。fallback `NG`。

这是演示等位基因探针技巧的 cookbook fixture。生产用血清群数据库是 `nme_sero`；
它刻意不携带这些探针，而是输出一条 `NEXT STEP` 提示 EX7E 后续检查（见
[nme_sero.zh.md](./nme_sero.zh.md)）。

### 副溶血弧菌 O 与 K —— Kaptive 模式（基因簇库）

`vpa_ok.json` + `vpa_ok.gbk`：仿照 van der Graaf-van Bloois 等 2023（Microb Genom
9:mgen001007；16 个 O 与 71 个 K 血清型）的 Kaptive 数据库构建的 OAgc/CPSgc 样位点。
三个 scheme：

- `o_group` —— `cluster_match` 规则（coverage 0.55 / identity 0.25 / key genes 0.2，
  阈值 95/95），fallback `OUT`（O 不可分型）。`O3/O13` 规则编码合并标签：O3 与 O13
  位点含有相同的基因，无法按基因内容区分。
- `k_group` —— K 位点上同构，fallback `KUT`（K 不可分型）。
- `serotype` —— 记录 panel 输出形状的 `"{o_group}:{k_group}"` compose scheme。

vpa_ok 手册文档安装为**一个合并数据库**，渲染 `gspec.cluster/2`：每个文件对每个
scheme 给出判定（`o_group`、`k_group`，随后由原料渲染的 `serotype` compose——
一次扫描得到 `O3/O13:K6`），TSV 行把组合血清型放在最前，随后每个方案给出判定
与胜出位点的证据（`FILE SEROTYPE O_GROUP O_LOCUS O_COVERAGE ... K_GROUP K_LOCUS
K_COVERAGE ...`）。历史 `/1` 安装——用同一 GBK
各装一个 scheme 的**两个数据库**（`vp_o`、`vp_k`），恰是 Kaptive 分别发布 O 与 K
数据库的方式——依然完全有效：单 scheme 文档保持渲染字节冻结的 `gspec.cluster/1`，
当 O 与 K 判定分属不同流水线时拆分仍是首选。测试套件同时断言合并后的 /2 golden
（`cluster2_vp_o3k6`、`cluster2_vp_none`）与拆分后的 /1 判定（`O3/O13`、`K6`）。

### 合并的 Kaptive O+K panel —— `kpn_ok`、`kox_ok`、`aba_ok`（抓取时生成 typing 的基因簇库）

`gspec db fetch -d kpn_ok`（以及 `kox_ok`、`aba_ok`）在抓取时从下载的 Kaptive O/K
GenBank 文件生成双方案 `typing.json`（wheel 不提交 GPL 派生资产）。家族方案由
`locus_prefix` 限定：克雷伯菌为 `OL` 上的 `o_group` 与 `KL` 上的 `k_group`，`aba_ok`
为 `OC` 上的 `oc_group` 与 `KL` 上的 `k_group`。规则使用 Kaptive 风格的 `alignment`
分量（权重 1，`scale_bp` 为家族最长位点），配合 `cluster_match` 的 50/90
coverage/identity 下限和 0 权重的 key-genes：每条规则列出该位点的全部基因（同型姐妹
位点如 O2α/K2/K3 通过备选 `groups` 覆盖），因此按匹配参考碱基 × key-gene 存在比例
排序（等价于优先较长的、比对更强的位点），不完整组装仍能给出最佳候选；cutoff 0.01
让无证据位点留在 `OUT` / `KUT` fallback。源型别为字面 `unknown` 的位点（如 `KL106`，
Kaptive 未分配血清型）调用家族 fallback `KUT` / `OUT`，同时在位点完整检出时给出
`locus_status: unknown_locus` 与 `locus_confidence: typeable`；分子血清型仍给出位点名
（`OL2α.2:KL106`）。`cluster.json` profile 提供 `primary_secondary` 覆盖、
`fallback_evidence`、`min_gene_cov: 50`、`min_gene_id: 85`、
`secondary_alignments: 1000`、`secondary_ratio: 0.5` 以及 50/90 typeable 置信度。位点
id 使用 Kaptive 源注释位点名（`OL2α.2`、`KL24`、`OCL1`），`Extra genes:` 片段不作为
位点，因此一次筛查渲染 `gspec.cluster/2`：像 `vpa_ok` 一样先给两列 compose 结果——
`SEROTYPE`（如 `O2α:K24` / `OC1:K1`，来自表型判定）与 `MOLECULAR_SEROTYPE`（如
`OL2α.1:KL24` / `OCL1:KL22`，经 `compose_source: "winner_locus"` 取自胜出位点 id）——
随后是家族判定和证据列，以及与 Kaptive best-match 判定一致的 typeable/untypeable
置信度。

### 霍乱弧菌 O1/O139 与 Ogawa/Inaba（基因簇库）

`cholerae.json` + `cholerae.gbk`：位点 `wbe`（O1：`wbeV`、`wbeW`、`wbeT`）与 `wbm`
（O139：`wbmV`、`wbmW`、`wbfZ`），外加不可分型的 `wbc` 位点，两个 scheme：

- `serogroup` —— `cluster_match` 的 O1 / O139，fallback `non-O1/non-O139`。O139 规则
  的注记记录 **wbfZ 陷阱**：`wb*` 盒通过保守的 `gmhD`/`rjg` 交换接合点重组，环境血清
  群可能携带 O139 样盒从而使单基因 `wbfZ` 检测误报（Sozhamannan 等 1999，Infect
  Immun 67(10):5033-5040）——该规则改为以整个 `wbm` 位点为键。
- `subserotype` —— 通过 wbeT 等位基因探针区分 Ogawa/Inaba：**ogawa** = `wbeT` 上的
  `weighted_genes`，`identity_floor` 99.9（该决定因素是 wbeT 甲基转移酶中的单突变；
  Stroeher 等 1992，PNAS 89:2566；BMC Microbiol 2013, 13:173）；**inaba** = `wbeV`
  正向加 `negative` 中的 `wbeT: -2.0`（Inaba 的定义：wbeT 清不过等位基因阈值），并带
  Hikojima 注记——稀有、不稳定、无稳定参照，不可判定。wbeT 突变样本在 serogroup
  数据库上判 `O1`、同时在 subserotype 数据库上判 `inaba`
  （`cluster_vc_inaba` golden）。

### 致泻性大肠埃希菌 —— 双方案判定（基因库）

`dec.json` + `dec.fa`：DEC 判定编码为**同一个基因数据库上的两个 scheme**——typing/2
多方案的示范。两个方案都用精确语义（cutoff 1.0、margin 0.0）、`uidA` 作
`control_gene`、fallback `non-DEC`，并共享一条按严重度排序的规则阶梯
（EHEC > STEC/EPEC > ETEC > EIEC > EAEC——混合株以下一名 runner_up 呈现，按声明顺序
裁决）：

| 致病型 | requires | requires_any | excludes |
|---|---|---|---|
| `EHEC` | `escV` | `stx1a`/`stx1b`/`stx2a`/`stx2b` | |
| `STEC` | | `stx1a`/`stx1b`/`stx2a`/`stx2b` | `escV` |
| `EPEC` | `escV`、`bfpB` | | |
| `EPEC_atypical` | `escV` | | `bfpB` 与全部 stx 亚基 |
| `ETEC` | | `lt`/`sth`/`stp` | |
| `EIEC` | `invE` | | |
| `EAEC`（`gb4789_6`） | | `aggR`/`pic`/`astA` | |
| `EAEC`（`risk_monitoring`） | `aggR` | | |

- **`gb4789_6`** 编码 GB 4789.6-2016 panel 语义：EAEC 为 aggR/pic/astA **任一**存在。
- **`risk_monitoring`** 编码现行食品安全风险监测方案（最新食品安全风险监测方案）：
  aggR 为必备——仅有 pic/astA 不充分。携带 pic+astA 而无 aggR 的分离株在
  gb4789_6 下判 `EAEC`、在 risk_monitoring 下判 `non-DEC`——两个方案之间的标志性
  分歧，由 `eco_dec_typing` golden 锁定（两条判定同处一份
  `gspec.typing_result/1` 文档；捆绑数据库携带同一份文档）。
- `EPEC_atypical` 声明在 EHEC/STEC **之后**，stx 阳性分离株永远不会落入该规则；
  escV+/bfpB−/stx− 分离株越过典型 EPEC 规则后落到它上面。
- 夹具镜像了权利方数据库中的重复记录（真实库 pic ×2、sth ×3；夹具各带一份重复）：
  重复记录按基因名折叠——blastn 的 `-culling_limit 1` 保留每个查询跨度的最佳
  subject，引擎按名称折叠出每基因一条 call。

## 来自 mash 初筛的邻居（`neighbours`）

排序抗原面板还可以读取筛表的 mash 邻居——带 sketch 库的筛表写下的 `mash__<label>` 行
（见 [mash 初筛](./screen.zh.md#mash-prescreen)）——前提是面板文档声明了 `neighbours` 规则（随包的 `sen_sero`
面板有；各条规则的取值和作用见[各菌种基因面板](./databases.zh.md)）。规则只在面板自己的答案之间做选择：

- 先按原样评估面板，再裁剪到最近标签所属血清型的抗原（**候选**）评估一次；裁剪后的判定叫出了邻居提出的血清型、
  或它的孪生，而完整面板没能定下名字时采用它——或者完整面板叫出的血清型与候选矛盾、而最近的候选在
  `strong_distance` 以内时也采用它；
- 抗原基因没读出的 O 群，由 `o_distance` 以内、O 群一致的候选补上，再查一次表——前提是读出了第 1 相。

邻居改变了什么，`NOTES` 里都有（`named from the antigens of the serovars the nearest reference genomes put
forward (Thompson, Singapore, Isangi); the whole panel gave an ambiguous call (…)`、
`O: C1 inferred from the nearest reference genomes (Thompson 99.95%); the O-antigen genes were not read`）；
邻居补全的判定绝不可能是 `high`，补上的基因不进 `GENES`，邻居本身作为证据随判定输出：JSON 文档里的
`neighbours`（`["Thompson 99.95", "Singapore 99.11"]`，由近到远），以及 `NOTES` 里的 `nearest reference genomes: …`。
没有规则、或表里没有这样的行时，什么都不变。

```json
{"phenotype": "Thompson", "antigenic_formula": "6,7,_14_:k:1,5", "score": 1.0,
 "confidence": "medium", "components": [{"name": "antigen:h1_k__14", "score": 1.0}, …],
 "neighbours": ["Thompson 99.95", "Singapore 99.11"],
 "notes": ["formula 6,7,_14_:k:1,5", "H1: k via h1_k__14 (100.00% id, 100.00% cov)", …,
           "O: C1 inferred from the nearest reference genomes (Thompson 99.95%); the O-antigen genes were not read", …]}
```

## 等位基因探针技巧（及其后继）

手册中的两个方案用存在/缺失原语判别**等位基因**而非基因：

- **EX7E（meningotype）**：synG 的 EX7E 基序肽在 W 血清群读 P、Y 读 G、双重 W/Y 读 S
  （meningotype 的 `menwy` 检查）。夹具把两条等位基因序列作为独立探针记录、
  `identity_floor` 99.5：只有完全匹配的等位基因能清过阈值，因为 ~120 bp 探针上单个
  SNP 就会跌到 99.5% 以下。
- **wbeT（cholerae）**：Ogawa 与 Inaba 之差是 wbeT 中的单突变，所以 ogawa 要求 wbeT
  达到 99.9，而 inaba 是否定规则——失活突变（98% 一致性）仍能比对、仍算位点规则的
  present 基因，却过不了等位基因阈值。

两个实操约束：

- 探针记录必须在数据库中**独立存在**。gspec 以 abricate 的 `-culling_limit 1` 运行
  blastn（字节级兼容是特性），包含探针区的更长记录会遮蔽探针的比对——所以
  meningotype 夹具在探针旁没有全长的 synG 记录。
- 落在探针**之间**的等位基因（双重 W/Y 的 S 基序，或新的 wbeT 错义突变）两条阈值都
  清不过，落到 fallback——等位基因级别的歧义，以低置信度判定呈现。

当未来的 `allele_match` 原语落地（模式 + 等位基因表，像 meningotype 翻译其 EX7E 窗口
那样在比对到的查询序列上裁决）时，两个技巧都归于单条显式等位基因的规则。

## 校准与 learned_linear 展望

对照带标签的装配调阈值，正是
[`scripts/cluster_calibration.py`](https://github.com/indexofire/gspec/blob/main/scripts/cluster_calibration.py)
（开发者工具）的用途：指向一个已分型的基因簇数据库和标签 TSV，它打印每个期望表型的
分数分布、判定×期望一致性矩阵、以及分歧清单：

```console
$ python scripts/cluster_calibration.py mycps --datadir ./db labels.tsv
```

这份报告正是未来 `learned_linear` 训练流程要消费的循环：特征向量
（`gene:<id>:cov|ident|present`、`cluster:<locus>:coverage|identity`）恰是校准列，
训练出的模型作为又一条规则放进同一个 scheme 即可。

## 构建并分型手册方案

```console
$ gspec db build doumith doumith.fa --typing doumith.json
{"db":"doumith","records":5,"dbtype":"nucl","destination":".../doumith"}

$ gspec screen lm_4b.fa --db doumith --format tsv --output lm_4b.tsv --quiet
$ gspec typing lm_4b.tsv --quiet
FILE	SCHEME	PHENOTYPE	FORMULA	GENES	CONFIDENCE	SCORE	RUNNER_UP	NOTES
lm_4b.fa	doumith	4b-4d-4e	-	orf2110;orf2819;prs	high	1.0000	1/2a-3a (0.0000)	...

$ gspec screen vc_inaba.fa --db vc_subserotype --quiet
FILE      BEST_LOCUS  TYPE  PHENOTYPE  COVERAGE  IDENTITY  PRESENT  PARTIAL  MISSING_IDS
vc_inaba.fa  wbe      O1    inaba      100.00    99.44     3        0        -
```

第二个代码块是基因簇例外：typed 基因簇数据库在 `gspec screen` 内直接判定（没有
第二阶段——不存在可供重读的筛查表）。

基因簇 O/K 模式：合并的 /2 安装（一次扫描、全部 scheme）与历史 /1 拆分
（每个 scheme 一个数据库）：

```console
$ gspec db build vpa_ok vpa_ok.gbk --typing vpa_ok.json   # 一个合并库 → gspec.cluster/2
$ gspec screen sample.fa --db vpa_ok --quiet
FILE      SEROTYPE   O_GROUP  O_LOCUS     O_COVERAGE  ...  K_GROUP  K_LOCUS  K_COVERAGE  ...
sample.fa O3/O13:K6  O3/O13   OL3_or_O13  100.00      ...  K6       KL6     100.00      ...

$ gspec db build vp_o vpa_ok.gbk --typing vp_o_group.json   # /1 拆分（各一个 scheme）
$ gspec db build vp_k vpa_ok.gbk --typing vp_k_group.json
$ gspec screen sample.fa --db vp_o --quiet   # → O3/O13
$ gspec screen sample.fa --db vp_k --quiet   # → K6
```
