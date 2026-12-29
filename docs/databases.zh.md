# 数据库

gspec 数据库是一个参考基因目录，你用 contigs 和 reads 去筛查它。本页介绍数据库存放
在哪里、如何获取、gspec 在磁盘上写了什么，以及如何带上自己的数据库。完整的数据目录布局、
共享、conda/Docker 规范和数据库结构见[数据目录](./datadir.md)。筛查如何使用
它们见 [screen.md](./screen.md)。

## 数据库命名 {#database-naming}

新数据库名由物种短码加内容后缀组成：

| 范围 | 规则 | 示例 |
|---|---|---|
| 种 | 属名首字母 + 种名前 2 个字母 | `cje_cps`（*C. jejuni* 荚膜）、`eco_vf`（*E. coli* 毒力）、`vch_oagc`（*V. cholerae* O 抗原）、`vpa_ok`（*V. parahaemolyticus* O:K） |
| 属 | 属名前 3 个字母 | `shi_serotype`（*Shigella*）、`cam_cps`（*Campylobacter* 属级荚膜） |

使用小写 ASCII、下划线和内容后缀（`_cps`、`_vf`、`_serogroup`、`_ok`、`_dec`）。
原 `ecoli_dec` 内置库已按此规则改名为 `eco_dec`。已发布的旧名
（`cam`、`ecoh`、`lmo_sero`、`vpa_ok` 等）是兼容性标识，不按此规则改名。

## 数据库存放在哪里

每个数据库位于一个**数据目录**（datadir）下，一个数据库一个子目录。gspec 按以下顺
序解析数据目录：

1. 单次调用上的 `--datadir`
2. `$GSPEC_DATADIR`
3. `$XDG_DATA_HOME/gspec/db`（仅限绝对的 `XDG_DATA_HOME`）
4. `~/.local/share/gspec/db`

数据目录的位置在它还不存在时也会被解析出来。`gspec db list` 与 `gspec db setup`
会自动创建缺失的根目录（因此全新 `pip install gspec` 可以立即查看目录并完成初始化）；
`db fetch`/`db build` 作为写路径的一部分创建它。真正消费已安装数据库的命令仍要求
它存在——但 `screen`/`typing` 指向**内置**库名时会物化该内置库并在首次使用时创建
根目录。严格读路径上缺失根目录会得到类型化错误并退出码 4：

```console
$ gspec db outdated --datadir /no/such/dir
{"schema":"gspec.error/1","code":"DATADIR_NOT_FOUND","message":"datadir does not exist: /no/such/dir","context":{"datadir":"/no/such/dir"}}
```

如果希望把数据库放进当前激活的 conda 环境而不是 home 目录，请显式选择（仅在确实
需要环境内数据时推荐——home 默认值能跨环境重建保留，并被所有环境共享）：

```bash
export GSPEC_DATADIR="${CONDA_PREFIX}/db/gspec"
```

## 查看已安装的数据库

`gspec db list` 列出所有已知数据库及其安装状态：

```console
$ gspec db list
NAME	DESCRIPTION	STATUS	DBTYPE	KIND	TYPING	PROVIDER
ab_k	A. baumannii K locus (Kaptive)	available	nucl	cluster	-	Kaptive (Kenyon lab)
ab_o	A. baumannii OC locus — official keyword ab_o (Kaptive)	available	nucl	cluster	-	Kaptive (Kenyon lab)
aba_ok	A. baumannii O and K loci (Kaptive merged)	available	nucl	cluster	-	Kaptive (Kenyon lab)
argannot	ARG-ANNOT acquired resistance genes	available	nucl	gene	-	IHU Méditerranée-Infection
bacmet2	BacMet2 experimentally confirmed biocide/resistance genes (protein)	available	prot	gene	-	University of Gothenburg
card	CARD protein homolog resistance models	available	nucl	gene	-	McMaster University
cje_cps	Campylobacter jejuni Penner capsule (CPS) multiplex PCR panel	bundled	nucl	gene	command	gspec-curated (Poly 2015; CC0 + NCBI public domain)
cje_cpsv2	C. jejuni Penner typing - 31 full CPS locus categories (CjejuniTyper)	bundled	nucl	gene	command	CjejuniTyper 2026 (CC BY 4.0)
ecoh	E. coli O and H antigens (srst2 EcOH)	available	nucl	gene	-	Holt lab (srst2)
eco_dec	Diarrheagenic E. coli marker panel (GB 4789.6 + risk-monitoring designation)	bundled	nucl	gene	command	gspec-curated (public-domain sources)
ecoli_kps	E. coli group 2+3 capsular polysaccharide loci (Kaptive)	available	nucl	cluster	-	Kaptive (Gladstone lab)
ecoli_vf	E. coli virulence factors (phac-nml)	available	nucl	gene	-	PHAC-NML
kosc_k	K. oxytoca species complex K locus (Kaptive)	available	nucl	cluster	-	Kaptive (klebgenomics)
kosc_o	K. oxytoca species complex O locus (Kaptive)	available	nucl	cluster	-	Kaptive (klebgenomics)
kox_ok	K. oxytoca species complex O and K loci (Kaptive merged)	available	nucl	cluster	-	Kaptive (klebgenomics)
kpn_ok	K. pneumoniae species complex O and K loci (Kaptive merged)	available	nucl	cluster	-	Kaptive (klebgenomics)
kpsc_k	K. pneumoniae species complex K locus (Kaptive)	available	nucl	cluster	-	Kaptive (klebgenomics)
kpsc_o	K. pneumoniae species complex O locus (Kaptive)	available	nucl	cluster	-	Kaptive (klebgenomics)
lmo_sero	Listeria monocytogenes serogrouping (Doumith 2004)	bundled	nucl	gene	command	gspec-curated (public-domain INSDC sources)
megares	MEGARes antimicrobial resistance genes	available	nucl	gene	-	MEG Lab
ncbi	NCBI AMRFinderPlus (reference finder) curated AMR	available	nucl	gene	-	NCBI
nme_sero	脑膜炎奈瑟菌血清群 + ctrA + sodC 内参（非 MLST）	available	nucl	gene	command	MDU-PHL
plasmidfinder	CGE PlasmidFinder replicons	available	nucl	gene	-	DTU CGE
resfinder	CGE ResFinder acquired resistance genes	available	nucl	gene	-	DTU CGE
upec_expec_vf	UPEC/ExPEC virulence genes (FordeGenomics)	available	nucl	gene	-	FordeGenomics
vch_oagc	Vibrio cholerae O-antigen gene clusters (OAGC; 190 OL loci) + ompW species control	bundled	nucl	cluster	integrated	gspec(Hangzhou CDC)
vfdb	VFDB virulence factors (set A, nucleotide)	available	nucl	gene	-	USTC (VFDB)
victors	Victors virulence factors	available	nucl	gene	-	University of Chicago
vpa_ok	V. parahaemolyticus O and K antigen loci (OAgc/CPSgc, vpasero)	bundled	nucl	cluster	integrated	gspec-curated (vpasero)
vpa_vf	V. parahaemolyticus haemolysin panel: tlh species marker + tdh/trh virulence markers	bundled	nucl	gene	-	gspec-curated (INSDC)
```

行按 NAME 全局排序，因此 TSV 和 JSON 列表可以直接消费，无需再次排序。NAME 是传给
`--db` 的数据库名；PROVIDER 是上游维护机构。

shell 循环可以用 `gspec db list -n`：只输出一行空格分隔的名称（无表头、无字段）：

```console
$ gspec db list -n
ab_k ab_o aba_ok argannot ... vpa_ok vpa_vf
$ for name in $(gspec db list -n); do gspec db setup -d "$name"; done
```

这个循环是显式的“全部下载并建索引”模式：缺失的 provider 会被 fetch，缺失的内置库
会被物化，已安装的数据库会重建索引。只修复、不下载时用 `gspec db setup --all`。每一行都是筛查数据库
（`gspec screen`）；KIND 区分 gene / cluster 数据库，TYPING 说明可选的判定方式
（数据库携带 `typing.json` 时）：

- `command` —— 基因数据库：先筛查出报告文件（`-o result.json` 写 JSON，`-o result.tsv`
  写表格；不可识别后缀默认 JSON），再运行 `gspec typing RESULT.json`。
- `integrated` —— 基因簇数据库：表型判定集成在 `gspec screen` 本身。
  `gspec typing` 可以重新格式化 cluster JSON（`cluster/2` 或 `locus_map/1`），
  但不会重新判定；cluster TSV 不能重新分型。
- `-` —— 没有分型方案，仅用于筛查。

STATUS 显示 `installed (N)` 的条件是 `<datadir>/<name>/gspec-manifest.json`
存在，N 是记录数，否则显示 `available`。二十个随 wheel 发布的**内置数据库**
（`cam_vf` 至 `vpa_vf`，当前清单以 `gspec db list` 为准）
均由 gspec 策划，没有提供商、也没有 fetch 路径：物化前为 `bundled`，物化后为
`installed (N)`。每个提供商（包括 `ecoh`、`ncbi`、`resfinder`）都按需抓取，在
`gspec db fetch -d <name>` 安装前显示 `available`。目录之外装进数据目录的数据库
同样会列出：排在内置区之后、按名称排序 —— 带 manifest 的 `db build` 产物（gene、
cluster 与 composite 类型）以 PROVIDER `local` 渲染，记录数与 DBTYPE 取自 manifest。
无 manifest 的目录（旧式 abricate 风格或直接复制的原始字节）会被发现和列表忽略。
在交互式终端上，同样的行会渲染为
带样式的 rich 表格；通过管道或重定向输出时始终保持上面的纯 TSV。面向 agent，
`--json` 输出 `gspec.dblist/1` 文档（前三个条目，输出有删节）：

```console
$ gspec db list --json
{
  "schema": "gspec.dblist/1",
  "providers": [
    {
      "name": "argannot",
      "vendor": "IHU Méditerranée-Infection",
      "description": "ARG-ANNOT acquired resistance genes",
      "dbtype": "nucl",
      "installed": true,
      "kind": "gene",
      "typing": false,
      "records": 2224
    },
    {
      "name": "bacmet2",
      "vendor": "University of Gothenburg",
      "description": "BacMet2 experimentally confirmed biocide/resistance genes (protein)",
      "dbtype": "prot",
      "installed": true,
      "kind": "gene",
      "typing": false,
      "records": 746
    },
    {
      "name": "card",
      "vendor": "McMaster University",
      "description": "CARD protein homolog resistance models",
      "dbtype": "nucl",
      "installed": true,
      "kind": "gene",
      "typing": false,
      "records": 6059
    }
  ]
}
```

| 字段 | 类型 | 含义 |
|---|---|---|
| `schema` | string | 恒为 `gspec.dblist/1` |
| `providers` | array | 每个已知数据库一项 |
| `providers[].name` | string | 数据库名，即传给 `--db` / `gspec db fetch` 的名字 |
| `providers[].vendor` | string | 上游维护机构（NCBI、DTU CGE、Kaptive (klebgenomics) 等） |
| `providers[].description` | string | 内容简述 |
| `providers[].dbtype` | string | `nucl`（用 blastn 筛查）或 `prot`（用 blastx 筛查） |
| `providers[].kind` | string | `gene`（逐基因 BLAST 筛查）或 `cluster`（minimap2 位点筛查，见 [screen.md](./screen.md)） |
| `providers[].typing` | boolean | 数据库携带 `typing.json` 时为 true；基因库经 `gspec typing` 判定，基因簇库在 `gspec screen` 内判定 |
| `providers[].installed` | boolean | 数据目录里同时存在 manifest 和可读 `sequences` 时为 true |
| `providers[].indexed` | boolean | 存在 BLAST 索引（`.nin` 或 `.pin`）时为 true；用 `db setup` 重建索引 |
| `providers[].records` | integer | 记录数，数据库未安装时省略 |
| `providers[].license` | string | 上游内容许可证，仅提供商或内置快照声明时出现（card、vfdb、ecoli_vf、kaptive、内置内容） |
| `providers[].source` | string | 目录之外带 manifest 装进数据目录的数据库（`db build` / composite）为 `local`，wheel 内置数据库为 `bundled`（见下）；注册表条目省略该字段 |

`gspec db list` 是唯一的列表入口：即上面的数据库目录，`--json` 返回
`gspec.dblist/1` 文档。（早期独立的列表命令及其 schema 已移除；这个入口刻意放弃了
abricate `--list` 的逐字节一致性。）见 [outputs.md](./outputs.md)。

## 查看单个数据库的详情

`gspec db list` 回答"有哪些数据库、装了没有"；`gspec db info -d NAME` 回答"这个库是
什么、内容从哪来、该怎么用、在哪些地方会误导"。它只对四个既有来源做读取——提供商目录、
wheel 里的 `bundled.json`、已安装的 manifest，以及数据库目录下可选的 `info.json`
边车文件——因此无需重复声明任何信息。

在终端上它输出 man 手册风格的页面（纯文本、无颜色、按终端宽度换行；可交给 `less`
分页）：

```console
$ gspec db info -d cje_cps | head -20
CJE_CPS(1)                   gspec database manual                    CJE_CPS(1)

NAME
       cje_cps — Campylobacter jejuni Penner capsule (CPS) multiplex PCR panel

SYNOPSIS
       $ gspec screen -d cje_cps [FILE]... -o RESULT.json
       $ gspec typing RESULT.json
       $ gspec db info -d cje_cps

DESCRIPTION
       36 CPS amplicon targets + lpxA control; extracted from the GenBank
       accessions listed in Poly et al. 2015, PLoS ONE 10(12):e0144349 (Table
       3). The cje_cps typing asset follows the paper's Table 4 patterns, with
       HS4/HS16/HS64 complex rules and actual amplicon-presence floors; see
       docs/databases.md.

STATUS
       installed · 42 records · gene database · nucl
```

章节依次为 `NAME`、`SYNOPSIS`、`DESCRIPTION`、`STATUS`、`PROVENANCE`（维护方、许可、
快照日期、typing schema、构建来源、source URL、磁盘位置）、`REFERENCES`（编号排列，
带 `doi:`/`url:` 与"为什么需要引用它"）、`CAVEATS`（项目符号列出的解读限制）、
`USAGE`（构成正确工作流的命令，绝不在参数中间断行）、`SEE ALSO`。没有内容的章节直接
省略而不是打印空标题，所以未安装的目录条目不会出现 `PROVENANCE` 的构建行，也没有
`REFERENCES`。

**管道输出保持机器可读。** 当 stdout 不是终端时——或显式传 `--tsv`——同样的事实渲染为
稳定的两列 `FIELD<TAB>VALUE` 流：列表型字段（`REFERENCE`、`CAVEAT`、`USAGE`、
`SOURCE_URL`）重复键名，且每条文献的 `REFERENCE_DOI`/`REFERENCE_URL`/`REFERENCE_NOTE`
紧跟它自己的 `REFERENCE` 行。

```console
$ gspec db info -d cje_cps --tsv | head -4
NAME	cje_cps
DESCRIPTION	Campylobacter jejuni Penner capsule (CPS) multiplex PCR panel
VENDOR	gspec-curated (Poly 2015; CC0 + NCBI public domain)
KIND	gene
```

`--json` 输出 `gspec.dbinfo/1` 文档（`gspec schema dbinfo`），供智能体消费；带分型的
数据库以重复的 `SCHEME` 行（JSON 为 `schemes` 字段）列出其声明的 scheme 名，即
`gspec typing --scheme` 可接受的值：

```console
$ gspec db info -d vpa_ok --json | head -1
{"schema":"gspec.dbinfo/1","name":"vpa_ok","description":"V. parahaemolyticus O and K ...
```

`STATUS` 与 `db list` 一致——`installed`（磁盘上有 manifest）、`bundled`（随 wheel
发布，首次使用时物化）或 `available`（抓取时下载）。未知名称退出码 4
`DATABASE_NOT_FOUND`；边车文件损坏退出码 4 `DBINFO_MALFORMED`。

**目录里的每个数据库都有文档。** `db info` 页面不只覆盖内置面板：二十七个提供商各自在
provider 模块里声明自己的文献与解读注意事项，内置面板则写在 `bundled.json` 中。因此
`gspec db info -d card`、`-d resfinder`、`-d kpsc_k` 等都能给出引文和必须遵守的边界
（CARD 的模型阈值与 gspec 的 80/80 筛查之别、ResFinder 只含获得性基因、
Kaptive 的"位点型≠血清型"、VFDB 的 CC BY-NC 条款）。`tests/test_db_info.py` 把这条
设为强制门：新增数据库若缺少至少一条文献、一条注意事项和一段用法，CI 直接失败。

**自带文献资料。** `db build` 产物可以在自己的目录下放一个
`<datadir>/<NAME>/info.json`，可带 `description`/`vendor` 以及三个指引列表：

```json
{
  "description": "In-house AMR panel",
  "vendor": "gspec(Hangzhou CDC)",
  "references": [{"citation": "Smith 2026, in-house panel (unpublished)"}],
  "caveats": ["unpublished markers: confirm before reporting"],
  "usage": ["gspec screen x.fa --db labgenes"]
}
```

可选的 `description` 和 `vendor` 字段会进入 `db list` 与 `db info`，因此本地策展库
不再显示为空描述、`local` 提供方。边车文件优先于内置库声明的指引，所以数据目录里的
副本可以收紧或替换 wheel 的说明，而不必重建任何东西。

## 内置数据库（即装即用）

大多数数据库在 `db fetch` 时才从上游下载，因为许可证禁止再分发（见"提供商"一节）。
少数**内置**数据库随 gspec wheel 一起发布 —— 共二十个，均由 gspec 策划，其内容经过
逐条记录的来源审计（公共领域来源、MIT 许可的 `vpa_ok` 面板、`sau_ent` 背后的 MIT
`indexofire/enterotoxin` 转换、带署名的 CC BY 4.0
`cje_cpsv2` 转换，以及基于两个空肠弯曲菌面板的 `cje_penner` composite recipe）。
策略比"许可证
允许"更严格：第三方提供商快照（`ncbi`、`card`、`ecoh`、`resfinder` 等）绝不随
wheel 发布，因为它们的再分发条款和来源风险不应由 MIT 包承担。无需下载、无需确认：
内置数据库开箱即用。

| 名称 | 内容 | 快照日期 | 分型 |
|---|---|---|---|
| `cam_vf` | 空肠弯曲菌毒力面板：T4SS virB4/8/9/10/11、CDT（cdtA/B/C）、CiaB、GGT、T6SS Hcp 与 LOS 修饰标记（16 条，INSDC） | 2026-11-13 | -（仅筛查） |
| `cdi_vf` | 艰难拟梭菌毒素面板：PaLoc TcdA/TcdB + 二联毒素 CDT 亚基（4 条，INSDC） | 2026-11-13 | -（仅筛查） |
| `cje_cps` | 空肠弯曲菌 Penner 荚膜多重 PCR 面板（42 条记录：36 条 CPS 扩增子 + `lpxA` + 4 个 HS45 等位 + `lpxA_2`） | 2026-10-29 | `gspec.typing/2`（方案 `penner_cps`） |
| `cje_cpsv2` | 空肠弯曲菌 Penner 分型，31 个全长 CPS 位点类别（CjejuniTyper 转换，CC BY 4.0；经十库评比落地的生产面板） | 2026-11-14 | `gspec.typing/2`（方案 `penner_cps_v2`） |
| `cje_penner` | 空肠弯曲菌 Penner composite：`cje_cpsv2` 全位点基础判定 + `cje_cps` 扩增子 fallback（`TIER=AMP`）+ Poly 2015 PCR 括号（composite 类；三个阶段，仅 assembly） | 2026-12-06 | 集成（locus + amplicon + PCR） |
| `eco_dec` | 致腹泻大肠杆菌标志基因面板（16 条记录，GB 4789.6 + 风险监测判定） | 2026-10-02 | `gspec.typing/2`（`gb4789_6`、`risk_monitoring` 双方案） |
| `lmo_sero` | 单核细胞增生李斯特菌血清群分型（5 条记录，Doumith 2004 标记） | 2026-10-03 | `gspec.typing/2`（方案 `doumith_serogroup`） |
| `shi_sero` | 志贺菌分子血清型 marker 面板（95 条 ShigaTyper 公共领域标记，`ipaH_c` 拆成两段对照片段；首批保守规则） | 2026-11-02 | `gspec.serotype/1`（ShigaTyper marker 规则） |
| `vch_vf` | 霍乱弧菌 CTX 核心/RS2 基因 + ctxB classical/El Tor + tcpA classical/El Tor/O139 标记（13 条记录） | 2026-11-02 | -（仅筛查） |
| `vpa_pai` | 副溶血弧菌 VPaI-1..VPaI-10 致病岛（10 个 locus，cluster 类；RIMD 2210633 + AQ3810） | 2026-11-02 | -（仅筛查） |
| `vch_oagc` | 霍乱弧菌 O 抗原基因簇（190 个 OL 位点 + ompW 内参；cluster 类；Murase 2022 PRJDB8600） | 2026-11-06 | `gspec.typing/2`（`o_group`、`species`） |
| `vpa_ok` | 副溶血性弧菌 O/K 抗原位点（195 个位点，vpautils OAgc+CPSgc；cluster 类） | 2026-10-12 | `gspec.typing/2`（`o_group`、`k_group`、`serotype` 三方案） |
| `lpn_sero` | 嗜肺军团菌血清群 1-15 LPS 位点（16 位点，Nakaue 2021；cluster 类） | 2026-11-06 | `gspec.typing/2`（`lps_serogroup`） |
| `lpn_vf` | 嗜肺军团菌毒力因子蛋白（275，LegionProfiler；蛋白类） | 2026-11-06 | -（仅筛查） |
| `str_lancefield` | 链球菌 Lancefield A/B/C/G 标记 + `tuf` 内参（29 条） | 2026-11-06 | `gspec.typing/2`（`lancefield`） |
| `sag_sero` | GBS 荚膜血清型，10 型 + III 亚型（14 条，GBS-SBG） | 2026-11-06 | `gspec.typing/2`（`serotype`、`serotype_iii`） |
| `sau_ent` | 金黄色葡萄球菌肠毒素面板：SEA-SEE、SEG-SEY、SEl26-28、SEl30-33、SElV/X/Z、SE02、SEU、SEO、SElU2、TSST-1 + `nuc` 物种内参 + SEC/SEI/SEN/SEU/TSST-1 变异等位基因（41 条；`indexofire/enterotoxin` 的 MIT 转换 + 策展 INSDC 补充，含审计后的 sel26/27/28 与 SElU2/SElW 命名） | 2026-11-17 | -（仅筛查） |
| `pau_sero` | 铜绿假单胞菌 OSA 血清群 O1-O17 + wzyB（14 位点，pasty；cluster 类） | 2026-11-06 | `gspec.typing/2`（`osa_serogroup`、`wzyb`） |
| `sen_sero` | 肠道沙门氏菌（全部六个亚种）SISTR O/H 抗原等位基因 + 抗原式表（1,456 条记录；2026-11-16 将 `g,m`/`g,q` 交叉标记并入相似群；抗原没有参考序列的行保留并标记 `unreachable`——四个 gspec 整理的扩展类又让 69 行变为可达，现为 158 行——并按 White-Kauffmann-Le Minor 方案第 9 版补入 12 行，2026-11-30；随包携带 3,405 个带标签参考基因组的 mash sketch 库（gzip 压缩、首次使用时解压）以及六亚种差示 k-mer 签名 sidecar——2026-12-01） | 2026-11-30 | `gspec.serotype/2` |
| `vpa_vf` | 副溶血性弧菌溶血素标记：`tlh` 种内对照 + `tdh` + `trh` TRH1/TRH2 等位基因（4 条记录，INSDC） | 2026-11-13 | -（仅筛查） |

**许可证来源声明。** `eco_dec` 的每条记录都取自公共领域的一级提交（NCBI
RefSeq/GenBank/DDBJ 收录号，与权利方面板等位相同）；2026-10 审计中发现原面板里
混入的两条 VFDB 来源记录已被移除并替换；2026-10 重建时，构建管线的精确去重又丢弃了
与 `estA3`（M18346.1）逐字节相同的 `estA4`（J03311.1）副本 —— 同一个 `sth` 基因、
同一序列 —— 面板因此为 16 条记录。`lmo_sero` 面板以同样方式取自公共领域
的 INSDC 记录（收录号见每条头部；反向互补标记已做链向校正，`lmo0737` 经与 EGD-e
比对验证 100% 一致）。`vpa_ok` 基因簇快照是 MIT 许可的
vpautils 内容（实验室逐位点精选、Bakta 注释，经
[indexofire/vpautils](https://github.com/indexofire/vpautils)）；以一次完整
gspec.typing/2 构建产出的已解析 `sequences` + `features.json` 形式入轮。`cje_cps`
面板取自原论文列出的 GenBank 收录号（公共领域 INSDC 记录；论文本身为 CC0），因此
同样通过审计。`cje_penner` 是 gspec 编写的 composite 文档加 CC0 的 Poly 2015 引物表；
它筛查的两个面板仍分别安装，并各自携带来源说明。`shi_sero` 面板由 ShigaTyper 2.0.5 的公共领域 marker FASTA
重新格式化而来（不含 ShigaPass GPL 内容）；其 `serotype.json` 是首批保守
marker-set 解析规则，不是 ShigaTyper 的逐字节移植。`ipaH_c` 对照基因拆成两段
互不重叠的存在性片段（1-640 与 641-780），以覆盖发生分化的 ipaH 等位基因。`vpa_vf`
溶血素面板由公共领域 INSDC 记录重建（RIMD 2210633 二号染色体 `NC_004605.1`、
10329 菌株 `CP045795.1`、GTVSS-031 菌株 `CP176647.1`），序列与此前本地构建的
面板逐字节相同 —— 注释改由 INSDC 重新推导，发布物中不含任何第三方数据库条款。
`cam_vf` 与 `cdi_vf` 以同样方式重建（NCTC 11168 `NC_002163.1`、81-176 pVir
`AF226280.2` / `CP000550.1`、`LR134499.1`、`JX436460.1`、`AF400048.1`、
`AF130984.1`；630 `NC_009089.1`、`AF271719.1`）—— `cam_vf` 除 `cgtB` 外逐字节
一致（该记录链向校正为编码链），`cdi_vf` 完全一致。配套审计确认 `spy_emm`、
`nme_sero`、`spn_sero`、`sau_spa` 维持按需抓取：其上游内容为 GPL 打包
（spy_emm、nme_sero、spn_sero）或学术用途限制（sau_spa），且无法为其记录
验证到逐字节一致的公共领域替代来源。
`cje_cpsv2` 转换加入其余宽松许可的上游转换（`sen_sero`、`lpn_vf`、`pau_sero`、
`sag_sero`）之列：CjejuniTyper 荚膜分型数据库（CC BY 4.0，v1.01，GitHub + Zenodo）
随包附带完整署名，并于 2026-11-14 经十库 × 130 株带标签基因组的评比（准确率 95.5%，
剔除三株疑似标签错误后 98.1%；新型位点限制已记录在其 caveats 中）落地为生产用
cje 血清分型面板。
回归测试锁定了每个内置库的
头部不出现任何 `VF*` / `VFDB` / `ARO:` 标签。

`gspec.serotype/1` 用 `decision` 这一个策略开关来消解有序 marker-set 规则。默认
`ambiguous`：把所有命中规则的表型作为歧义上报——同时命中两个血清型时，绝不靠声明
顺序决定。`most_specific` 则丢弃"其阳性标记是另一条命中规则的严格子集"的命中，
于是完整的抗原式规则（`O + H1 + H2` → 血清型）可以压在它所蕴含的通用
"已知 O 群、H 未定" 行之上；彼此不构成子集关系的命中仍然判为歧义。`sen_sero` 是
第一个启用它的库，`shi_sero` 保持默认，因此其已提交输出不变。

`gspec.serotype/2` 文档（完整面板所需的排序抗原形态，如 `sen_sero`）按固定
顺序判定：先**逐字**查观测到的 `O:H1:H2` 抗原式——表里有的行就是判定；多个血清型
共享同一抗原式时，取先声明的名字为表型（WHO 表把常见血清型排在前面：`C2-C3:d:1,2`
是 Muenchen，Virginia 进入 RUNNER_UP），带 `report: all` 的 `naming_priority` 规则
则把名字全部报出（`Paratyphi C or Choleraesuis or Typhisuis`）。表里没有这种写法时，接着**按因子**匹配：
某一行的相与检出的相只差方括号里的可选因子，就是同一个抗原——`6,7:g,m,s:-` 即
Montevideo 的 `g,m,[p],s`，而 Rissen（`f,g`）、Oranienburg（`m,t`）不是候选。
某家族前两名抗原**证据完全相同**时，其全部
并列名字共同参与查表，命中行构成候选列表——紧凑集合，绝不猜测。只有表里没有的
抗原式才扩展：名字扩展到相似群、未决的 O 群触达每个血清群、弱二相回退到单相 `-`
行——扩展后仍命中多个则保持歧义候选列表。抗原式行可以带 `unreachable`：列出该行中
面板里没有参考序列的抗原家族——没有任何基因组能读出这个 token，所以这一行永远
不会成为候选。它留在表里是为了名字（标签、别名和 `serovar_o` 回填都读它）；
文档会拒绝不真实的标记（token 其实有参考可达时）。margin 保留下来的近平局以备注形式跟随
明确判定（`H1 near-tie within 0.01: g,q`），每条家族备注点名胜出等位基因及其
identity 与 coverage，不打开筛查表即可审计该判定。

规则还可以用**排序**而非存在性做门控：`outranks` 为每个阳性标记列出一组竞争者，
只有当该标记的得分（`identity × coverage`，即 `best_hit` 的度量）**严格高于**每个
竞争者时规则才命。近乎相同的等位基因就靠它区分——O:2 与 O:9 的 `tyr` 只差 1–2%，
存在性阈值无法决断，因此 `sen_sero` 双向声明该门控。平局时两条规则都不命中，
profile 返回 `unresolved` 字符串，而不是默认归到某个 O 群。

`vch_vf` 是仅筛查的基因面板：CTX 核心（`ctxA`、`ctxB`、`zot`、`ace`、`cep`、
`orfU`）、RS2（`rstR`、`rstA`、`rstB`）、`ctxB_classical` / `ctxB_eltor`
等位标记，以及 `tcpA_classical` / `tcpA_eltor` / `tcpA_o139`。O139 使用 El Tor
型 `ctxB`；O139 tcpA 标记来自 FC1225 相关变异，与典型 El Tor tcpA 约 99.7%
一致，需结合 identity/coverage 解读。

`vpa_pai` 是仅筛查的 cluster 库：VPaI-1..VPaI-10 每个致病岛一个 locus
（VPaI-1..7 与 T6SS VPaI-10 来自 RIMD 2210633，VPaI-8/9 来自 AQ3810）。
TSV 只报最佳 locus；`--format json` 会列出全部 locus 及其 coverage、identity、
present/partial/missing 基因证据。

**快照是一个时间点。** 每个快照的 `sequences` 文件与策划构建在快照当日产出的结果
逐字节一致（vpa_ok 在本地存在真实 vpautils GenBank 文件时，对着
`gspec db build` 重建的结果逐字节验证
—— 含 `features.json`、含基因 id 解析）。内置数据库没有提供商，也没有 `db fetch`
路径：刷新意味着新的快照随 wheel 版本发布。`bundled.json` 记录快照日期备查。
（v1 的 `db outdated` 仍以 manifest 为准：报告的是已装内容的物化/抓取时间，
不做内置-vs-上游比较。）

**物化机制。** 第一次 `gspec screen ... --db <内置库名>` 发现数据目录里没有该库
时，会自动构建它 —— stderr 一行提示（`gspec: materializing bundled database
eco_dec (16 records) into <datadir>`，`--quiet` 可静默），随后走标准基因库
构建管线：`records.jsonl`、gspec/v1 头部的 `sequences`、BLAST 索引、（库自带时）
`typing.json` 副本，以及盖上 `source: "bundled"` 的 manifest。该管线与
`gspec db build` 共享，会在构建时丢弃精确重复的（基因, 序列）记录（保留首条；
stderr 提示与回执中的 `duplicates_dropped` 计数）。基因簇内置库（`vpa_ok`）改走
基因簇管线：物化时用与 `gspec db build` 相同的基因簇构建入口，从入轮产物重建位点
FASTA 与
`features.json` —— 基因 id 保持快照时的已解析状态，typing 规格对其重新校验、
不做重解析。全程确定性、零
网络。`gspec db list`、`gspec db setup`、`db fetch`/`db build`，以及对内置库名的
第一次筛查都会自动创建缺失的数据目录；`gspec db setup` 在建索引的同时物化全部内置库；
manifest 一旦存在，重跑都是无操作。`db list` 在物化前显示 `bundled`、物化后显示
`installed (16)` —— 四个列表入口（TSV、rich 表格、`--json`、MCP `db_list`）一致。

### 空肠弯曲菌 Penner 荚膜分型（`cje_cps`）

`cje_cps` 是空肠弯曲菌（*Campylobacter jejuni*）荚膜（Penner）面板：Poly 等 2015
（PLoS ONE 10(12):e0144349，Table 3）更新版多重 PCR 的 36 个荚膜位点扩增子，外加
`lpxA` 阳性对照（QC）门。每条记录就是该引物对**实际扩增出的序列**（PCR 产物本身），从论文
为该引物组标明的 GenBank 收录中提取（`acc` 字段带收录号与切片坐标）。47 个 Penner
血清型折叠为 35 个荚膜型，因此面板针对的是"型/复合型"，而不是单个血清型。
`cje_penner` 把两个面板组合起来：全位点判定为基础，扩增子面板作为 assembly 的
fallback（`TIER=AMP`），Poly 2015 引物再给复合型加括号；仅支持 assembly。

判定是基因数据库上的两阶段流程（`gspec.typing/2`，方案 `penner_cps`，`lpxA` 作为
`control_gene`）：

```console
$ gspec screen isolate.fa --db cje_cps --format tsv --output cj.tsv --quiet
$ gspec typing cj.tsv --quiet
FILE	SCHEME	PHENOTYPE	FORMULA	GENES	CONFIDENCE	SCORE	RUNNER_UP	NOTES
isolate.fa	penner_cps	HS4 complex (HS4/13/43/50/62/65)	-	HS4A;lpxA	high	1.0000	HS16 (0.0000)	...
```

面板能判什么、不能判什么，都写在规则里而不是藏在文档外：

- **复合型给出单一判定，除非论文的额外条带能拆开它** —— `HS4 complex`（4/13/43/50/62/65）、
  `HS6/7`、`HS8/17`、`HS23/36`、`HS33/35` 在核苷酸层面共享荚膜位点，判定因此给复合型名。
  `HS5/31` 保留为 HS5 带型（`HS5/31+HS45`）的复合判定；HS31 带型（`HS15+HS5/31`）因为论文的
  HS15 带可区分，现在是独立规则。复合型内部的单个血清型需要抗血清或 cgMLST。
- **共享扩增子是"带型"而非噪声** —— HS5/31 同时扩出 HS45 带，HS58 共享 HS15 带，
  HS32/HS60 也会出现 HS45 带，HS16/HS64 仅靠 HS52 带区分。这些多带型被声明为完整的
  `exact_set` 规则（HS16 = `HS4A+HS4B+HS52`、HS64 = `HS4A+HS4B`、
  HS5/31 = `HS5/31+HS45`、HS31 = `HS15+HS5/31`、HS58 = `HS15+HS58`、
  HS32 = `HS32+HS45`（允许论文标注的 HS8 交叉带）、HS60 = `HS45+HS60`），
  每条都带着论文的注意事项。
- **`lpxA` 是前置门** —— 没有阳性 `lpxA` 判定时，方案直接给回退值并注明
  `control gene absent`，因为这套多重 PCR 只在空肠弯曲菌模板上才有意义。
- **一处已记录的片段长度差异** —— HS1 引物对在参考位点（BX545859.1）中扩增 607 bp，
  而论文标称 610 bp；记录保留参考中真实的切片，长度差异写在 bundled 注释里。

回退值 `untypeable (atypical CPS profile or non-jejuni)`。覆盖下限 90、一致性下限
95（HS5/31 与 HS31 规则的一致性下限为 90，因为这些位点中的 HS45/HS15 带本身就是分化扩增子）。

`gspec db info -d cje_cps` 携带该面板的四条文献（Poly 2015 面板本身、Klena 2004 的
`lpxA` 对照、Penner 1980 血清分型方案、Pike 2013 血清型分布）和七条解读注意事项——
复合型折叠、共享扩增子带型、`lpxA` 不等于种鉴定、62 bp HS2 的 E-value 下限、
HS1 的 607 与 610 bp 差异、水平转移风险，以及论文自身的未定型率观察。

### 李斯特菌血清群分型（`lmo_sero`）

用于单核细胞增生李斯特菌（Listeria monocytogenes）血清群预测的分型内置库：
五个标记 —— `prs`、`lmo0737`、`lmo1118`、`ORF2819`、`ORF2110` —— 以 95/95
的序列一致性与覆盖度阈值筛检，由 `doumith_serogroup` 方案折算为 Doumith 多重
PCR 分群（Doumith 等 2004，J Clin Microbiol 42:3819），并扩展了 Huang 2011 的
4b 变体：`prs` 作为属级控制基因把关整个方案，`IIa`（1/2a 或 3a）、`IIc`
（1/2c 或 3c）、`IIb`（1/2b、3b 或 7）、`IVb`（4b、4d 或 4e）与 `IVb-v`（携带
lmo0737 的 4b 变体）—— 与 LisSero 等工具的 in-silico 语义一致。判定走两阶段
管线：`gspec screen --format tsv -o table.tsv --db lmo_sero`，然后 `gspec typing
table.tsv`。

已知的局限（相关处以 notes 形式随判定输出）：

- **4b/4d/4e 在基因层面无法区分** —— 三个血清型共享所有已发表的分子标记；
  需用 cgMLST 或血清学进一步判定。
- **IVb-v 是新出现的关注克隆** —— 4b 谱面中检出 lmo0737（Huang 2011
  "unusual 4b"；ST382/ST554 克隆）时，该规则先于 IVb 声明，变体优先胜出。
- **EGD-e 判为 IIc** —— 1/2a 参考基因组携带 lmo1118 而落入 IIc；这是 Doumith
  2004 原文记载的现象，不是工具假象。
- **水平基因转移是双向陷阱** —— 谱系 II 的 lmo0737 盒会在谱系间移动，罕见的
  ORF 标记水平转移也可能造成貌似 IIb 的假谱面；在流行病学上不太可能的语境里，
  单标记 IIb 判定需谨慎对待。
- **`prs` 是属级基因，并非 Lm 特异** —— 其他李斯特菌物种也携带它；prs 阳性但
  无任何血清群标记的分离株回退为 fallback，而不是被判为"非李斯特菌"。

回退判定 —— `untypeable (4a/4c, atypical profile, or non-Lm Listeria)` ——
是这五个标记无法给出答案时的诚实输出。

### vpa_ok（副溶血性弧菌 O:K，MIT，安装即带 typing）

`vpa_ok` 把 [indexofire/vpautils](https://github.com/indexofire/vpautils) 的两份副溶血
性弧菌血清型参考——`OAgc.gbk`（32 个 O 抗原基因簇位点）和 `CPSgc.gbk`（163 个荚膜多
糖位点）——合并为一个 `kind: cluster` 数据库。它是 `eco_dec`/`lmo_sero` 模式的
纯内置数据库：没有提供商、没有 source URL、没有 `gspec db fetch -d vpa_ok`。自带的
三 scheme typing 资产（`src/gspec/data/dbs/vpa_ok/typing.json`，由
`scripts/generate_vp_typing.py` 可复现生成）随之一并安装，筛查随之渲染
`gspec.cluster/2`，按文件给出 `o_group`、`k_group` 与组合出的
`serotype` `"{o_group}:{k_group}"`（回退 OUT/KUT）——一次扫描即得 O:K 血清型：

> **cluster profile。** cluster 数据库可携带 `cluster.json`
> （`gspec.cluster_profile/1`）选择不同的 cluster 引擎契约。当前使用
> `coverage_mode: "primary_secondary"`，用 minimap2 primary + secondary 的并集
> 计算 locus coverage，而不是历史的 primary-only；`fallback_evidence: true` 在
> `OUT`/`KUT` 时仍保留同家族的最佳 locus 和 coverage，不再把 locus 折叠成 `-`；
> cluster/2 的 `phenotypes` 条目同时给出 `locus_status` = `known` /
> `unknown_locus` / `none`，以及可选的 `locus_confidence` = `typeable` /
> `untypeable`（由 `locus_typeable_coverage` / `locus_typeable_identity` 定义）。
> 可选阈值字段只在对应 CLI 仍是历史默认值时提供数据库默认值。`vpa_ok` 自带该
> profile（Kaptive 风格 coverage + 50% gene-coverage floor + 50/90 typeable floors
> + fallback evidence），其他 cluster 数据库没有 profile，保持历史行为逐字节不变。

```console
$ gspec screen RIMD.fna --db vpa_ok --format json
{"schema": "gspec.cluster/2", ..., "phenotypes": {"o_group": {"phenotype": "O3"},
 "k_group": {"phenotype": "K6"}, "serotype": {"phenotype": "O3:K6"}}}
```

数据库内容为 **MIT**（经 vpautils，Bakta 注释），与 kaptive 提供商不同，许可上可再
分发——已解析快照作为内置库之一随 wheel 发布（入轮产物 8.3 MiB，在 30 MiB 预算
内），首次使用即零网络物化。入轮 typing 规格按位点重新计算序列唯一关键基因
（变异体折叠：OL4V1 → O4、KL20V1 → K20；未定型的 OLU* 位点不设规则，KLU61–KLU100
则带 locus-only KUT 规则，使回退时仍保留检出的 locus），并且该资产在构建与物化时
对位点做校验——上游 GBK 漂移会以 `TYPING_UNKNOWN_GENE` 失败，而不是静默安装。
已用真实基因组校准，RIMD 2210633 锁定
O3:K6（逐位点调参见规则 notes）。

## 各菌种基因面板：选择依据与结果解读

上面的表格说明每个内置数据库*包含*什么。本节说明为什么选这些基因，以及每个菌种的结果
该怎么读。发病机制部分是解读报告的背景知识；每个面板具有约束力的局限，仍然是
`gspec db info -d NAME` 打印的注意事项。

内置面板回答三类不同的问题，问题决定了命中该怎么读：

| 问题 | 面板 | 阳性结果的含义 |
|---|---|---|
| **它是哪个血清型 / 血清群？** | `sen_sero`、`shi_sero`、`vch_oagc`、`vpa_ok`、`cje_cps`、`cje_cpsv2`、`lmo_sero`、`lpn_sero`、`str_lancefield`、`sag_sero`、`pau_sero` | 该菌携带这一型别的抗原合成基因。血清型是一个**流行病学标签**——宿主范围、储存宿主、暴发溯源、疫苗血清型覆盖——不是毒力等级。 |
| **它携带哪些毒素和毒力基因？** | `eco_dec`、`vch_vf`、`vpa_vf`、`vpa_pai`、`cam_vf`、`sau_ent`、`cdi_vf`、`lpn_vf` | **遗传潜能。** 基因存在不等于表达，基因还可能不完整、被沉默或不在原来的遗传背景里。 |
| **它携带哪些耐药基因？** | 仅提供商数据库（`card`、`resfinder`、`ncbi` 等） | 由上游定义的内容，gspec 不做策展，基因选择是提供商的事。 |

两条贯穿所有面板的约定：

- **对照基因说明实验跑通了。** `uidA`、`ipaH_c`、`ompW`、`tuf`、`lpxA`、`nuc` 和
  `tlh` 是管家基因或物种标记，不是分型或毒力标记：它们只负责开门，对照缺失时读作
  `control gene absent`，而不是阴性结果。其中几个并不绝对专一（*C. coli* 模板也能打开
  `lpxA` 这道门；`prs` 在*李斯特菌属*层面），各面板的注意事项都有说明。
- **血清学是从基因读出来的，不是从血清。** 面板检测的是合成抗原的基因。抗原完全相同的
  孪生血清型（一个抗原式对应两个血清型）、未表达的相变异、溶源性转换，这类分型都看不
  见；凡有影响的地方面板都在注意事项里说明，解决办法是抗血清或 cgMLST。

### 肠道沙门菌（*Salmonella enterica*）—— `sen_sero`

肠道沙门菌有两类临床表现。非伤寒血清型（Typhimurium、Enteritidis、Heidelberg、
Newport）引起炎症性胃肠炎，多经食物传播，通常自限；伤寒类血清型（Typhi、
Paratyphi A/B/C）穿过肠壁并在巨噬细胞内存活，引起肠热症。**血清型（serovar）**是监测
的基本单位：宿主范围和储存宿主随它而定（Typhi 只感染人；Enteritidis——禽类和蛋；
Dublin——牛；Choleraesuis——猪；Gallinarum（含其生物型 Pullorum）——禽类），大多数参考实验室
和公共卫生系统都按名称报告。该面板覆盖 *S. enterica* 的全部六个亚种：抗原面板和抗原式表
同时包含肠道亚种与非肠道亚种行，差示 k-mer 签名 sidecar 则在分型时判定亚种。

血清型就是一个抗原式 **`O:H1:H2`**，面板为每个抗原各备一套参考序列（SISTR 的等位
基因；2,779 条抗原式记录，覆盖 2,670 个血清型名，其中 2,621 行可以叫出）。记录分三类：
2,767 条从 SISTR 的 WHO-2007 表转换而来——2,609 条按转换后的参考即可叫出，69 行靠 gspec 为
“参考序列与某个已声明抗原相同、只是名字不同”的抗原整理的四个**扩展类**到达（O:48 群，在
SISTR 的 FASTA 里叫 `Y`、表里写 `Y1`；Oakland 的第 2 相 `1,6,7` 与 Franken、California 的
`z67`，它们就是已声明的 `1,6` 和 `z6` 鞭毛蛋白；Dortmund、Melaka 的 `1,2,5`，是 `1,2` 鞭毛
蛋白——基因组读出已声明的抗原后，只有在没有一行精确匹配时才会到达这些行）；另有 158 行
（152 个血清型名：O:54 群、第 1 相 `z44`、`z60`、`z91`，第 2 相 `z64`、`1,(2),5` 等）保留并标记
`unreachable`，因为公开数据里没有任何序列能把它们的抗原与同族抗原分开——Uccle、Bulovka、
Mygdal、Aesch 仍是面板认识的名字，却永远叫不出；还有 12 个 **White-Kauffmann-Le Minor 方案
第 9 版（2007）**里 SISTR 的表所没有的血清型（Amberg、Aminatu、Bahrenfeld、Chichiri、Lindern、
Madelia、Martonos、Masembe、Midway、Moussoro、Oxford、Soahanina），由 gspec 整理。它们排在上游行之后，因为其中
10 个是上游某个血清型的孪生型——H 相相同、O 因子只在血清群 H 或 E1 内部不同（Midway
`6,14,24:d:1,7` 与 Florida `[1],6,14,[25]:d:1,7`），而面板按血清群字母存 O，分不开它们：
上游血清型仍是判定，孪生型进 RUNNER_UP。只有 Aminatu、Masembe、Oxford 有自己的抗原式
（`scripts/salmonella/wkl9_2007_supplement.tsv`）。

其余 158 行为什么仍不可达，是实测而不是推测（`scripts/salmonella/README.md`，2026-11-30）。第 1 相
`z44`（GenBank AY353512、AY353513）、`z91`（GQ280905）和第 2 相 `1,2,5`（三个 Dortmund 组装的 `fljB`）
都找到了参考序列，但每一条都落在某个常见抗原的等位基因多样性之内：作为参考加进面板后，在
24,939 个基因组上它们抢走了 Paratyphi B（23 个组装的 `b` 被读成 `z91`）、Poona、Texas、Memphis、
Claibornei、Detmold 和 Typhimurium 单相变异株的判定，所以面板不带它们。O:54 群方面，方案自己的
参考菌株（Borreze，NML 的闭合基因组 GCF_001975345.1）携带的是 B 群的 `rfb` 簇——O:54 因子在它的
14 个血清型里有 8 个是质粒决定的，根本不在 `wzx`/`wzy` 上。通过了语料检验的 gspec 整理参考，经
`import_upstream.py --antigen-references` 或 `scripts/salmonella/add_antigen_references.py` 加入。

| 家族 | 记录数 | 抗原是什么 | 怎么读 |
|---|---|---|---|
| **O**——菌体抗原 | 46 个血清群共 331 条参考（各群 `rfb` 簇的 `wzx`/`wzy` 基因） | 脂多糖的 O 多糖。耐热，三者中最保守，因此定义血清群：A 为 O:2，B 为 O:1,4,[5],12，C1 为 O:6,7，C2-C3 为 O:6,8，D1 为 O:9,12。 | 抗原式的第一根轴。溶源性转换可以增加一个因子（O:1、O:14、O:15、O:20、O:34 以及 H 群的 O:6 印作 `_n_`），方括号里的因子是可选的。 |
| **H1**——1 相鞭毛蛋白 | 651 条 `fliC` 参考，62 个抗原 | 1 相表达的鞭毛蛋白（`i`、`g,m`、`d`、`z10`、`r`）。 | 第二根轴。1 相鞭毛蛋白是 TLR5 的配体，驱动肠道炎症。 |
| **H2**——2 相鞭毛蛋白 | 470 条 `fljB` 参考，25 个抗原 | 第二种鞭毛蛋白 `fljB`，当可倒置的 `hin` 启动子处于"开"的方向时表达（`1,2`、`1,5`、`e,n,x`、`z6`）。 | 第三根轴。没有功能性 `fljB` 的血清型是**单相**的，抗原式以 `-` 结尾（Enteritidis 的 `g,m:-`、Typhimurium 单相变异株的 `i:-`）。 |
| **亚种特征** | 60,000 个差示 31-mer，不是基因 | 基因组属于六个亚种中的哪一个（*enterica*、*salamae*、*arizonae*、*diarizonae*、*houtenae*、*indica*）。 | 仅靠抗原基因决定不了亚种；面板随附的 k-mer 签名可区分六个亚种，筛查把胜出者记为合成的 `subspecies_<name>` 行。分型将其与抗原式结合：肠道亚种报告血清型名，非肠道亚种则用各自的抗原式行报告 `罗马数字 O:H1:H2`。 |

有几对血清群共用整个抗原簇、只差一个酶，面板把这些酶作为裁决标记：

| 标记 | 是什么 | 区分 |
|---|---|---|
| `o_disc_rfbS_A` / `o_disc_rfbS_D1` | RfbS，O 重复单元中副伤寒糖/泰威糖的生物合成酶 | A（O:2）与 D1（O:9） |
| `o_disc_wbaV_D1__*` / `o_disc_wbaV_D2__*` | WbaV，O 重复单元的糖基转移酶，两群之间相差 7 个 SNP | D1（O:9,12）与 D2（O:9,46） |
| `o_disc_wbaP_E1__1` / `o_disc_wbaP_E4__1` | WbaP，O 抗原的起始转移酶 | E1（O:3,10）与 E4（O:1,3,19） |
| `o_disc_O22_*`、`o_disc_O23_*` | 溶源性转换安装的 O:22 和 O:23 特异性 `galE` + 糖基转移酶模块 | 只差 O:22/O:23 的血清型对（Ibadan/Mississippi、Friedenau/Wichita 等） |

四个标记——外加一行抗原式——只给判定加注，不改变判定：

| 标记 | 是什么 | 加的备注 |
|---|---|---|
| `special_sdf` | Enteritidis 特异性 PCR 使用的 Sdf I 标记序列 | `Sdf I detected: characteristic of commonly circulating Enteritidis` |
| `special_oafA` | OafA，在 O 重复单元上生成 O:5 因子的 O-乙酰转移酶 | 存在：`O:5 may be positive`。在 Typhimurium 判定上缺失或截断：**O5 阴性变异株**（不产生 O:5，如 Copenhagen）。存在只作备注，因为基因存在不能证明表位得以表达。 |
| `special_gntR_dtplus` / `special_gntR_dtminus` | STM3356（`gntR`）的两个等位基因，相差一个 SNP，决定 D-酒石酸发酵 | `dt+` 是常见的生物型 *Paratyphi B* var. *Java*（SeqSero2 打印为 `var. L(+) tartrate+`）；`dt-` 是经典的伤寒型 *Paratyphi B*。**抗原式完全相同**，临床表现不同。 |
| —（`I 1,4,[5],12:r:-`，无标记） | 抗原式这一行本身：WHO 表里它没有血清型名 | 判定仍是抗原式，备注说明文献把这类菌株称作 **Heidelberg 单相变异株**（`4,[5],12:r:1,2`；其 `fljB`–`fljA` 区被质粒 DNA 取代——Li 等 2021，*Front. Microbiol.* 12:777817）。 |

读结果：

- 抗原式匹配到唯一一行时 `PHENOTYPE` 是血清型名，WHO 表里没有名字时就是抗原式本身。
  `1,4,[5],12:i:-` 被命名为 **`Typhimurium monophasic variant`**。`1,4,[5],12:r:-` 不是
  有名字的血清型：仍报抗原式，文献里对这类菌株的叫法写在备注里。
- **孪生血清型按约定命名，或者把名字全部报出。** 几个血清型共用一个抗原式时，面板
  报告常见的那个，另一个列在 `RUNNER_UP`（`naming_priority`：Goldcoast 优先于 Brikama，
  Bovismorbificans 优先于 Hindmarsh，Newport 优先于 Bardo，Gallinarum 优先于 Pullorum——
  White-Kauffmann-Le Minor 方案把 Pullorum 列为 Gallinarum 的一个生物型，不再是独立的
  血清型）。有一个抗原式不该由约定偏向任何一个名字，带 `report: all` 的规则把它全部
  报出：`6,7:c:1,5` 报 **`Paratyphi C or Choleraesuis or Typhisuis`**（是哪一个要靠
  生化试验）。`9,12:l,v:1,5` 报 **Panama**：Houston 共享同一抗原式，只差溶原性的 O:1
  因子，因此 Houston 进入 `RUNNER_UP`，备注建议在需要区分时做 O:1 凝集试验（本地分离株
  血清学均为 Panama；SeqSero2 也把 Houston 改名为 Panama）。有一条规则
  只对“没有第二相”的读法生效（`scope: h2_absent`）：`C2-C3:z4,z23:-` 既可以由 Corvallis
  （`8,20:z4,z23:z6`）的“第二相可缺失”行到达，也可以由 Chailey（`6,8:z4,z23:e,n,z15`）的
  同类行到达，而 O 抗原只读到群，所以面板报 **Corvallis**，抗原式为 `8,[20]:z4,z23:-`，
  Chailey 列在 `RUNNER_UP`；读到了第二相的 Chailey 仍是 Chailey。
- **gspec 读的是基因，不是正在表达的鞭毛蛋白。** 一个只处于 1 相的培养物仍然携带
  `fljB`，按两个相分型；对这株菌做玻片凝集会漏掉 H2。
- **中文血清型名需显式开启。** 内置面板的 `serotype.json` 携带 `serovar_names_zh`
  （面板全部 1,534 个有名称的血清型及变种，整理自 `scripts/salmonella/serovar_names_zh.tsv`；
  非肠道亚种的抗原式标签保持抗原式）；`gspec typing --serovar-lang zh` 以简体中文输出
  （见[分型方案](./typing.zh.md)）。默认输出不变。
- **血清型不是毒力等级**，而且存在抗原看不见的生物型：Gallinarum（连同它的生物型
  Pullorum）和 Berta 读作 Enteritidis（`9,12:g,m:-`）；`6,7:c:1,5` 报为
  `Paratyphi C or Choleraesuis or Typhisuis`。用 cgMLST 或生化试验区分。
- 在 12,530 个带标签的 RefSeq 组装上，判定与 RefSeq 血清型标签的一致率为 85.9%；加上 mash 初筛补上
  抗原基因没读出的 O 群之后是 87.5%（见下）；其余大部分是命名约定（单相 Typhimurium、抗原孪生、
  `var.` 标签），抗原式确实判错的占 5.4%。
- **mash 初筛补上抗原基因做不出的判定。** O 抗原基因位于重复序列丰富的簇里，短读长组装一旦断在这里就读不出
  O 群：`-:i:1,2`，对所有血清群二义——RefSeq 语料里初筛前占 2.6%，初筛后 0.6%。带标签的参考基因组 sketch 库回答的是
  另一个问题——基因组像其中哪一个——面板只在抗原证据留有空缺时才用它（`neighbours` 规则，
  `scripts/salmonella/neighbour_rules.json`；筛表怎样记录邻居见 [mash 初筛](./screen.zh.md#mash-prescreen)）：
    - mash 距离 0.05 以内最近的 5 个标签是**候选**：把面板裁剪到它们抗原式所含的抗原再评估一次；裁剪后的判定叫出了
      候选之一、而完整面板没能定下名字时采用它——或者完整面板叫出的血清型与候选矛盾、而最近的候选在 0.002
      以内时也采用它；
    - 没读出 O 群但读出了第 1 相时，距离 0.005 以内、O 群一致的候选补上 O 群，再查一次表；判定的置信度封顶为
      medium，备注里写明（`O: C1 inferred from the nearest reference genomes (Thompson 99.95%); the O-antigen
      genes were not read`）。没读出第 1 相的基因组绝不单凭邻居命名。

  在 12,530 个带 RefSeq 标签的组装和 4,169 个“标签、SISTR、SeqSero2 三方一致”的下载基因组上实测，每个基因组自己
  的组装不列入它的邻居：与标签一致的判定分别多 199 和 194 个（85.9 → 87.5%，88.2 → 92.9%），原本与标签一致的没有
  一个变错，RefSeq 语料未解决的判定从 326 降到 72。结果对候选个数不敏感（5 个和 10 个给出相同的判定）。初筛让
  筛表多花 9% 的时间（每个基因组 0.11 秒）、定型多花 11%；表里每个邻居标签多一行 `mash__<label>`，每个基因组最多
  10 行。邻居从不单独命名血清型——孪生血清型和 O 变异型共享同一基因组——所以已定下的判定只有被很近的邻居否定时
  才让步，裁剪后的判定只能叫出邻居提出的血清型（或它的孪生）。库随面板一起进 wheel：3,405 个 sketch（其中 203 个是
  实验室自己的参考培养物，其余是 INSDC 组装）压缩为 2.7 MiB 放在面板旁边，首次使用时解压进已安装的数据库，所以初筛
  无需自备库；已安装数据库目录下的 `mash.json` 或筛表的 `--mash-library` 选项仍可替换它，没有库时筛表就是原来的筛表。

### 志贺菌（*Shigella*）—— `shi_sero`

志贺菌引起细菌性痢疾：感染剂量极低，经 M 细胞侵入结肠上皮，诱导巨噬细胞凋亡并引发强烈
炎症，表现为黏液脓血便和里急后重。*S. dysenteriae* 1 型另带志贺毒素，是溶血性尿毒综合
征和最高病死率的原因。**血清型**决定流行病学和疫苗开发（*S. sonnei* 和
*S. flexneri* 2a 是主要的候选），而变化的是抗原；侵袭机制为四个种所共有。

| 标记 | 是什么 | 为什么选它 |
|---|---|---|
| `ipaH_c`（对照，两个片段） | IpaH，侵袭质粒的效应蛋白。该基因在毒力质粒**和**染色体上有多个拷贝，因此是标准的*志贺菌*/EIEC 诊断靶标。 | 对照基因：`ipaH_c` 缺失 → `Not Shigella/EIEC`。拆成两个不重叠片段，使分歧的 `ipaH` 等位基因仍能检出。 |
| `ipaB` | IpaB，mxi-spa 三型分泌系统的易位蛋白。它在宿主膜上成孔，进入巨噬细胞后激活 caspase-1 并释放 IL-1β。 | 确认侵袭位点；*志贺菌*与 EIEC 共有。 |
| `Sd1_rfp` | *S. dysenteriae* 1 型的 O 抗原基因（`rfp`），其他 *S. dysenteriae* 型没有 | 与 `Sd1_wzx` 同时存在即为 *S. dysenteriae* 1 型——志贺杆菌血清型；`Sd1_wzx` 单独存在读作 `S. dysenteriae 1 (rfp-)`。 |
| `Sd*_wzx`/`wzy`、`Sb*_wzx`/`wzy`、`Sf6_wzx`/`wzy`、`Ss_wzx`/`wzy` | 各血清型 `rfb` 区的 O 抗原翻转酶（`wzx`）和聚合酶（`wzy`） | 血清型本身。O 抗原基因具有血清型特异性且位于同一个簇，每型一对基因即可直接从组装读出。 |
| `wbaM` | 一个 O 抗原生物合成基因，在*S. boydii* 10 型中完整，在 6 型中被 IS629 插入失活 | 通过比对起点区分*S. boydii* 6 型与 10 型。 |
| `heparinase` | 与*S. boydii* 20 型 O 抗原区共存的一个肝素酶基因 | `Sb1_wzx` + `heparinase` 为*S. boydii* 20 型；仅 `Sb1_wzx` 为*S. boydii* 1 型。 |
| `Ss_methylase` | *S. sonnei*的 O 抗原修饰甲基转移酶 | `Ss_wzx` + 甲基转移酶：*S. sonnei***I 相**（光滑型，有 O 抗原，即毒力型）。甲基转移酶 + `cadA` 而无 `Ss_wzx`：**II 相**，丢失了 O 抗原，无毒力。 |
| `cadA` | 镉抗性（阳离子转运 ATPase） | *S. sonnei* II 相的生化标记。 |
| `gtrI`、`gtrIC`、`gtrII`、`gtrIV`、`gtrV`、`gtrX`、`Oac`、`Oac1b`、`Xv` | **质粒介导的 O 抗原修饰**：噬菌体来源的糖基转移酶（`gtr`）和 O-乙酰转移酶（`oac`），修饰共用的*S. flexneri* O 抗原 | *S. flexneri* 1–5 型、X 和 Y 共用同一个基础 O 抗原；葡萄糖化和乙酰化的模式区分 1a 与 1b、2a 与 2b、3a 与 3b，以及各变异株（`Xv`、`Yv`、`2av`）。 |
| `EclacY` | 乳糖透性酶 | *志贺菌*经典上不发酵乳糖；`lacY` 支持是发酵乳糖的 EIEC。 |

63 条规则覆盖*S. dysenteriae* 1–15 型、*S. boydii* 1–20 型、*S. flexneri* 1a–5b、X、Y
及其变异株，以及*S. sonnei* I/II 相。一组标记同时符合两个血清型时保持
`No prediction (multiple marker sets)`——不靠声明顺序决定。

### 致腹泻大肠埃希菌（*Escherichia coli*）—— `eco_dec`

*E. coli* 多数是共生菌。致腹泻致病型（pathotype）以不同机制致病，面板就是 Kaper–Nataro–
Mobley 致病型框架的标记化：

| 致病型 | 疾病 | 标记 | 标记的作用 |
|---|---|---|---|
| **EHEC / STEC** | 血性腹泻；溶血性尿毒综合征（O157:H7） | `stx1a`、`stx1b`、`stx2a`、`stx2b`；EHEC 另需 `escV` | 志贺毒素：**A 亚基**是 N-糖苷酶，使 28S rRNA 失活、让内皮细胞的蛋白合成停止（HUS 的基础）；**B 亚基**是结合 Gb3 受体的同源五聚体。`stx` 加 LEE 标记为 EHEC；无 LEE 标记为 STEC。 |
| **EPEC** | 婴儿水样腹泻 | `escV` + `bfpB`（典型）；仅 `escV`（不典型） | `escV` 是 LEE（肠上皮细胞消除位点）三型分泌注射体的核心组分，注射体造成附着-消除病变。`bfpB` 是束状菌毛的外膜脂蛋白，即典型 EPEC 的黏附素。 |
| **ETEC** | 旅行者腹泻；低收入地区儿童腹泻的主要病因之一 | `lt`、`sth`、`stp` | **LT** 是耐热性差的肠毒素，属霍乱毒素家族：ADP-核糖基化 Gs，升高 cAMP。**STh 和 STp** 是耐热肠毒素，激活鸟苷酸环化酶 C，升高 cGMP。两者都打开 CFTR，使氯离子和水涌入肠腔。 |
| **EIEC** | 痢疾，与*志贺菌*无法区分 | `invE` | 侵袭质粒三型分泌系统的守门蛋白；没有它细菌不能侵袭。 |
| **EAEC** | 迁延性腹泻 | `aggR`（`risk_monitoring` 要求）；`pic`、`astA` | `aggR` 是 AraC 家族的主调控因子，打开聚集性黏附装置（"堆砖"样黏附和生物膜）。`pic` 是降解黏蛋白的丝氨酸蛋白酶自主转运蛋白；`astA` 是 EAST-1，一种耐热毒素。 |
| 对照 | — | `uidA` | β-D-葡萄糖醛酸酶，经典的*E. coli* 标记（MUG 试验的基因）。 |

两个 scheme 共用这些标记，只差一条规则：`gb4789_6`（国家标准）以 `aggR`/`pic`/`astA`
任一判定 EAEC，`risk_monitoring` 要求 `aggR`，因为 `pic` 和 `astA` 在 EAEC 之外有近缘
同源物。

读结果：

- **规则按严重程度声明**（EHEC > STEC/EPEC > ETEC > EIEC > EAEC）。混合致病型报告
  较严重的那个，另一个进入 `RUNNER_UP`。
- **致病型是标记谱，不是表型。** 没有任何标记能证明毒素表达，这些基因全都在可移动
  元件上。
- `stx` 分型止于亚家族（`stx1a/b`、`stx2a/b`）；`stx2c`、`stx2d` 等变异体读作最接近的
  已收录亚家族。

### 霍乱弧菌（*Vibrio cholerae*）—— `vch_vf`、`vch_oagc`

霍乱是分泌性腹泻，量极大——"米泔水"样便，脱水可在数小时内致死——经污染的水和食物
传播。只有 O1 和 O139 两个血清群引起流行性霍乱，而且必须携带霍乱毒素：**O 血清群和
产毒性是两个独立的问题**，所以 gspec 把它们放在两个面板里。

`vch_oagc` 回答血清群：

| 标记 | 是什么 | 为什么选它 |
|---|---|---|
| 190 个 OL 位点 | 全球参考菌株的 O 抗原基因簇（`wzx`、`wzy`、糖修饰基因），Murase 2022 | 脂多糖 O 多糖是血清群抗原，也是血清群特异性保护性免疫的靶标——疫苗按 O1 和 O139 配方的原因。 |
| `VCH_OMPW_CONTROL`（对照） | `ompW` 的 CDS——外膜蛋白 W，Nandi PCR 的*霍乱弧菌*物种标记 | 物种门控。 |

`vch_vf` 回答产毒性和生物型。霍乱毒素及其菌毛由 CTXφ 丝状噬菌体携带，这种噬菌体只
感染表面有毒素共调控菌毛的细菌：

| 标记 | 是什么 | 为什么选它 |
|---|---|---|
| `ctxA` | 霍乱毒素**A 亚基**：ADP-核糖基化 Gsα，使腺苷酸环化酶持续开启 | 活性毒素；cAMP 升高打开 CFTR，引起氯离子和水丢失。O1 或 O139 分离株带 `ctxA` 和一条 `ctxB_*` 记录就是霍乱的定义。 |
| `ctxB_classical`、`ctxB_eltor` | 霍乱毒素**B 亚基**（结合 GM1 的五聚体），作为两个等位基因 | 等位基因标记生物型谱系——古典生物型（第六次大流行）或埃尔托生物型（第七次大流行，以及 O139）。 |
| `tcpA_classical`、`tcpA_eltor`、`tcpA_o139` | **毒素共调控菌毛**的主要菌毛蛋白，按等位基因 | TCP 是肠道定植因子，也是 CTXφ 的受体；等位基因独立地印证生物型。 |
| `zot`、`ace` | 闭带连接毒素（zonula occludens toxin）和辅助霍乱肠毒素，CTXφ 编码的另外两种毒素 | `ctxAB` 之外的 CTXφ 携带证据：`zot` 松弛紧密连接，`ace` 改变离子转运。 |
| `cep`、`orfU` | CTXφ 的核心编码菌毛蛋白和一种次要衣壳蛋白 | 噬菌体的结构与组装；只要有前噬菌体就在，不论有无毒素基因。 |
| `rstR`、`rstA`、`rstB` | RS2 区：CTXφ 的阻遏蛋白、复制起始蛋白和一种复制蛋白 | 第二个独立的 CTXφ 特征；不完整或有缺陷的前噬菌体可能丢失 `ctx` 而保留 RS2。 |

读结果：

- **产毒 O1/O139**（`VCH_OMPW_CONTROL` + `vch_oagc` 的 O1 或 O139 判定 +
  `ctxA` 和一条 `ctxB_*` 记录）即霍乱，
  应报告。不产毒的 O1 有血清群而没有疾病。
- 标记存在是潜能，不是表达；CTXφ 可能不完整、有缺陷或丢失。
- OL 判定是**位点匹配，不是血清学证实的血清群**。稻叶型与彦岛型（相变异的 `wbeT`
  甲基转移酶）不作区分，`OUT` 表示没有参考位点匹配。

### 副溶血性弧菌（*Vibrio parahaemolyticus*）—— `vpa_vf`、`vpa_ok`、`vpa_pai`

副溶血性弧菌是食源性胃肠炎的首要病因（生的或未煮熟的贝类，温暖月份）：水样腹泻伴腹部
绞痛。三个面板覆盖它的三条轴。

`vpa_vf`——溶血素，回答毒力问题：

| 标记 | 是什么 | 为什么选它 |
|---|---|---|
| `tlh`（对照） | 不耐热"溶血素"，实为一种分泌型脂肪酶/卵磷脂酶 | 几乎所有副溶血性弧菌都携带，其他物种没有——FDA-BAM 的物种靶标。与毒力无关。 |
| `tdh` | 耐热直接溶血素，一种成孔细胞毒素 | **神奈川现象**（Wagatsuma 琼脂上的 β 溶血）背后的基因，是胃肠炎的主要毒力因子；临床分离株的标记。 |
| `trh`（TRH1、TRH2 等位基因） | TDH 相关溶血素，`tdh` 的同源物 | 标记 `tdh` 阴性但仍有致病性的菌株（常为脲酶阳性）。一个基因名，等位基因在登录号里。 |

`vpa_ok`——**O:K 血清型**：O 抗原（脂多糖）基因簇（`OL*` 位点）和荚膜多糖基因簇
（`KL*` 位点）。荚膜是抗吞噬的表面抗原，即凝集试验的 K 抗原。O:K 是流行病学标签——
1995 年出现的大流行克隆（pandemic clone）是 **O3:K6** 及其血清变异型（O4:K68、O1:K25、O1:KUT）——
`OUT`/`KUT` 表示位点与本面板的参考不匹配。

`vpa_pai`——十个毒力岛，各作为一个位点：

| 位点 | 携带什么 | 为什么选它 |
|---|---|---|
| VPaI-7（109 个基因） | `tdh` 和一套三型分泌系统（T3SS2β） | 使菌株具有溶血和细胞毒性的岛；大流行谱系的标记。 |
| VPaI-10 | 六型分泌系统 1（T6SS1） | 种间竞争和在环境中的存活；临床菌株的另一个效应因子岛。 |
| VPaI-1…6、8、9 | 多为假定蛋白、噬菌体整合酶/转座酶、限制-修饰系统 | 标记大流行克隆的"1995 年后"岛；其中几个也出现在环境菌株中。存在是谱系证据，本身不是毒力结论。 |

读结果：只有 `tlh` 是不产毒的副溶血性弧菌（常见的环境分离株）；`tdh` 或 `trh` 使它成为
潜在病原菌——在基因层面等同于神奈川阳性。除位点岛外，这些面板不包括其他三型分泌系统。

### 空肠弯曲菌（*Campylobacter jejuni*）—— `cam_vf`、`cje_cps`、`cje_cpsv2`

空肠弯曲菌是全球最常见的细菌性胃肠炎病因（禽类、交叉污染、生乳）：通常自限，常为血性
腹泻。它的重要性在后遗症——**吉兰–巴雷综合征**和反应性关节炎——源于脂寡糖（LOS）与人
神经节苷脂之间的分子模拟。

`cam_vf`——毒力与 LOS 模拟标记（仅筛查）：

| 标记 | 是什么 | 为什么选它 |
|---|---|---|
| `cdtA`、`cdtB`、`cdtC` | **细胞膨胀性毒素**：CdtB 是切割宿主 DNA 的 DNase，使细胞周期停滞；CdtA 和 CdtC 负责递送 | 损伤上皮细胞和免疫细胞；参与炎症表现。 |
| `ciaB` | 弯曲菌侵袭抗原 B，经鞭毛输出 | 上皮细胞充分侵袭所必需。 |
| `virB4`、`virB8`、`virB9`、`virB10`、`virB11` | pVir 质粒的四型分泌系统 | 在多种模型中与侵袭相关；标记 pVir 的携带。 |
| `hcp` | 溶血素共调控蛋白（TssD），六型分泌系统的结构组分 | T6SS 标记。 |
| `cstII`、`cgtA`、`cgtB`、`wlaN` | LOS 生物合成：一种唾液酸转移酶、两种半乳糖基转移酶和一个 LOS 生物合成基因 | 共同构建模拟 GM1 和 GD1a 神经节苷脂的 LOS——提高吉兰–巴雷风险的结构。 |
| `ggt` | γ-谷氨酰转肽酶 | 使细菌从宿主谷胱甘肽获取谷氨酰胺；帮助定植并损伤上皮细胞。 |

`cje_cps` / `cje_cpsv2`——**Penner 血清型**。Penner 型是耐热的荚膜抗原：荚膜是菌体最
外层，介导血清抗性和上皮黏附，由于其基因含可相变异的同聚物区段而变化极大。`cje_cps`
筛查 Poly 多重 PCR 的 36 个扩增子；`cje_cpsv2` 匹配完整的荚膜位点（31 个类别），是
生产面板。Penner 分型是流行病学工具，也是血清型–GBS 关联研究的基础。

读结果：`cam_vf` 的基因**受相变异调控或仅部分携带**——某个 LOS 基因阴性并不能排除其他
等位基因造出模拟性的 LOS；这个面板既不鉴定物种（用 `lpxA` 或 `cpn60`），也不做荚膜
分型。

### 金黄色葡萄球菌（*Staphylococcus aureus*）—— `sau_ent`

葡萄球菌性食物中毒是中毒而非感染：食物（火腿、乳制品、由人携带者处理的奶油夹心点
心）中预先生成的肠毒素被食入后在 1–6 小时内起效——突然呕吐、恶心、腹泻，一天内缓
解。中毒性休克综合征毒素 1 引起全身性的中毒性休克综合征。两者都是**超抗原**：不论
抗原特异性地交联 MHC II 类分子与 T 细胞受体，释放大量细胞因子，还刺激触发呕吐的迷走
神经末梢。它们耐热、抗蛋白酶，烹饪不能去除。这些基因位于可移动元件上——前噬菌体
（`sea`、`see`）、致病性岛（`seb`、`sec`、`tsst1`、`egc` 簇）、质粒（`sed`、`sej`、
`ser` 等）——并在菌株间转移。

| 类别 | 基因 | 是什么 | 怎么读 |
|---|---|---|---|
| 经典肠毒素 | `sea`、`seb`、`sec`、`sed`、`see` | SEA–SEE，最初血清学分出的型 | 公认的葡萄球菌食物中毒病因（最常见的是 SEA 和 SED）。`sec` 含 SEC3 和牛源等位基因。 |
| 新一代（`egc` 簇） | `seg`、`sei`、`sem`、`sen`、`seo`、`seu`、`sey` | 在临床和共生菌株中广泛存在的肠毒素基因簇 | 部分有致吐活性的证据，其余只是推断；单独存在不构成食物中毒的证据。带 `sei`、`sen`、`seu` 的变异等位基因。 |
| 类肠毒素（SEl） | `sel26`、`sel27`、`sel28`、`sel30`、`sel31`、`sel32`、`sel33`、`selV`、`selX`、`selZ`、`selu2` | 按与肠毒素的序列同源性归类 | **并非全部证实有致吐活性**；把它们当作肠毒素报告会高估风险。`selu2` 就是通称 SElW 的基因；SEl30 与 SE01 是同一个基因的两次发现。 |
| 已验证的新型 | `se02` | 2004 年东京暴发中的新型肠毒素，致吐活性和超抗原活性均已验证 | 后来发现的型中两者都得到验证的一个。 |
| 中毒性休克 | `tsst1` | TSST-1（另带一个牛源 SaPI 等位基因） | 中毒性休克综合征（经期相关、创伤）。 |
| 对照 | `nuc` | 耐热核酸酶 | 物种门控；其缺失不支持*金黄色葡萄球菌*。 |

基因存在是**产毒潜能，不是毒素生成**：表达取决于菌株、生态位和生长条件，食物或分离株
在此处阳性仍需免疫学检测（ELISA）或表达证据。

### 单核细胞增生李斯特菌（*Listeria monocytogenes*）—— `lmo_sero`

李斯特菌病是一种侵袭性疾病——脑膜炎和脑炎、败血症、流产和死胎、新生儿脑膜炎——病死率
约 20–30%。经即食食品传播（熟肉制品、未经巴氏消毒的乳制品），高危人群为孕妇、新生
儿、老年人和免疫功能低下者。*L. monocytogenes* 是兼性胞内病原菌；血清型 **1/2a、
1/2b、1/2c 和 4b** 占人感染病例的绝大多数，4b 在流行中占比过高。

五个标记来自 Doumith 的多重 PCR，按携带哪个谱系特异基因把血清型归入血清群：

| 标记 | 是什么 | 在 scheme 中的作用 |
|---|---|---|
| `prs`（对照） | 磷酸核糖焦磷酸激酶 | *李斯特菌属*，而非该物种——它负责门控。 |
| `lmo0737` | 谱系 II 盒中的一个假定蛋白 | IIa 和 IIc 所必需（1/2a、3a、1/2c、3c）；被 4b 菌株水平获得即构成 IVb-v。 |
| `lmo1118` | 一种甲基化酶样蛋白 | 把 IIc（1/2c、3c）与 IIa（1/2a、3a）分开。 |
| `ORF2819` | TetR 家族转录调控因子 | scheme 另一侧的标记：IIb、IVb 和 IVb-v 所必需。 |
| `ORF2110` | 推定的丝氨酸蛋白酶 | 把 4b 组（IVb）与 IIb 分开。 |

| 判定 | 血清型 | 标记谱 | 临床解读 |
|---|---|---|---|
| `IIa` | 1/2a、3a | `lmo0737` | 1/2a 是多数散发病例的血清型。 |
| `IIc` | 1/2c、3c | `lmo0737` + `lmo1118` | |
| `IIb` | 1/2b、3b、7 | `ORF2819` | |
| `IVb` | 4b、4d、4e | `ORF2819` + `ORF2110` | 流行血清型；4b、4d、4e 共用全部分子标记。 |
| `IVb-v` | 4b 变异株 | `ORF2819` + `ORF2110` + `lmo0737` | 新出现的关注对象（ST382/ST554 克隆）。 |

血清群不是谱系，也不是毒力结论：低毒力、无细胞毒性的菌株携带同样的标记谱。

### 嗜肺军团菌（*Legionella pneumophila*）—— `lpn_sero`、`lpn_vf`

军团菌病是一种非典型肺炎，病死率约 5–10%，通过吸入水系统（冷却塔、热水管道）产生
的气溶胶感染，从不在人与人之间传播。庞蒂亚克热是轻症、自限的形式。*L. pneumophila*
是变形虫和巨噬细胞的兼性胞内寄生菌：**Dot/Icm 四型分泌系统**注入数百种效应蛋白，重
编宿主细胞以让细菌复制。

| 面板 | 内容 | 回答什么 |
|---|---|---|
| `lpn_sero` | 血清群 1–15 的 16 个脂多糖 O 抗原生物合成位点（`lpg0745`–`lpg0779`），Nakaue 2021 | **血清群**。血清群 1 引起大多数疾病；LPS 位点也是暴发调查中单抗亚组分分型的基础。SG3/15 和 SG6/12 是序列相同的复合群。 |
| `lpn_vf` | LegionProfiler 为 Philadelphia-1 菌株列出的 275 个毒力因子蛋白——Dot/Icm 装置及其易位效应蛋白、运动与黏附系统、营养获取 | 分离株携带哪些毒力因子。仅筛查；不含 Huber 的 VF 计数风险分类器。 |

两者的内容均源自 SG1；非 SG1 分离株会被少计。血清群分型需要组装（仅限 contig）。

### 链球菌属（*Streptococcus*）—— `str_lancefield`、`sag_sero`

**兰斯菲尔德（Lancefield）抗原**是鼠李糖–GlcNAc 细胞壁多糖，由 `gac`/`gcc` 位点合成。
它是 β 溶血性链球菌的经典分群，群别是第一层临床线索：

| 群 | 物种 | 疾病 |
|---|---|---|
| A | 化脓性链球菌（*S. pyogenes*，GAS） | 咽炎、猩红热、脓疱疮、侵袭性坏死性筋膜炎；链球菌感染后风湿热和肾小球肾炎。 |
| B | 无乳链球菌（*S. agalactiae*，GBS） | 新生儿败血症和脑膜炎（因此有孕期筛查和产时预防用药）；牛乳腺炎。 |
| C | 停乳链球菌似马亚种（SDSE）；马链球菌（*S. equi*，动物） | 人的咽炎和侵袭性感染；马的腺疫。 |
| G | 停乳链球菌似马亚种、犬链球菌（*S. canis*） | 皮肤和软组织感染、老年人的菌血症。 |

`str_lancefield` 包含抗原位点窗口中各群特有的关键基因（`gA1`–`gA4`、`gB1`–`gB4`、
C 群两个位点变异型的 `gC1`–`gC8`、`gG1`–`gG4`）以及 `tuf`（延伸因子 Tu）对照。一个群
并不总对应一个物种：C 群和 G 群各含多个物种；GAS、GBS 和肺炎链球菌的 emm/血清型分型
是另外的面板。

`sag_sero` 按**荚膜多糖**对 GBS 分型，即血清型 Ia、Ib、II–IX 的基础。荚膜是抗吞噬的
毒力因子，也是疫苗靶标：血清型分布决定疫苗覆盖，**III 型**——由高毒力克隆 CC17 携
带——是从新生儿侵袭性感染中最常分离到的血清型。记录是 `cps` 位点的可变区；第二个
scheme 在 SNP 水平（99.3% 一致性）把 III 型分成 I–IV 亚型。无荚膜的菌株为
`non-typeable`。

### 铜绿假单胞菌（*Pseudomonas aeruginosa*）—— `pau_sero`

铜绿假单胞菌是医院和囊性纤维化患者的机会性病原菌：呼吸机相关肺炎、烧伤创面、尿路和
血流感染，具有固有耐药性（低通透性、外排、AmpC）和高风险耐药克隆。其 **O 特异性抗
原**——B 带脂多糖，区别于共有的 A 带抗原——是国际抗原分型方案（IATS）的血清群
（O1–O20）。血清群分型服务于流行病学和疫苗开发（若干 LPS–结合疫苗候选），一些高风险
克隆按血清群界定（ST235 为 O11）。

| 标记 | 是什么 | 为什么选它 |
|---|---|---|
| `O1`–`O17`（13 个位点；缺 O5、O14、O16） | 各血清群的 O 特异性抗原基因簇参考（pasty / PAst 2.0） | 血清群本身。 |
| `wzyB` | B 带 O 抗原聚合酶 | 单独报告：它的存在说明合成了 B 带抗原，但不说明是哪一个。 |

O5 **不在**参考集中，O5 菌株（PAO1）与 O2 以 99.8% 的一致性交叉反应——疑似 O5 却判
为 O2 时需要别的方法确认。

### 艰难梭菌（*Clostridioides difficile*）—— `cdi_vf`

艰难梭菌引起医疗卫生相关的腹泻和结肠炎，继发于抗生素对肠道菌群的破坏：在医院获得的
芽孢在正常菌群被抑制时萌发。毒素使上皮细胞的小 GTP 酶（Rho、Rac、Cdc42）葡萄糖基化，
破坏细胞骨架和紧密连接——导致腹泻，严重时为假膜性结肠炎。高毒力谱系（核糖体型
027/BI/NAP1、078）还携带二元毒素，引起更严重的疾病和更多的复发。

| 标记 | 是什么 | 为什么选它 |
|---|---|---|
| `tcdA` | **毒素 A**，来自毒力岛（PaLoc）的葡萄糖基化肠毒素 | 经典的肠毒素；A−/B+ 菌株没有它，但仍有致病性。 |
| `tcdB` | **毒素 B**，PaLoc 的葡萄糖基化细胞毒素 | 致病所必需；它的存在定义一株产毒菌株。 |
| `cdtA`、`cdtB` | **二元毒素 CDT**：ADP-核糖基转移酶亚基和结合/易位亚基 | 使肌动蛋白 ADP-核糖基化；由高毒力核糖体型携带，是更严重疾病的标记。 |

读结果：`tcdA`/`tcdB` 阳性意味着是一株**产毒**艰难梭菌；它是否正在致病是临床问题——
无症状携带很常见。二元毒素基因见于少数菌株，且独立于 PaLoc。基因存在不是毒素生成
（不评估 NAP1 的 `tcdC` 缺失），本面板也不做核糖体分型。

## 检查数据库新鲜度

`gspec db outdated` 报告每个已安装数据库相对于过期阈值的年龄。对装满的数据
目录（输出裁剪到四十四行中的三行）：
```console
$ gspec db outdated --days 30
NAME	FETCHED_AT	AGE_DAYS	STATUS
argannot	2026-09-17T23:22:06Z	2.58	ok
bacmet2	2026-09-17T23:13:51Z	2.58	ok
card	2026-09-17T23:14:25Z	2.58	ok
...
```

安装已久的数据库只会报告 `stale`：

```console
$ gspec db outdated --datadir /tmp/opencode/gspec-outdated-demo
NAME	FETCHED_AT	AGE_DAYS	STATUS
card	2020-01-01T00:00:00Z	2454.55	stale
```

| 状态 | 含义 |
|---|---|
| `ok` | 在阈值之内 |
| `stale` | `age_days` 超过 `--days`（默认 90；`--days 0` 把一切都标为 stale） |

过期只是一份报告，绝不是错误状态：无论多旧命令都退出 0。退出码 4
（`DATADIR_NOT_FOUND`、`DATADIR_EMPTY`）对应缺失的数据目录或没有任何已安装数据库的
目录；无法解析的 `fetched_at` 是 `MANIFEST_MALFORMED`（退出码 5）。内置数据库的
报告与其他库一样以 manifest 为准：已物化的内置库从物化时刻起算年龄，v1 不做
内置-vs-上游比较（见"内置数据库（即装即用）"一节 —— 属未来工作）。面向 agent，
`--json` 输出 `gspec.dboutdated/1` 文档（可用 `gspec schema dboutdated` 内省）：

```console
$ gspec db outdated --days 3 --json
{
  "schema": "gspec.dboutdated/1",
  "databases": [
    {
      "db": "argannot",
      "fetched_at": "2026-09-17T23:22:06Z",
      "age_days": 2.58,
      "status": "ok",
      "upstream_version": ""
    },
    {
      "db": "card",
      "fetched_at": "2026-09-17T23:14:25Z",
      "age_days": 2.58,
      "status": "ok",
      "upstream_version": ""
    }
  ]
}
```

## 跨数据库检索记录

`gspec db search TERM` 在每个已安装数据库的 `records.jsonl` 事实存储中查找基因：
不做 BLAST，只是快速扫描。默认按大小写不敏感的子串匹配；`--exact` 切换到全字段相
等：

```console
$ gspec db search ctx-m --limit 3
argannot	(Bla)blaCTX-M-1	X92506:63-938		(Bla)blaCTX-M-1	876
argannot	(Bla)blaCTX-M-10	AF255298:1-873		(Bla)blaCTX-M-10	873
argannot	(Bla)blaCTX-M-100	FR682582:1-876		(Bla)blaCTX-M-100	876
$ gspec db search "blaCTX-M-1" --field gene --exact
ncbi	blaCTX-M-1	NG_048897.1	CEPHALOSPORIN	extended-spectrum class A beta-lactamase CTX-M-1	876
$ gspec db search virulence --db vfdb --field function --limit 2
vfdb	AAA92657	AAA92657	virulence	(AAA92657) unknown protein [TraJ (VF0241) - Invasion (VFC0083)] [Escherichia coli]	606
vfdb	AAC38364	AAC38364	virulence	(AAC38364) Orf1 [Ler (VF0189) - Regulation (VFC0301)] [Escherichia coli O127:H6 str. E2348/69]	390
```

行格式为 `DB\tGENE\tACCESSION\tFUNCTION\tPRODUCT\tLENGTH`，按数据库再按文件的顺序流
式输出；`FUNCTION` 把记录的功能类别用 `;` 串接。`--field` 选择
`gene|accession|function|product|any`（默认 `any` 搜索全部，功能类别逐个匹配）。
`--limit N` 截断输出（默认 100；`0` = 不限），截断时在 stderr 提示（`--quiet` 静默
）；零命中退出 0 且 stdout 为空。`--json` 每个命中打印一行 JSON 对象，字段同名转
snake_case（`function` 为数组）：

```console
$ gspec db search "tet(M)" --field gene --exact --json | head -1
{"db":"card","gene":"tet(M)","accession":"AB039845.1:25-1945","function":["tetracycline"],"product":"Tet(M) is a ribosomal protection protein that confers tetracycline resistance. It is found on transposable DNA elements and its horizontal transfer between bacterial species has been documented.","length":1920}
```

全库扫描时，`records.jsonl` 缺失的已安装数据库会被跳过并在 stderr 警告；但显式指
定它（`--db NAME`）会以退出码 4 `DB_INCOMPLETE` 失败；未知的 `--db NAME` 是用法错
误（退出码 2），并列出已安装的数据库。

## 提供商

gspec 自带二十七个提供商。每一个——包括 `card`、`ncbi` 和 `vfdb`——都在抓取时从
上游下载。包里不内置任何提供商快照，只有上文七个由 gspec 策划、许可宽松的内置库随
wheel 发布。多家上游许可（CARD 的 McMaster 条款、VFDB 的 CC BY-NC、
Kaptive 的 GPL-3.0）禁止随 MIT 许可的发行版再分发；即使是许可宽松的提供商快照也
有来源风险，因此一律按需抓取。十一个提供商是**基因簇**数据库
（抓取时经基因簇管线构建）：十个 Kaptive 提供商（见下文 Kaptive 提供商一节；七个
官方逐位点关键字 + 三个 O+K 合并库 `aba_ok`、`kpn_ok`、`kox_ok`）和 `vch_oagc`；
带 typing 的 `vpa_ok` 仅有内置库（见上文 vpa_ok 一节）。

| 名称 | 维护方 | 内容 | dbtype |
|---|---|---|---|
| `ncbi` | NCBI | NCBI AMRFinderPlus（reference finder）精选 AMR | nucl |
| `card` | McMaster University | CARD protein homolog resistance models | nucl |
| `resfinder` | DTU CGE | CGE ResFinder acquired resistance genes | nucl |
| `argannot` | IHU Méditerranée-Infection | ARG-ANNOT acquired resistance genes | nucl |
| `nme_sero` | MDU-PHL | 脑膜炎奈瑟菌血清群 + ctrA + sodC 内参（非 MLST）；见 [nme_sero.zh.md](./nme_sero.zh.md) | nucl |
| `vch_oagc` | gspec(Hangzhou CDC) | 霍乱弧菌 O 抗原基因簇（190 个 OL locus + ompW 内参；cluster，NCBI efetch；同一面板亦内置快照） | nucl |
| `plasmidfinder` | DTU CGE | CGE PlasmidFinder replicons | nucl |
| `megares` | MEG Lab | MEGARes antimicrobial resistance genes | nucl |
| `ecoh` | Holt lab (srst2) | E. coli O and H antigens (srst2 EcOH) | nucl |
| `vfdb` | USTC (VFDB) | VFDB virulence factors (set A, nucleotide) | nucl |
| `ecoli_vf` | PHAC-NML | E. coli virulence factors (phac-nml) | nucl |
| `bacmet2` | University of Gothenburg | BacMet2 experimentally confirmed biocide/resistance genes (protein) | prot |
| `victors` | University of Chicago | Victors virulence factors | nucl |
| `upec_expec_vf` | FordeGenomics | UPEC/ExPEC virulence genes (FordeGenomics) | nucl |
| `kpsc_k` | Kaptive (klebgenomics) | K. pneumoniae species complex K locus（Kaptive；cluster，GPL-3.0，抓取时下载） | nucl |
| `kpsc_o` | Kaptive (klebgenomics) | K. pneumoniae species complex O locus（Kaptive；cluster，GPL-3.0，抓取时下载） | nucl |
| `kosc_k` | Kaptive (klebgenomics) | K. oxytoca species complex K locus（Kaptive；cluster，GPL-3.0，抓取时下载） | nucl |
| `kosc_o` | Kaptive (klebgenomics) | K. oxytoca species complex O locus（Kaptive；cluster，GPL-3.0，抓取时下载） | nucl |
| `ab_k` | Kaptive (Kenyon lab) | A. baumannii K locus（Kaptive；cluster，GPL-3.0，抓取时下载） | nucl |
| `ab_o` | Kaptive (Kenyon lab) | A. baumannii OC locus — 官方关键字 `ab_o`（Kaptive；cluster，GPL-3.0，抓取时下载） | nucl |
| `aba_ok` | Kaptive (Kenyon lab) | A. baumannii O+K loci，由 `ab_o` + `ab_k` 合并（Kaptive；cluster，GPL-3.0，抓取时下载） | nucl |
| `kpn_ok` | Kaptive (klebgenomics) | K. pneumoniae species complex O+K loci，由 `kpsc_o` + `kpsc_k` 合并（Kaptive；cluster，GPL-3.0，抓取时下载） | nucl |
| `kox_ok` | Kaptive (klebgenomics) | K. oxytoca species complex O+K loci，由 `kosc_o` + `kosc_k` 合并（Kaptive；cluster，GPL-3.0，抓取时下载） | nucl |
| `ecoli_kps` | Kaptive (Gladstone lab) | E. coli group 2+3 capsular polysaccharide loci（Kaptive；cluster，GPL-3.0，抓取时下载） | nucl |

蛋白质数据库（`bacmet2`）经 `blastx` 筛查；核苷酸数据库经 `blastn`。基因簇数据库
经 minimap2 基因簇引擎筛查（[screen.md](./screen.md)）。

### Kaptive 提供商（GPL，抓取时下载）

十个 Kaptive 提供商封装了 [Kaptive](https://github.com/klebgenomics/Kaptive) 的参考
数据库（Wyres et al., J Clin Microbiol 2020：使用这些数据库的结果请引用
Kaptive）。七个逐位点数据库名（NAME）就是 Kaptive v3 数据库文档中的**官方安装关键
字**（[Available databases](https://klebgenomics.github.io/Kaptive/db/overview.html#available-databases)），
每个提供商直接从持续维护的按物种上游仓库的 `main` 头部抓取原始 GenBank 文件 ——
`klebgenomics/KpSC_surface_antigen_loci`（`kpsc_k`、`kpsc_o`）、
`klebgenomics/KoSC-surface-antigen-loci`（`kosc_k`、`kosc_o`）、
`johannajkenyon/Abaumannii_surface_polysaccharide_loci`（`ab_k`、`ab_o`）和
`rgladstone/EC-K-typing`（`ecoli_kps`）—— 因此抓到的数据库跟随上游的最新维护，
而不是冻结的发布版。这些仓库还带有包含上游一致性阈值的 `.toml` 元数据；gspec
在 v1 不抓取它（未来 `typing.json` 的来源）。

另外三个 **O+K 合并** 提供商把同一物种的两套 Kaptive 位点合并成一个 `kind: cluster`
数据库，因此一次 `gspec db fetch` + 一次 `gspec screen` 就能覆盖 O 和 K：
`aba_ok`（A. baumannii：`Acinetobacter_baumannii_OC.gbk` +
`Acinetobacter_baumannii_K.gbk`，相当于一次替代 `ab_o`/`ab_k` 两次运行）、`kpn_ok`
（K. pneumoniae species complex：KpSC 的 O + K 文件，`kpsc_o` + `kpsc_k`）和
`kox_ok`（K. oxytoca species complex：KoSC 的 O + K 文件，`kosc_o` + `kosc_k`）。
逐位点的官方关键字仍为兼容性保留。合并数据库的一次筛查会在 JSON `loci` 数组中报告
所有覆盖到的 O/K 位点（需要同时获得两者时用 `--format json`；TSV 的 `BEST_LOCUS`
只显示整体排名第一的位点）。

数据库内容是 **GPL-3.0**，而 gspec 是 MIT，所以任何 kaptive 内容都不内置：
`gspec db fetch -d aba_ok`（或其余九个 Kaptive 提供商名）在抓取时下载 GenBank
文件，并经基因簇流水线构建 `kind: cluster` 数据库。manifest 记录上游 URL、
`GPL-3.0 (database content)` 许可证和引用说明。它们不带 typing 模型（表型判定保持
null）；你得到 kaptive 风格的最佳位点以及全部位点结果，之后可以用
`gspec db build --typing` 重建来安装自己的 `typing.json` 语义。

## 抓取数据库

### 默认集合

`gspec db fetch -d all` 安装默认集合：先 `card` 后 `vfdb`。与其他所有提供商一
样，它从上游下载、变换记录、并在本地构建 `sequences` 和 BLAST 索引——因此索引永远
与你机器上实际安装的 BLAST 版本匹配。需要网络。不带参数的 `gspec db fetch`
只打印命令帮助：多库下载必须显式指定（`all` 或一个/多个 NAME），绝不因省略 `-s`
而隐式触发。

### 抓取指定数据库

`gspec db fetch -d NAME [NAME ...]` 对一个或多个数据库跑完整流水线。下面是安装 `card`
（stderr 进度行，随后 stdout 一行 JSON 回执）：

```console
$ gspec db fetch -d card --datadir /tmp/opencode/gspec-dbs-demo
gspec: downloaded 1 source file(s)
gspec: read 6059 records from card
gspec: generated /tmp/opencode/gspec-dbs-demo/card/sequences
gspec: self-check passed for card
gspec: BLAST index built (nucl)
{"db":"card","records":6059,"dbtype":"nucl","destination":"/tmp/opencode/gspec-dbs-demo/card"}
```

| 回执字段 | 类型 | 含义 |
|---|---|---|
| `db` | string | 数据库名（NAME） |
| `records` | integer | 写入 `records.jsonl` 的记录数 |
| `dbtype` | string | `nucl` 或 `prot` |
| `destination` | string | 安装后的数据库目录 |

每个数据库在抓取时从其上游来源下载，因此需要网络。未知名字在解析数据目录之
前就会被拒绝：

```console
$ gspec db fetch -d nosuchdb
{"schema":"gspec.error/1","code":"USAGE_ERROR","message":"unknown database: nosuchdb (available: argannot, bacmet2, card, ecoh, ecoli_vf, megares, ncbi, plasmidfinder, resfinder, upec_expec_vf, vfdb, victors)","context":{"db":"nosuchdb"}}
```

### 重新抓取

已有的数据库目录永远不会被静默覆盖。不带参数重新抓取会以退出码 4 失败：

```console
$ gspec db fetch -d card --datadir /tmp/opencode/gspec-dbs-demo
{"schema":"gspec.error/1","code":"DB_ALREADY_EXISTS","message":"won't overwrite existing database card (use --force)","context":{"db":"card"}}
```

`--force` 删除后原地重建：

```console
$ gspec db fetch -d card --datadir /tmp/opencode/gspec-dbs-demo --force
{"db":"card","records":6059,"dbtype":"nucl","destination":"/tmp/opencode/gspec-dbs-demo/card"}
```

## 安装本地文件

> **已弃用。** `gspec db install` 是低层 SHA256 校验复制，不是数据库构建器；将在未来
> 版本移除。提供商数据库请用 `gspec db fetch -d NAME`，本地 FASTA/GBK 请用
> `gspec db build`。

`gspec db install SOURCE --sha256 HASH --output TARGET` 是带校验的本地文件安装。它
对提供商目录、档案、序列内容一无所知：把 SOURCE 流式过 SHA256，与 `--sha256` 比对摘
要，通过后才原子替换 TARGET。校验失败时已有的 TARGET 不受影响。它只复制原始字节，
不会创建可发现的数据库（仍需要 manifest 和原生 `sequences`）；数据库内容请用
`gspec db build`。

```console
$ sha256sum card.json
65838c8d4f160923fbf8c296c0f986bd5b55f7f5b5a15a7bbeb35412b945e025  card.json
$ gspec db install card.json \
    --sha256 65838c8d4f160923fbf8c296c0f986bd5b55f7f5b5a15a7bbeb35412b945e025 \
    --output /tmp/opencode/card-copy.json
{"destination":"/tmp/opencode/card-copy.json","sha256":"65838c8d4f160923fbf8c296c0f986bd5b55f7f5b5a15a7bbeb35412b945e025"}
```

摘要错误以退出码 5 中止：

```console
$ gspec db install card.json \
    --sha256 0000000000000000000000000000000000000000000000000000000000000000 \
    --output /tmp/opencode/card-bad.json
{"schema":"gspec.error/1","code":"CHECKSUM_MISMATCH","message":"SHA256 mismatch for card.json","context":{"source":"card.json","expected":"0000000000000000000000000000000000000000000000000000000000000000","actual":"65838c8d4f160923fbf8c296c0f986bd5b55f7f5b5a15a7bbeb35412b945e025"}}
```

## gspec 构建的数据库里有什么

```
<datadir>/<name>/
  records.jsonl         truth source: one Record JSON object per line
  sequences             generated FASTA projection (gspec/v1 tagged headers)
  sequences.n*|p*       BLAST index built from sequences
  gspec-manifest.json   provenance sidecar, written last
  typing.json           可选的 gspec.typing/2 或 /3 评分规范（带分型的数据库）
  floors.json           可选的 gspec.floors/1 按基因一致性下限（reads + contigs）
  screen.json           可选的 gspec.screen/1 每数据库 reads/contigs 默认值
```

### records.jsonl

这是可编辑的事实来源。每个筛查产物都由它生成，所以编辑记录后用 `--force` 重新抓
取会再生一切下游产物。每行一个 JSON 对象；card 的第一条记录，原样如下：

```json
{"db":"card","gene":"23S_rRNA_(adenine(2058)-N(6))-methyltransferase_Erm(A)","sequence":"ATGAAACAGAAAAACCCGAAAAATACGCAAAATTTCATTACATCTAAAAAGCATGTAAAGGAAATATTAAAATATACGAATATCAATAAACAAGATAAAATAATAGAAATTGGGTCAGGAAAAGGACATTTTACCAAGGAACTTGTGGAAATGAGTCAACGGGTGAATGCTATAGAGATTGATGAAGGTTTATGTCATGCCACGAAAAAAGCAGTTGAACCTTTTCAGAATATAAAAGTTATTCATGAGGATATTTTGAAGTTTAGCTTTCCTAAAAATACAGACTATAAAATATTTGGTAATATTCCCTACAATATTAGTACTGATATTGTAAAAAAGATTGCTTTTGATAGTCAAGCGAAATATAGCTACCTTATTGTAGAGAGGGGATTTGCTAAAAGGTTGCAAAATACCCAACGAGCTTTAGGTTTGCTGTTAATGGTGGAAATGGATATAAAAATTCTTAAAAAAGTGCCACGAGCATATTTTCACCCTAAGCCTAATGTAGATTCTGTATTGATTGTACTTGAAAGGCATAAACCATTTATTTTAAAGAAGGACTACAAAAAGTATAGATTTTTCGTTTATAAATGGGTAAACAGGGAATATCATGTTCTTTTTACTAAAAATCAATTAAGACAGGTGCTGAAGCATGCGAATGTTACTGATCTTGATAAATTATCCAATGAACAATTTTTGTCTGTTTTCAATAGTTACAAATTATTTCAATAA","accession":"AF002716.1:210-942","function":["lincosamide","macrolide","streptogramin"],"product":"Variant of ErmA (ARO:3000347) found in Streptococcus pyogenes. Confers the MLSb phenotype.","source_id":"3005099"}
```

| 字段 | 类型 | 含义 |
|---|---|---|
| `db` | string | 来源数据库名 |
| `gene` | string | 基因名，gspec 报告所依赖的标识 |
| `sequence` | string | 归一化序列（大写；歧义碱基记 `N`/`X`） |
| `accession` | string | 登录号或坐标跨度，未发表时为空 |
| `function` | array of string | 功能类别，已排序（见下方词汇表） |
| `product` | string | 产物描述，缺失时为 `n/a` |
| `source_id` | string | 提供商原生的记录标识 |

### gspec-manifest.json

manifest 为构建背书：抓了什么、何时、从哪里、用哪些工具版本。下面是一份真实的
manifest，来自 plasmidfinder 数据库：

```json
{
  "schema": "gspec.manifest/1",
  "name": "plasmidfinder",
  "source_urls": [
    "https://bitbucket.org/genomicepidemiology/plasmidfinder_db/get/HEAD.zip"
  ],
  "fetched_at": "2026-09-17T23:11:36Z",
  "sha256": "a18dc9dab762fe1e23a90c11314ee179c37c59dad833a5f465a78dc245970c2a",
  "n_records": 488,
  "dbtype": "nucl",
  "header_format": "gspec/v1",
  "upstream_version": "",
  "tool": {
    "name": "gspec",
    "version": "0.12.0"
  },
  "makeblastdb_version": "blastn: 2.17.0+",
  "minimap2_version": "2.31-r1302"
}
```

| 字段 | 类型 | 含义 |
|---|---|---|
| `schema` | string | 恒为 `gspec.manifest/1` |
| `name` | string | 数据库名 |
| `source_urls` | array of string | 内容的上游来源 URL |
| `fetched_at` | string | ISO-8601 UTC 时间戳，秒精度 |
| `sha256` | string | 构建出的 `sequences` 文件摘要，64 个小写十六进制字符 |
| `n_records` | integer | 记录数，与 `records.jsonl` 一致 |
| `dbtype` | string | `nucl` 或 `prot`，构建时显式选择 |
| `header_format` | string | gspec 构建的数据库恒为 `gspec/v1` |
| `upstream_version` | string | 源有版本标签时的上游版本名 |
| `license` | string | 数据库内容许可证，仅提供商声明时出现（kaptive：`GPL-3.0 (database content)`；card：McMaster 非商业条款；vfdb：`CC BY-NC 4.0`） |
| `note` | string | 自由文本来源说明（kaptive：源文件 + 引用），设置时才出现 |
| `tool` | object | 构建数据库的 gspec 的 `{name, version}` |
| `makeblastdb_version` | string | 构建索引的 BLAST+ 版本 |
| `minimap2_version` | string | 构建环境中的 minimap2 版本（reads/cluster 索引由 gseek 管理，不在数据库目录中生成 `.mmi`） |

`records.jsonl` 和 manifest 是文件契约。它们从不出现在 stdout，也未注册到
`gspec schema`（stdio/列表文档 `dblist`、`dbsetup`、`dboutdated`、`datadir`、`dbinfo` 已注册）。

### floors.json — 按基因设置一致性下限 {#floorsjson}

一个可选边车，为 reads 模式的存在判定声明逐基因的最小比对一致性（%）（schema 为
`gspec.floors/1`，用 `gspec schema floors` 内省；筛查语义与 `pic` 实战示例见
[reads.zh.md](./reads.zh.md#gene-floors)）：

```json
{"schema": "gspec.floors/1", "default": null, "genes": {"pic": 90.0}}
```

| 字段 | 类型 | 含义 |
|---|---|---|
| `schema` | string | 恒为 `gspec.floors/1` |
| `default` | number 或 null | 未在 `genes` 中列出的基因的下限（`null` = 无下限） |
| `genes` | object | `{基因: 最小一致性 %}`，取值在 [0, 100] 内 |

文件的存在本身就是开关——没有 manifest 字段，也没有 CLI 开关。不带边车的数据库
输出与之前逐字节一致（下限是数据库驱动的可选开启，不是 CLI 契约变更）。两种引擎都会
读取它们：reads 模式在聚合前丢弃低于下限的比对；contig 模式在 BLAST 命中共后过滤。
因此把 `--minid` 设为文档中最低的 floor，让 floor 执行更高的逐基因阈值。通过
`db build --floors` 安装（见下节），或把文件直接放进既有数据库目录；筛查时同样会
校验（内容损坏以 `FLOORS_MALFORMED` 失败，exit 4）。
内置的 `eco_dec` 携带 `{"genes": {"pic": 90.0}}`——SPATE 同源假阳性的修复。

## 表头格式与兼容性

gene 数据库表头使用原生 `gspec/v1` 格式：

- **`gspec/v1`**：`>gspec|db=<v>|gene=<v>|acc=<v>|func=<v> PRODUCT`，值经百分号编码，
  基因名和产物因此可以逐字节穿越 BLAST 和 minimap2，空格和竖线也在内。
  `dbcodec.decode_seqid` 只接受这种形式；畸形或非原生 id 报 `HEADER_MALFORMED`。
- 不再读取旧式 abricate `~~~` 表头。`gspec db build` 仍接受 plain 基因 id 作为输入
  （`>gene description`），并以 `HEADER_MALFORMED`（`legacy_tilde_header`）拒绝
  `~~~` id。
- 数据库目录必须带 `gspec-manifest.json`；无 manifest 目录会被发现、`db list`、
  `db setup` 和筛查忽略。

> **警告：** abricate 读不了 gspec 构建的数据库。`gspec/v1` 表头格式不是 `~~~` 约定。
> 既有 abricate 流水线若需要旧输出怪癖，请把 FASTA id 转成 plain/`gspec|` 表头后用
> `gspec db build` 重建，再用 `gspec screen --compat abricate` 筛查原生数据库
> （[screen.zh.md](./screen.zh.md#compat-abricate)）。

### `func` 词汇表

每个原生提供商从固定词汇表中填 `function`，这些值一路流向 TSV 的 `RESISTANCE` 列
和 JSON 的 `resistance` 字段：

| 提供商 | `func` 值 |
|---|---|
| `ncbi`、`resfinder`、`argannot`、`card` | 源的抗生素类别 |
| `megares` | MEGARes 的 class 字段 |
| `ecoh` | `H-antigen`、`O-antigen`，或由等位基因派生的抗原回退值 |
| `vfdb`、`ecoli_vf`、`victors`、`upec_expec_vf` | `virulence` |
| `plasmidfinder` | `replicon` |
| `bacmet2` | `biocide` |

## 带上自己的数据库

`gspec db build NAME FASTA` 把任意参考基因 FASTA 一条命令变成完整构建的 gspec 原生
数据库：`records.jsonl`、带 `gspec/v1` 表头的 `sequences` 投影、BLAST 索引和
manifest。下面是一个两基因的合成 FASTA 加一个元数据 TSV（字段见下），在临时数据目
录上运行：

```console
$ gspec db build tinyamr my_genes.fa --datadir ./db --tsv my_meta.tsv
gspec: generated /tmp/opencode/gspec-build-demo/db/tinyamr/sequences
gspec: self-check passed for tinyamr
gspec: BLAST index built (nucl)
{"db":"tinyamr","records":2,"dbtype":"nucl","destination":"/tmp/opencode/gspec-build-demo/db/tinyamr"}
```

stderr 承载逐步进度，stdout 是一行 JSON 回执（字段与 `db fetch` 相同，见上面的
表）。数据库立即可筛查：

```console
$ gspec screen --datadir ./db --db tinyamr contig.fa
Processing: contig.fa
Found 1 genes in contig.fa
#FILE	SEQUENCE	START	END	STRAND	GENE	COVERAGE	COVERAGE_MAP	GAPS	%COVERAGE	%IDENTITY	DATABASE	ACCESSION	PRODUCT	RESISTANCE
contig.fa	contig1	1	240	+	syn_betalac	1-240/240	===============	0/0	100.00	100.00	tinyamr	SYN-0001	synthetic class A beta-lactamase	ampicillin;cephalosporin
```

`ACCESSION` 和 `RESISTANCE` 来自 TSV 合并；`PRODUCT` 来自 FASTA 描述。
`--dbtype nucl|prot` 强制分子类型；默认由 abricate 的分子类型启发式从序列本身判
断。输入可以是 plain、`.gz` 或 `.bz2`。

### 表头检测

表头类型逐记录检测，混合文件也能工作（两种格式）：

| FASTA 表头 | Gene | Accession | Function | Product |
|---|---|---|---|---|
| `>syn_betalac synthetic class A beta-lactamase` | `syn_betalac` | — | — | `synthetic class A beta-lactamase` |
| `>gspec\|db=old\|gene=sul2\|acc=X\|func=streptomycin aminoglycoside` | `sul2` | `X` | `streptomycin` | `aminoglycoside` |

没有任何描述文本的普通表头回退到 `--description TEXT`，再回退到基因名。每条记录的
`db` 字段始终是 NAME（正在构建的数据库），`source_id` 原样保留原始 id 标记。畸形的
`gspec|` 表头和旧 `~~~` id 使构建失败并报 `HEADER_MALFORMED`（退出码 4）；结构非法的
FASTA 报 `INVALID_FASTA`（退出码 5）。

### 从 TSV 合并元数据

`--tsv FILE` 为每个基因增补或覆盖 accession 和功能类别。规则：

- 表头行必须存在且必须含 `gene` 列；`accession` 和 `function` 按文件可选（缺列就
  是不合并），多余的列被忽略。缺 `gene` 列以退出码 5 `METADATA_MALFORMED` 失败。
- 行按基因取键：重复时**第一行胜出**，stderr 警告（`--quiet` 静默）。
- `function` 列多类别时用 `;` 分隔，例如 `ampicillin;cephalosporin`。
- 只出现在 TSV 里的基因产生 stderr 警告并被跳过：FASTA 是存在与否的唯一事实。

上面示例用到的 TSV，全文：

```console
$ cat my_meta.tsv
gene	accession	function
syn_betalac	SYN-0001	ampicillin;cephalosporin
```

### 按基因一致性下限（`--floors`）

`--floors FILE` 把一份 `gspec.floors/1` 文档安装为数据库的 `floors.json` 边车——
reads/contig 模式存在判定的逐基因最小比对一致性（见
[reads.zh.md](./reads.zh.md#gene-floors)）。文档在
任何产物落盘前先校验：`genes` 里的每个基因必须存在于 FASTA
（`FLOORS_UNKNOWN_GENE`，exit 4——给缺失基因设下限是静默失效的安全配置），取值必
须在 [0, 100] 内、结构必须可解析（`FLOORS_MALFORMED`，exit 4）。随后文件原样拷入；
文件的存在本身就是开关（manifest 字段不变）。仅限基因数据库——GBK/GFF 簇输入对
`--floors` 报用法错误。

```console
$ cat my_floors.json
{"schema": "gspec.floors/1", "default": null, "genes": {"syn_betalac": 95.0}}
$ gspec db build tinyamr my_genes.fa --datadir ./db --tsv my_meta.tsv --floors my_floors.json
{"db":"tinyamr","records":2,"dbtype":"nucl","destination":"/tmp/opencode/gspec-build-demo/db/tinyamr"}
$ cat ./db/tinyamr/floors.json
{"schema": "gspec.floors/1", "default": null, "genes": {"syn_betalac": 95.0}}
```

### 每数据库筛查默认值（`--screen`）

`--screen FILE` 把一份 `gspec.screen/1` 文档安装为数据库的 `screen.json` 边车——
reads/contigs 的默认值（breadth、identity 预过滤、MAPQ、depth、相对深度对照基因、
contig identity/coverage、merge-fragments）。文档在任何产物落盘前解析
（`SCREEN_DEFAULTS_MALFORMED`，exit 4）；相对深度的对照基因必须存在于 FASTA
（`SCREEN_DEFAULTS_UNKNOWN_GENE`，exit 4）。每次运行时 CLI 显式参数仍然优先。见
[screen.json](#screenjson)。

```console
$ cat my_screen.json
{"schema": "gspec.screen/1",
 "reads": {"min_identity": 80.0, "min_mapq": 20, "min_depth": 5.0,
           "min_relative_depth": 0.10, "relative_to": "lpxA"},
 "contigs": {"minid": 80.0, "mincov": 80.0, "merge_fragments": true}}
$ gspec db build tinyamr my_genes.fa --datadir ./db --screen my_screen.json
$ cat ./db/tinyamr/screen.json
```

### 重建

与 `db fetch` 一样，已有的数据库绝不被静默覆盖：

```console
$ gspec db build tinyamr my_genes.fa --datadir ./db
{"schema":"gspec.error/1","code":"DB_ALREADY_EXISTS","message":"won't overwrite existing database tinyamr (use --force)","context":{"db":"tinyamr"}}
$ gspec db build tinyamr my_genes.fa --datadir ./db --tsv my_meta.tsv --force
gspec: generated /tmp/opencode/gspec-build-demo/db/tinyamr/sequences
gspec: self-check passed for tinyamr
gspec: BLAST index built (nucl)
{"db":"tinyamr","records":2,"dbtype":"nucl","destination":"/tmp/opencode/gspec-build-demo/db/tinyamr"}
```

`records.jsonl` 是可编辑的事实来源：编辑它后重建，每个下游产物都会再生。省掉输入文件
就是这条路，不需要源 FASTA：

```console
$ vim ~/.local/share/gspec/db/mypanel/records.jsonl   # 策展：改名、合并、删除、修正
$ gspec db build mypanel
gspec: rebuilding mypanel from records.jsonl
gspec: self-check passed for mypanel
gspec: BLAST index built (nucl)
{"db":"mypanel","records":4,"dbtype":"nucl","destination":".../mypanel"}
```

就地模式会重新投影 `sequences`、跑自检、重建 BLAST 索引、重写清单——保留清单里的来源
信息（`fetched_at`、source URL、许可、`typing_schema`、`source`），并把
`typing.json`/`floors.json`/`info.json` 边车文件原样带过去。记录**按原样重新发布**：
`records.jsonl` 就是事实，构建期去重是清理提供商输入的，不动策展人的文件（要去重就
删掉那一行）。

两条护栏避免两种模式混淆：

- 塑形输入的选项（`--tsv`、`--dbtype`、`--description`、`--kind`、`--typing`、
  `--floors`）描述的是**新**数据库，在没有输入文件时会被拒绝——用法错误会点名具体
  选项，而不是静默忽略；
- 重建走暂存目录：记录损坏或 typing 规则引用失效时，已安装的数据库保持不变。

基因簇数据库不能这样就地重建：它们的位点 FASTA 与 `features.json` 由源 GBK/GFF 生成
（且 typing 规则以已解析的基因 id 为键），因此会以 `DB_REBUILD_CLUSTER` 失败——请用
`gspec db build NAME FILE` 从源文件重建。

### 重命名已安装数据库

`gspec db rename OLD NEW` 无需重新下载即可把数据库换到新名字：

```console
$ gspec db rename cam cam_vf
gspec: renaming cam -> cam_vf (gene database)
gspec: BLAST index built (nucl)
{"db":"cam_vf","renamed_from":"cam","records":17,"kind":"gene","destination":".../cam_vf"}
```

基因数据库的名字写在每条 `records.jsonl` 记录与每个 `gspec/v1` 表头中，因此目录
通过标准构建流水线重建并把 `db` 重指向新名（记录、`sequences`、自检、BLAST 索引、
清单）。基因簇数据库的名字只在清单里——位点表头是裸 id——所以内容原样复制并重盖
清单。typing/floors/features 边车随之迁移，两条路径都走暂存目录：失败时 OLD 保持
不变，新目录发布成功后才删除 OLD（清单来源信息包括 `fetched_at` 保留）。

当旧名字早于[命名约定](#database-naming)时使用它，也可作为实验室自定义命名的通用出口。
`--force` 替换已存在的目标。没有 manifest 的目录不会被识别为数据库——请用
`db build` 重建旧内容。

### 手动 datadir 路径

自定义数据库请走 `db build`。手工拼装的目录只有在带有效 `gspec-manifest.json` 和
原生 `gspec/v1` `sequences`（composite 则是 `composite.json`）时才会被识别；无
manifest 或 `~~~` 表头的目录不会被发现，`gspec db setup` 也只给带 manifest 的数据库
建索引。请用 `gspec db build NAME FASTA`（plain 或 `gspec|` 表头）、`db fetch` 或
内置数据库，而不是把原始序列复制进 datadir。

### reads 模式索引

reads 与 cluster 筛查（见 [reads.md](./reads.md)）中，minimap2 的 target 索引由
gseek 在其内容寻址缓存中管理；数据目录里不生成 `.mmi`，旧版 gspec 留在数据目录里的
`.mmi` 也绝不会被使用。在数据目录中持久化索引的尝试已被否决：默认构建的 `.mmi` 会覆盖
`-x sr` 预设的索引参数（minimap2 警告 "-k, -w or -H overridden by prebuilt index"），在
决定性的基准里错分了近缘同源基因（CTX-M/SHV 等位基因分歧），且在当前数据库规模下比
内存索引更慢。

从两种表头格式、蛋白质数据库、元数据 TSV 到故障排查表的完整 `db build` 实战演练见
[自定义数据库](./custom-db.md)。

## 基因簇数据库（GBK/GFF）

`gspec db build NAME input.gbk`（或 `.gbff`、`.gb`、`.gff`、`.gff3`，均支持
plain 或 `.gz`/`.bz2`）构建另一种数据库：一条记录 = 一个基因位点。输入类型按后缀
检测（`--kind gene|cluster` 必须一致，否则构建报用法错误）；上一节的 FASTA 基因流
水线不受影响。

```console
$ gspec db build mycps cps_loci.gbk --datadir ./db
gspec: generated ./db/mycps/sequences
gspec: self-check passed for mycps
gspec: BLAST index built (nucl)
{"db":"mycps","records":2,"dbtype":"nucl","destination":"./db/mycps"}
```

解析（不用 Biopython）：GenBank 记录变成位点（`LOCUS` 名 = 位点 id），其 `CDS` 特
征成为基因；source 特征的 note 承载标签和类型（kaptive 的 `K locus:`/`K type:`
风格，回退到 Bakta 风格再回退到位点 id）。GFF3 输入的序列来自内嵌的 `##FASTA` 块
或 `<stem>.fa/.fna/.fasta` 边车文件。复合 `join()` CDS 定位以类型化错误拒绝：请拆
分记录或使用简单 CDS 注释。

产物与基因数据库不同：`sequences` 每个位点一条裸位点 id 记录（普通表头，abricate
读不了）；`features.json` 是 `gspec.features/1` 特征表（用 `gspec schema features`
自省）；manifest 声明 `kind: cluster`；没有 `records.jsonl`。筛查分发到 minimap2
基因簇引擎（[screen.md](./screen.md)）。

基因簇筛查只接受 **assembly FASTA**：对 cluster 数据库使用 `--r1/--r2` 或
`--aligner minimap2` 会被拒绝，FASTQ 必须先组装。基因数据库的 reads 模式仍然可用。
原因与阈值见 [screen.zh.md](./screen.zh.md#cluster-input)。

cluster 构建不会在数据库目录里写 minimap2 target 索引；gseek 在需要时于自己的内容
寻址缓存中为 locus FASTA 建索引。

### typing.json：声明式表型评分

`--typing FILE` 把一份经过校验的 `gspec.typing/2` 或 `gspec.typing/3` 文档安装进数据库成为
`typing.json`；筛查随后为每个最佳判定注释表型和可解释的分数分解（TSV 的 PHENOTYPE
列和 gspec.cluster/1 的 `phenotype_detail`，见
[outputs.md](./outputs.md)）。旧式 `gspec.typing/1` 扁平文档会以 `TYPING_MALFORMED`
被拒绝。一个最小的 `weighted_genes` 示例：

```json
{
  "schema": "gspec.typing/2",
  "schemes": [
    {
      "name": "default",
      "rules": [
        {
          "model": "weighted_genes",
          "phenotype": "K1",
          "weights": {"wzx": 1.0, "wzy": 3.0},
          "negative": {"rfaD": -1.0},
          "identity_floor": 95.0,
          "require_any": ["wzx", "wzy"]
        }
      ],
      "cutoff": 0.9,
      "ambiguity_margin": 0.05,
      "fallback": "unknown"
    }
  ]
}
```

三种规则类型：`weighted_genes`（基因存在性，带一致性下限、负标记和 any-of 门）、
`cluster_match`（位点覆盖度/一致性/关键基因的加权分量，各分量带下限）、
`learned_linear`（在命名特征 `gene:<id>:<cov|ident|present>` /
`cluster:<locus>:<coverage|identity>` 上训练的 sigmoid），外加决策层应用的文档级
`cutoff`、`ambiguity_margin` 和 `fallback`。完整 schema 用 `gspec schema typing`
打印。构建时校验是严格的：畸形文档以 `TYPING_MALFORMED` 失败；规则引用了输入没有
的基因或位点时，在任何产物写出之前以 `TYPING_UNKNOWN_GENE` 失败（同一检查在筛查时
重跑，所以手改过的数据库藏不住死引用）。

每个文档都带命名 scheme（`schemes: [{"name": "pathotype", "rules": [...],
"cutoff": ..., "ambiguity_margin": ..., "fallback": ...}]`，名称限 `[a-z0-9_]` 且
唯一）；`gspec.typing/3` 增加可选的 k-mer/解析集合扩展。`--typing` 也可用于基因（FASTA）
构建；基因引用对照 FASTA 记录校验。typed 基因数据库的筛查输出与 untyped 完全相同
（纯基因检测）；其判定来自两阶段流水线 —— `gspec screen -o result.json` 写出报告
（`.json` 或不可识别后缀写 JSON；`-o result.tsv` 选择表格），`gspec typing result.json`
按 scheme 渲染判定，输出 `gspec.typing_result/1`
（见[分型方案](./typing.zh.md#two-stage-workflow)）。

第二阶段原语（全部可选、纯附加；完整定义见 `gspec schema typing`）新增六个规则/scheme 原语：`exact_set` 规则（Doumith/志贺氏菌式标记表 —— 所有
`requires` 基因存在且所有 `excludes` 基因缺席时得 1.0，两个下限默认 90/90；满足的
exact_set 参与的 1.0 平局按声明顺序裁决而非歧义边际）、`weighted_genes`/`exact_set`
上的可选 `coverage_floor`、scheme 级 `control_gene`（prs/ipaH 式门控：缺席时整个
scheme 输出 fallback 并附 "control gene absent" 注记）、`unique_group` +
`mixed_phenotype`（同组多于一个基因存在时调用混合表型并把成对基因列入
`ambiguous`）、`compose` scheme（`"{o_group}:{k_group}"` 由兄弟 scheme 的判定渲染 ——
fallback 字符串原样流入，歧义成分使组合结果为 null 并携带该成分的变体），以及逐规则
`notes`（获胜时原样浮现到判定上）。

六个经调研的鉴定方案——完整的 Doumith 李斯特菌表、ShigaTyper 语义的志贺菌/EIEC、带
等位基因探针的 meningotype 血清群 panel、副溶血弧菌 O/K 的 Kaptive 模式、霍乱弧菌
O1/O139 与 Ogawa/Inaba、以及带文档的 DEC 占位——已编码为经过校验的示例文档（合成
标记夹具，由测试套件自检），详见[分型方案](./typing.md)。

对照带标签的 assembly 调校 typing 文档正是 `scripts/cluster_calibration.py` 的用途
（开发者工具）：它筛查每个带标签的样本，打印逐期望表型的分数分布、判定×期望的一致
矩阵和分歧清单，即未来 `learned_linear` 训练流程要消费的那个循环：

```console
$ python scripts/cluster_calibration.py mycps --datadir ./db labels.tsv
```


### screen.json — 每数据库筛查默认值 {#screenjson}

序列长度、等位基因多样性和是否有对照基因都会改变“好命中”的定义：62 bp 的
amplicon 比 857 bp 的基因需要更高的一致性；有 `lpxA` 的面板可以用相对深度做门控。
数据库可以携带 `screen.json` 边车（schema `gspec.screen/1`）声明自己的默认值：

```json
{
  "schema": "gspec.screen/1",
  "reads": {
    "min_breadth": 90.0,
    "min_identity": 80.0,
    "min_mapq": 20,
    "min_depth": 5.0,
    "min_relative_depth": 0.10,
    "relative_to": "lpxA"
  },
  "contigs": {
    "minid": 80.0,
    "mincov": 80.0,
    "merge_fragments": true
  }
}
```

优先级：**CLI 显式参数 > `screen.json` > 全局 CLI 默认值**。只有用户没有显式传入的
选项才会从边车补齐，所以 `gspec screen -d cje_cps ...` 可以零参数使用推荐值，而
`--min-mapq 30` 仍然只覆盖那一次运行。

安装方式：`gspec db build NAME INPUT --screen FILE`，或把 `screen.json` 直接放进已
安装数据库目录后运行 `gspec db build NAME` 重新投影（边车原样保留）。`gspec schema
screen` 打印 JSON Schema。

内置 `cje_cps` 面板已携带：MAPQ 20、10% `lpxA` 相对深度、depth 5、contig
`--merge-fragments`；逐基因 identity 在 `floors.json`（默认 90%，`lpxA`/`HS12` 80%）。

升级已安装的 `cje_cps` 目录：wheel 里的 bundle 只在数据库不存在时物化，已有副本不会
自动更新。把新的 `records.jsonl`/`floors.json`/`screen.json` 复制进目录后运行
`gspec db build cje_cps`，或删除目录让下一次筛查重新物化。
