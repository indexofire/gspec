# 空肠弯曲菌 Penner 分型 —— `cje_penner` 协议教程 {#cje-penner-guide}

`cje_penner` 是 gspec 随 wheel 内置的**复合（composite）数据库**，用于空肠弯曲菌
（*Campylobacter jejuni*）的分子 Penner 分型（耐热荚膜多糖 CPS，capsular
polysaccharide）。它通过一次 `gspec screen -d cje_penner` 融合三层证据：

1. **`locus`（TIER=A）** —— 来自 `cje_cpsv2`（CjejuniTyper 转换，31 个保守类别）的
   全 CPS 位点保守判定；
2. **`amplicon`（TIER=AMP）** —— 来自 `cje_cps` 的 Poly 2015 多重 PCR 扩增子谱，仅在
   全位点判定不可分型/缺失时作为灵敏度回退；
3. **`pcr`（TIER=PCR）** —— Poly 2015 引物产物大小规则，在基础判定匹配某个复合型时
   做括号细分。

最终输出融合判定及每一阶段的原始证据，因此胜出的层与原因都可以追溯。`cje_penner`
只接受组装序列，不是 CjejuniTyper 的完整移植：物种鉴定仍在上游完成，`lpxA`
是扩增/质控对照而不是物种门槛；具体限制见下文。

## 为什么分子 Penner 分型需要 composite

Penner 分型是基于耐热 CPS 抗原的血清学分类：47 个 Penner 血清型归并成约 35 个荚膜
型/复合型，因为多个血清型共享同一个 CPS 位点。CPS 位点长 15–42 kb，富含相变多聚
同聚 tract，重组频繁；草图组装中该位点可能只覆盖一部分或分散在多个 contig 上。

单一基因组方法会留下三类缺口：

- **全位点比对（`cje_cpsv2`）是最具特异性的基础层**：在 90% 一致性和 60% 参考覆盖度
  下给出 CjejuniTyper 的保守类别，并用跨型排除要求唯一匹配。它需要足够完整的 CPS
  位点序列；碎片化草图、非典型或新位点会落到 untypeable。
- **扩增子 PCR（`cje_cps`）是灵敏度层**：检测 Poly 2015 的短 CPS 靶标，在 15–42 kb
  位点断裂或仅部分组装时仍能工作。它比全位点判定更宽泛、特异性较低（存在交叉条带
  和共享扩增子），因此不能覆盖成功的全位点判定，也不能被提升为血清学结果。
- **引物产物括号（`pcr`）解决复合型内部细分**：保守全位点类别会合并 CPS 位点太相似
  而无法区分的成员（例如 HS4c = HS4/13/43/50/62/65）。Poly 2015 表 3/4 的引物条带
  模式提供基因组亚型括号（例如 HS4B 条带给出 `HS4c (HS16/64*)`），且不会在没有任何
  基础判定时凭空制造一个判定。

Composite 正是用声明式方式表达这个策略：按顺序评估 stage、第一个被接受的判定胜出、
保留所有阶段原始证据，并为 PCR 产物单独设置精修层。它不能塞进一个单一数据库/单一
规则集，因为这些层使用不同参考、不同阈值、不同失败模式，也有不同的接受条件。

```text
assembly.fna
  │
  ├─ locus (A, cje_cpsv2) ── 接受（高置信度唯一全位点匹配） ──► 基础判定
  │        │ 不接受 / untypeable
  │        ▼
  ├─ amplicon (AMP, cje_cps) ── 接受（高置信度扩增子谱） ──► 基础判定
  │        │ 没有可接受的基础判定
  │        ▼
  │   fallback: untypeable (atypical/novel CPS locus or non-jejuni)
  │
  └─ pcr (PCR) 作用于基础判定：只有当胜出的基础类型命中某条 `when` 规则，
           并且所需产物大小窗口满足时，才精修为括号亚型，设置
           TIER=PCR / STAGE=pcr；否则保持基础判定不变。
```

## 数据库内容与来源

整个配方随 wheel 发布在 `src/gspec/data/dbs/cje_penner/`，首次使用时无需联网即可
物化（`gspec db setup -d cje_penner` 是可选的预安装命令）：

| 组件 | 内容 | 在配方中的作用 | 来源 / 许可 |
|---|---|---|---|
| `cje_penner/composite.json` | `gspec.composite/1` 配方 | 声明三个阶段、fallback 与 PCR `when`/产物大小规则 | gspec 编写，随 wheel 分发 |
| `cje_penner_primers.tsv` | 36 对 Poly 2015 表 3 引物（表头外 36 行） | 电子 PCR（`gseek.ispcr`，最多 `max_mismatches: 2` 个替换） | Poly 等 2015，CC0 |
| `cje_cpsv2` | 39 条记录：38 条完整 CPS 位点参考（15.7–41.7 kb）+ `lpxA` 质控；`penner_cps_v2` 方案含 31 条 `exact_set` 规则 | `locus` 阶段，TIER=A | CjejuniTyper v1.01 转换，CC BY 4.0；底层位点来自公共 INSDC/PubMLST 登录号；2026-11-07 转换、2026-11-14 评估并入库 |
| `cje_cps` | 42 条记录：36 个 CPS 扩增子靶标 + `lpxA` 对照 + 人工整理 `HS45_2`–`HS45_5` 等位基因 + `lpxA_2`；`penner_cps` 方案含 39 条 `exact_set` 规则 | `amplicon` 阶段，TIER=AMP | Poly 等 2015 CC0 + NCBI 公共领域登录号；gspec 整理补充见上 |

两个面板本身也都是独立数据库（可直接 `gspec screen -d cje_cpsv2 ...` 或
`gspec screen -d cje_cps ...`）；`cje_penner` 负责组合它们并叠加 PCR 精修。

### `locus` 阶段 —— 全 CPS 位点基础判定（TIER=A）

- 阶段配置：`{"name": "locus", "db": "cje_cpsv2", "scheme": "penner_cps_v2",
  "tier": "A"}`（接受 score 0 以上且非 low 置信度的判定；`exact_set` 规则只会在
  唯一类别匹配时给出 1.0）。
- `penner_cps_v2` 要求 `lpxA` 质控基因存在，然后在**≥90% 一致性、≥60% 参考覆盖度**
  下匹配一个完整 CPS 参考，并用跨型排除（`exact_set`，cutoff 1.0）。它输出 31 个
  保守类别之一，包括复合型，例如 `HS4c (HS4/13/43/50/62/65 complex)`、
  `HS1c (HS1/44 complex)`、`HS5_31c (HS5/31 complex)`、`HS6_7c`、`HS8_17c`、
  `HS15c`、`HS23_36c`、`HS33_35`、`HS45c (HS45/32/60 complex)`。
- 面板默认值（`screen.json`）为 contig `minid: 90`、`mincov: 60`、
  `merge_fragments: true`；`lpxA` 的一致性下限为 80%。`lpxA` 缺失、或无匹配/跨型
  不唯一时，方案输出低置信度 fallback（composite 不接受），级联继续往下走。
- 为什么放第一层：位点完整时它的特异性在三层中最高；一旦成功，后续扩增子或 PCR
  冲突不会覆盖它。

### `amplicon` 阶段 —— Poly 2015 回退（TIER=AMP）

- 阶段配置：`{"name": "amplicon", "db": "cje_cps", "scheme": "penner_cps",
  "tier": "AMP", "require_confidence": "high"}`。
- 只有在 `locus` 阶段未被接受（没有全位点判定）时才会进入。它要求 `lpxA` 对照及
  匹配 Poly 2015 表 4 的扩增子存在/缺失谱（`exact_set`，规则要求**≥95% 一致性、
  ≥90% 覆盖度**；面板默认 `minid: 80`、`mincov: 80`、`merge_fragments: true`；
  `lpxA`/`HS12` 一致性下限 80%）。`require_confidence: "high"` 拒绝模糊或 fallback
  的扩增子谱。
- 它是**碎片化/部分位点的灵敏度回退，而不是第二个全位点判定**：`TIER=AMP`、
  `STAGE=amplicon` 表示仅扩增子水平，不应描述为全位点或血清学验证结果。Poly 2015
  的注意事项同样成立：HS45 条带也出现在 HS5/31、HS32 和 HS60 位点；`HS4/13/64`、
  `HS4 complex`、`HS6/7`、`HS8/17`、`HS23/36`、`HS33/35`、`HS5/31` 是复合谱型；
  单独 HS45 扩增子只能说明“HS45 样”，不是 HS45 血清型的证明。

### `pcr` 阶段 —— 括号精修（TIER=PCR）

- 阶段配置：`{"name": "pcr", "kind": "pcr", "db": "primers", "tier": "PCR",
  "primers": "cje_penner_primers.tsv", "max_mismatches": 2, ...}`。
- 它**不会凭空做基础判定**。级联选出基础判定后，它只扫描匹配的 `when` 规则所需的
  引物对（`cje_penner` 所有规则都用 `when` 限定基础类型），检查产物大小窗口。
  没有产物或产物不在窗口内时，基础表型、tier 和 stage 保持不变；如果扩增出阳性产物
  但未命中规则，`EVIDENCE` 仍会记录原始产物。命中规则时精修表型，设置
  `TIER=PCR`、`STAGE=pcr`，此时 `SCORE` 为扩增子大小（bp，例如 `Mu_HS4B` 的
  `652.0000`），不是 [0,1] 评分。规则按声明顺序评估，首个命中者生效。

`composite.json` 中的九条括号规则：

| 基础判定（`when`） | 所需 PCR 产物及大小窗口 | 精修后表型（`set`） | 说明 |
|---|---|---|---|
| `HS4c` | `Mu_HS4B` 625–680 bp | `HS4c (HS16/64*)` | 故意合并：HS52 在 Poly 2015 中是意外条带，不用于拆分 |
| `HS45c` | `Mu_HS32` 400–440 bp | `HS45c (HS32*)` | HS8 是文献记录过的交叉条带 |
| `HS45c` | `Mu_HS60` 220–260 bp | `HS45c (HS60*)` | |
| `HS45c` | `Mu_HS45` 110–150 bp | `HS45c (HS45*)` | 单独条带为 HS45 样 |
| `HS15c` | `Mu_HS58` 70–120 bp | `HS15c (HS58*)` | |
| `HS1c` | `Mu_HS1` 590–630 bp | `HS1c (HS1*)` | 在 Poly 独立条带基础上的 gspec 扩展 |
| `HS1c` | `Mu_HS44` 140–160 bp | `HS1c (HS44*)` | |
| `HS5_31c` | `Mu_HS31` 830–890 bp **且** `Mu_HS15` 300–400 bp | `HS5_31c (HS31*)` | HS15 条带标记 HS31 |
| `HS5_31c` | 仅 `Mu_HS31` 830–890 bp | `HS5_31c (HS5*)` | |

所有括号结果都是**预测的基因组亚型**，不是血清学验证过的 Penner 型别。
`HS4c (HS16/64*)` 故意保持合并；`HS1c (HS1/HS44*)` 是 gspec 在 Poly 2015 独立条带
基础上的扩展。

### Fallback（`TIER=-`，`STAGE=-`）

如果 `locus` 与 `amplicon` 都没有被接受的判定，输出为：

```text
untypeable (atypical/novel CPS locus or non-jejuni)
```

同时 `TIER=-`、`STAGE=-`、`SCORE=0.0000`。对于新/非典型 CPS 位点、非 *C. jejuni*
模板、`lpxA` 质控缺失或超出发表面板的谱型，这是预期结果，不一定是程序错误。
`cje_penner` 同时保留所有阶段原始证据，可以看到是位点缺失、扩增子置信度不足，还是
PCR 产物不匹配。

## 解读结果

`gspec screen -d cje_penner ...` 输出 `gspec.composite_result/1` 表（`--format json`
为 JSON）。输入多个文件时，每个组装在所有三个阶段完成后立即流式输出其行（`--jobs`
下保持输入顺序）；JSON 在结束时一次性写出：

| 列 | 含义 |
|---|---|
| `FILE` | 输入组装路径（`-p`/`--nopath` 时取 basename） |
| `PIPELINE` | 复合数据库名（`cje_penner`） |
| `PHENOTYPE` | 最终融合判定（位点/扩增子判定、PCR 括号亚型或 fallback） |
| `TIER` | 胜出 stage 声明的标签（`A`、`AMP`、`PCR` 或 `-`）；是静态层级标签，不是自动阈值 |
| `STAGE` | `composite.json` 中胜出的阶段名（`locus`、`amplicon`、`pcr` 或 `-`） |
| `SCORE` | 胜出阶段的分数：locus/amplicon 为规则分（exact-set 命中为 1.0），`STAGE=pcr` 时为扩增子大小（bp），fallback 为 0.0 |
| `EVIDENCE` | 各阶段原始结果用 `\|` 连接：`locus=...\|amplicon=...\|pcr=...`；`-` 表示无 |

100 个 *C. jejuni* 基因组实际运行中的代表性输出：

```tsv
FILE                  PIPELINE    PHENOTYPE                                  TIER  STAGE      SCORE     EVIDENCE
GCF_001223745.1.fna   cje_penner  HS2                                        A     locus      1.0000    locus=HS2(1.0000)|amplicon=HS2(1.0000)|pcr=-
GCF_001224345.1.fna   cje_penner  HS64                                       AMP   amplicon   1.0000    locus=untypeable (...)(0.0000)|amplicon=HS64(1.0000)|pcr=-
GCF_001225185.1.fna   cje_penner  HS4c (HS16/64*)                            PCR   pcr        652.0000  locus=HS4c (HS4/13/43/50/62/65 complex)(1.0000)|amplicon=HS64(1.0000)|pcr=Mu_HS4B(652bp)
GCF_001762995.1.fna   cje_penner  untypeable (atypical/novel CPS locus...)  -     -          0.0000    locus=untypeable (...)(0.0000)|amplicon=untypeable (...)(0.0000)|pcr=-
```

该次运行中的层级分布为：`A/locus` 58 个、`AMP/amplicon` 19 个、`PCR/pcr` 15 个、
`-/ -` 8 个。JSON 形式（`gspec.composite_result/1`）包含相同字段，另加每个阶段的结构化
`evidence`（数据库阶段为 `phenotype`、`score`、`confidence`、`scheme`；PCR 为
`products`）以及声明的 stage 元数据。

结果按以下方式解读：

- `TIER=A, STAGE=locus`：全 CPS 位点匹配，是本配方最强的基础判定。
- `TIER=AMP, STAGE=amplicon`：位点不可分型/缺失，仅为 Poly 2015 扩增子回退。
- `TIER=PCR, STAGE=pcr`：基础判定被 Poly 2015 引物括号精修；括号中的亚型按预测
  基因组亚型对待。
- `TIER=-, STAGE=-`：没有可接受的判定；查看 `EVIDENCE` 了解各阶段原始失败情况。

## 使用

```bash
# 首次使用从 wheel 物化 cje_penner + cje_cpsv2 + cje_cps
gspec db setup -d cje_penner

# 查看来源、引物表和注意事项
gspec db info -d cje_penner

# 单个组装
gspec screen -d cje_penner isolate.fna
gspec screen -d cje_penner isolate.fna --format json

# 批量（composite 阶段较重，建议跨基因组分并行）
gspec screen -d cje_penner -j 8 -t 1 *.fna > cje_penner.tsv
```

`cje_penner` **只接受组装 FASTA**。短读长无法提供完整 15–42 kb 位点，且
`gseek.ispcr` 需要序列；composite 会拒绝 FASTQ 位置参数/`-1/-2`。reads 请直接使用
扩增子面板（结果保持在扩增子水平）：

```bash
gspec screen -d cje_cps -1 R1.fastq.gz -2 R2.fastq.gz --format json
```

如果 FASTQ 样本需要 `HS4c (HS16/64*)`，请先组装再走 FASTA 配方。

不需要回退/composite 语义时，也可单独使用全位点面板：

```bash
gspec screen -d cje_cpsv2 isolate.fna --format json
```

## 限制与注意事项

- **不是完整 CjejuniTyper 移植。** 本配方实现保守全位点类别 + Poly 2015 复合型括号；
  CjejuniTyper 的 HS29/HS55 覆盖规则、HS8/17 BLASTX 括号、HS23/36 poly-G/C 括号等
  方法未在此实现。
- **复合型级别报告。** 31 个全位点类别会合并部分血清型（HS4c、HS6/7c、HS8/17c、
  HS23/36c、HS33/35、HS45c、HS5/31c）。括号亚型是预测的基因组亚型，不是经过验证的
  Penner 血清型。
- **HS4c 保持合并（`HS16/64*`）。** Poly 2015 的 HS52 条带是意外产物，不使用它拆分
  HS16 与 HS64；`HS1c (HS1/HS44*)` 是 gspec 扩展。
- **物种鉴定在上游。** `lpxA` 是扩增/质控门控，不是 *C. jejuni* 特异标记；*C. coli*
  也能打开它，甚至给出仅扩增子的 HS 判定。仅用于 *C. jejuni* subsp. *jejuni*，并
  另行做物种验证。
- **扩增子回退是灵敏度层，不是特异性层。** 单独 HS45 条带表示“HS45 样扩增子”，
  不是 HS45 血清型；HS32 与 HS8 存在交叉条带；`TIER=AMP` 结果不要提升为全位点/血清学
  结果。
- **全位点灵敏度与新位点。** `cje_cpsv2` 要求 ≥60% 参考覆盖度；碎片化位点会落到
  扩增子/fallback。与已知型别 ≥85% 覆盖的未知 CPS 位点可能被误判（Khemnu 新位点
  评估中 4/20）；低覆盖度匹配请人工复核。
- **相变 / 组装质量。** CPS 位点长度和基因内容可变，草图组装可能将其打断；composite
  只读取 FASTA，reads 请先组装。
- **untypeable 是有信息量的结果。** Poly 2015 评估中 12.5–12.8% 分离株不可分型；
  `untypeable` 是针对非典型/新谱型和超范围模板设计的 fallback，不是程序崩溃。

## 来源与参考文献

内置内容按组件许可再分发（Poly 引物表 CC0；CjejuniTyper 转换 CC BY 4.0；扩增子靶标
CC0/公共领域）。引用：

- Poly F, Serichantalergs O, Kuroiwa J, Pootong P, Mason C, Guerry P, Parker CT.
  *Updated Campylobacter jejuni Capsule PCR Multiplex Typing System and Its Application to
  Clinical Isolates from South and Southeast Asia.* PLoS ONE 2015;10(12):e0144349.
  doi:10.1371/journal.pone.0144349（CC0）。
- Poly F, Serichantalergs O, Schulman M, Ju J, Cates CN, Kanipes M, Mason C, Guerry P.
  *Discrimination of major capsular types of Campylobacter jejuni by multiplex PCR.*
  J Clin Microbiol 2011;49(5):1750–1757. doi:10.1128/JCM.01676-10。
- Juric D, Ferencak I, Gveric Grginic A, Zmak L, Tabain I. *CjejuniTyper: integrated
  in silico typing of Campylobacter jejuni capsule and lipooligosaccharide loci with
  GBS-associated genomic profiling.* Front Microbiol 2026;17:1943123.
  doi:10.3389/fmicb.2026.1943123（数据库转换 CC BY 4.0；CjejuniTyper v1.01）。
- Klena JD, Parker CT, Knibb K, Ibbitt JC, Devane PM, Horn ST, et al. *Differentiation of
  Campylobacter coli, Campylobacter jejuni, Campylobacter lari, and Campylobacter
  upsaliensis by a multiplex PCR developed from the nucleotide sequence of the lipid A gene
  lpxA.* J Clin Microbiol 2004;42(12):5549–5557. doi:10.1128/JCM.42.12.5549-5557.2004。
- Penner JL, Hennessy JN. *Passive hemagglutination technique for serotyping Campylobacter
  fetus subsp. jejuni on the basis of soluble heat-stable antigens.* J Clin Microbiol
  1980;12(6):732–737. doi:10.1128/jcm.12.6.732-737.1980。
- Pike BL, Guerry P, Poly F. *Global Distribution of Penner Serotypes: A Systematic
  Review.* PLoS ONE 2013;8(6):e67375. doi:10.1371/journal.pone.0067375。

通用 composite schema 与执行引擎见[复合数据库](./composites.zh.md)；独立面板见
[数据库](./databases.zh.md)。
