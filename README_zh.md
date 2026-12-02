# Reg_Shiny：SCC 成员各自 clone、各自运行

Reg_Shiny 用 DNA VCF 的 genotype 分组，对照匹配 RNA-seq BAM 的 depth、junction 和局部序列证据。**默认连接 FHS WGS/RNA 数据，也可以在界面选择其他 SCC 文件。** 所有计算与测序数据均留在 SCC。

## 在 Interactive RStudio Server 启动

1. 在 SCC OnDemand 新建 **RStudio Server**，选择 **R 4.5.2、3 核、无 GPU** 和你有权限使用的项目，Extra qsub options 填 `-l mem_per_core=4G`。使用自己可写的持久化项目目录；v48 和 v50 两个 GENCODE 索引合计约需 3 GB，另需空间存放结果，不要把缓存和作业结果放在节点临时目录。
2. 在 RStudio **Terminal** 执行：

   ```bash
   git clone https://github.com/Luckyfruit88/Reg_Rshiny.git
   ```

   如 GitHub 要求认证，请使用自己已有权限的账号。GitHub 代码访问和 SCC 数据权限是两回事。
3. 通过 RStudio **File → Open Project** 打开 clone 中的 `Reg_R-shiny.Rproj`。仅在 Terminal 中 `cd` 不会改变 R Console 的工作目录。
4. 在 **R Console** 执行：

   ```r
   source("run_app.R")
   run_reg_shiny()
   ```

   也可以打开 `app.R` 后点击 **Run App**。启动器会把缺失的 SCC 原生工具路径载入当前 R 会话，使用 `samtools/1.23 regtools/1.0.0 bcftools/1.23`。R 4.5.2 的共享库已提供所需 R 包；其他环境缺包时可执行 `source("scripts/install_dependencies.R")`，仅安装到个人 R library。

首次启动，在 **Data sources → Output workspace** 选择持久化目录，再点击 **Prepare and connect**。FHS 配置会建立本账户的 VCF/BAM 清单与 GENCODE v48、v50 索引。再次打开同一工作区即可找到保存的数据集与结果。已显式配置的数据源可在启动时自动准备。

## 选择自己的 BAM / VCF

在 **Data sources → Custom SCC files** 中：

- 填写数据集名称及真实参考组装（如 GRCh38）。选择一个带索引的 VCF/BCF，或填写按 chromosome 映射到 VCF 的 TSV。
- 指定 BAM 文件/目录。进行 genotype 对照时，提供 `vcf_sample` 与 BAM 绝对路径的对应表；或选择严格匹配 BAM read-group `SM` 与 VCF sample ID。程序不猜测文件名与受试者的关系。
- 可填写匹配的参考 FASTA 和 GENCODE v48 GTF/已有 SQLite 索引。GENCODE v48 与当前 GT/AG 序列叠加需要兼容的 GRCh38；其他组装不会强行套用该注释。
- 点击 **Prepare and connect**。成功后才切换数据源，旧数据的查询和图不会被当成新数据；失败时保留原连接。

只有 BAM 时可以不填 VCF，使用 **Single BAM / demo**。[对应表与 VCF registry 示例](docs/DATA_SOURCES.md) 均为虚构样例，不含真实个体数据。

## 对比一组 variant

1. 打开 **Variant sets**，粘贴 1-based 坐标列表、上传 TSV/CSV，或填写 SCC 文件路径。选择输入组装、页顶 GENCODE 版本以及距剪接边界的窗口。原始 GLGC 表可使用 `chrom_hg38`、`pos_b38`、`ea`、`nea`。重现历史集合时请使用当时的名单或完整筛选条件。
2. 点击 **Compare variants**。总表保留输入顺序及重复的 trait / credible-set 行，并列出 VCF 匹配状态、附近的剪接边界和已有 RNA 作业。可从选中行进入 **Variant details**，也可把缺少 RNA 作业的记录送到 **Jobs** 审核所需资源。
3. **Variant summary TSV** 下载完整总表，**All comparison tables (.zip)** 下载全套明细。结果也会保存在 SCC 工作区。RNA 作业完成后，重新打开对比并点击 **Refresh evidence**，即可按原输入、版本和窗口生成新快照。可在 **Data sources → Download destination on this computer** 选择浏览器所在电脑的目录。缺少选目录功能的浏览器使用自身的下载设置。

**Splice-site usage** 将 SpliSER 拆分为输入验证、剪接位点读段计数、跨样本合并、SSE 导出和两组差异检验。输入格式、版本和验证方法见[使用说明](docs/SpliSER.md)。

## 查询和查看结果

输入 `CHROM:POS` 或 `CHROM:POS:REF:ALT`，选择对应记录后运行 **All matched BAMs**。界面报告实际配置、选中、成功和失败样本数（FHS 对应唯一参与者）；不存在的 genotype 不会补造，缺失 genotype 不是 0/0。

批量查询时，打开 **Jobs** 标签页（或点击侧栏的 **Batch submissions and saved jobs**），在 **Batch variants** 中每行输入一个坐标，然后点击 **Review batch and resources**。审核对话框会显示资源申请上限（每个不重复的查询行 16 核）；点击 **Confirm and submit full jobs** 之前不会提交任何任务。批量任务始终使用全部匹配的 BAM，当前窗口大小和过滤条件分别围绕每个 variant 冻结。查询与提交在后台处理，已提交的任务可在后续条目准备时开始计算。所有解析成功的 variant 会一次提交，但同时运行的只有 **Variants running at the same time** 设定的个数（默认 8，可设 1–16）：每个批量任务进入下一条通道，同一通道里前一个任务结束后（无论成功或失败，也无论 app 是否开着）由调度器自动启动下一个。通道由你的所有批次共用。**Batch progress** 按批次显示已完成、运行中、等待和失败的任务数，**Resume all failed batch jobs** 会把失败或中断的批量任务送回各自的通道。每条输入都有独立的提交结果或失败原因；同一坐标有多个 REF/ALT 时，需要改用明确的 `CHROM:POS:REF:ALT`。在任务列表中打开某个任务，即可查看它自己的结果和日志。

**RNA allele evidence** 保留 RNA 碱基计数表，并按 genotype 显示逐碱基平均覆盖度、参考序列、GT/AG 改变和实测 junction 支持。不同 genotype 共用刻度；测量为 0 与不可用 NA 分开。GENCODE 页显示参考 transcript/exon/CDS/UTR 和精确 junction 注释。上述结果用于检查剪接证据，不单独证明因果，也不是正式 PSI。

**Genotype association** 标签页对每个观测到的 intron 边界对运行 Model 1：以加性 ALT 剂量（仅双等位二倍体 genotype）对 `100 × exact junction reads / denominator reads` 做 OLS，不校正协变量或亲缘关系，p 值为名义值。样本的分母须 ≥ 20 reads。边界对须满足 `mac` ≥ 5 且至少 2 个剂量组各 ≥ 5 人（否则为 `LOW_MAC`），并且有 exact reads 的样本 ≥ 10、exact reads 总数 ≥ 20（否则为 `LOW_SUPPORT`）；其余状态为 `TOO_FEW_SAMPLES`、`SINGLE_DOSAGE`、`CONSTANT_OUTCOME` 和 `PERFECT_FIT`（残差平方和 ≤ 1e-10 × 总平方和）。只有 `OK` 行给出 p 值，BH q 值只在同一结果的 `OK` 行之间计算；`OK` 不代表显著，界面不设显著性阈值。低于 1e-300 的 p 值显示为 `< 1e-300`，并另列 `log10_p_value`。每个拟合行另有 95% 置信区间、置换检验 p 值（`p_permutation`：携带者很少或 junction 只在少数样本出现时 t 检验过于乐观，置换检验仍然有效）和 `caution` 标记；`usage_start_*`/`usage_end_*` 给出该边界对在共享同一边界的观测边界对中的占比。可导出逐样本的 junction 计数和 bin 计数，用于在 app 外拟合带协变量或亲缘关系的模型。junction 只要有一侧边界相邻的外显子碱基落在分析区间内就会保留。定义见 [Metric definitions](docs/METRICS.md#genotype-association-model-1)。

同一标签页还对 **splice-site bin ratio** 运行 Model 1：`1 − intron reads / exon reads`，即剪接位点处内含子 bin 与相邻外显子 bin 的 reads 之比。

- 变异 50 bp 以内的每个 GENCODE donor/acceptor 位点都会计算（使用页面顶栏选择的版本，默认 v48，可选 v50；版本随作业保存，已保存作业不受切换影响），每个位点一行。BH 在这些位点之间校正，与 junction 表分开。
- bin 的 reads 与深度、junction、分母使用同一批保留 reads。RF/FR 模式只计与位点同链的 reads；XS 模式不分链。
- 内含子/外显子 bin 宽度（默认 25 bp）和每个样本的最少外显子 bin reads（默认 10）在第 2 步设置，并随作业冻结。bin 必须落在分析区间内。
- 批量输入可在行尾加 `site=none`，跳过该行的 ratio。

定义见 [Metric definitions](docs/METRICS.md#splice-site-bin-ratio)。

全量比较作为独立 SCC 作业运行，关闭浏览器不会停止。回到相同的 prepared dataset，可在保存的作业列表中打开或恢复。原始 BAM/VCF 只读，不自动重建源索引。

**Variant interpretation（变异解读）** 标签页回答“这个变异做了什么、已知什么”：

- **本地自动完成（无需联网，几秒）**：按所选 GENCODE 版本和参考序列逐转录本计算后果（错义、同义、终止、剪接位点等，含 c./p. 记号）；对与该变异相关的剪接改变（TOPMed sQTL 或当前结果中随 ALT 增多的内含子、SpliceAI 预测的位点、变异直接破坏的必需剪接位点），重新拼接编码转录本并翻译，给出预测的蛋白后果（框内缺失/插入、移码、提前终止、是否预计触发无义介导的 mRNA 降解）；CADD v1.7；SCC 上 TOPMed 六种组织/细胞（肺、单核细胞、鼻上皮、PBMC、T 细胞、全血）的 cis-eQTL / cis-sQTL，并比较效应是各组织共享还是特异（另有一个用这些 TOPMed 数据训练的跨组织模型，给出每个组织中效应存在的把握程度，并对未检测的组织给出预测）；FHS 全血 sQTL / eQTL；GTEx v11 五十个组织的 cis-eQTL（该变异在哪些组织是哪些基因的 eQTL、方向、全血中是否显著）；血浆蛋白 cis-pQTL（UKB-PPP 和 FHS 两套汇总统计，给出该变异对邻近每个蛋白的效应，并对显著的蛋白做单信号精细定位，得到该变异是因果变异的后验概率）；当该变异同时关联多个分子性状（剪接、表达、蛋白）时，自动做共定位，判断它们是同一个因果变异还是不同的因果变异；本地 GWAS Catalog（该位点已发表的性状关联）和 ClinVar（该等位基因的临床分类）；变异所在基因、其 sQTL/eQTL 靶基因及 cis-pQTL 蛋白基因的 Reactome 通路和 MSigDB 基因集。
- **按需运行**：点 **Run SpliceAI** 在本地预测剪接位点的获得/丢失（约 1–2 分钟）；点 **LD with GWAS variants** 用所连接数据集自己的 WGS 基因型计算该变异与 ±500 kb 内 GWAS Catalog 变异的连锁不平衡 r²（约 30 秒，只保留相关系数和样本数，不显示基因型或样本 ID）；点 **Query public databases** 查询 Open Targets、GTEx、MyVariant.info，得到 GWAS 精细定位可信集、pQTL 和各组织表达。公共查询只发送变异的染色体、位置、等位基因和基因 ID，不发送任何样本、基因型或队列信息。
- **Evidence summary**：按固定规则对蛋白序列、蛋白丰度、剪接、表达、疾病、通路、组织七个问题给出证据等级（Strong / Moderate / Limited / None found / Not assessed）。等级用于排序和后续验证，不是临床分级；只有关联而没有预测或精细定位时最高为 Moderate。

选中 REF/ALT 记录后即可使用，不必先跑 RNA 比较。规则和数据来源见 [docs/INTERPRETATION.md](docs/INTERPRETATION.md)。

## 每位成员的文件与权限

私有配置、清单、索引和结果存放在所选工作区的 `uid-<uid>/` 下。新 clone 可以直接打开同一工作区。旧版可选择原来的 `.reg_shiny` 目录读取历史。如需换目录，可用 **Recover results from an earlier version** 复制已验证的完结任务。仍在运行的作业继续使用原目录。

默认 FHS 源数据需要已有 `mtdna-alcohol` 和 `sequencing` 权限。clone 代码不会新增数据权限。不要使用他人的私有 `.git`、缓存、用户作业目录或 OnDemand rnode 链接。

每个新全量任务独立申请 **16 核**（15 个 RNA worker 和 1 个协调进程）、4 GB/核，默认 12 小时上限。例如，3 个 variant 同时运行会占用 **48 核**，不会共享一份 16 核；一个批次同时最多占用 通道数 × 16 核（默认 8 条通道即 128 核），单个提交的任务不进通道排队。实际并行启动时间取决于 SCC 排队和资源可用性；增加核数不保证耗时减半。

计费项目与时限可在启动前设置 `REGSHINY_SGE_PROJECT`、`REGSHINY_FULL_WALLTIME`；`REGSHINY_BATCH_LANES`（1–16）设置批量任务同时运行个数的默认值。旧的 `REGSHINY_FULL_CORES` 不再改变新任务的 16 核配置；历史任务恢复时保留其冻结的原资源配置。交互界面仍按 RStudio 核数使用 1–2 个后台 worker，不承担全量计算。

更新时先停止 app，在本 clone 的 Terminal 中执行 `git pull --ff-only`，然后重新启动。更新不会主动删除私有缓存和作业；重连时仍检查源文件身份。

[测试与验收说明](docs/VALIDATION.md) · [完整指标定义](docs/METRICS.md)

## 仓库结构

`app.R` 负责组装应用，`run_app.R` 是启动器。应用代码在 `src/`（`*_backend.R` 为计算，`*_module.R` 为 Shiny 模块，另有 `data_sources.R`、`variant_jobs.R`、`runtime_setup.R`）；辅助程序在 `scripts/`，测试在 `tests/`，配置模板在 `config/` 和 `examples/`，样式表在 `www/`。在仓库根目录运行 `Rscript tests/run_tests.R` 执行测试。

## 许可证

Reg_Shiny 的源代码和文档采用 [MIT 许可证](LICENSE)。上游来源与许可声明见 [第三方声明](THIRD_PARTY_NOTICES.txt)。

软件许可证不授予 FHS 或其他受控数据、BAM/VCF 文件及外部参考资源的访问或再分发权；这些资源仍遵循各自的访问与使用条款。第三方软件依赖保留各自的许可证。
