# Inputs, methods and reproducibility

[English](#inputs) · [简体中文](#zh) · [README](README.md) · [Deployment](DEPLOY.md)

## Inputs

Start with the [synthetic templates](examples/). Supply UTF-8 CSV or tab-delimited text, up to 20 MiB per file. Export Excel sheets as CSV first. Name the first column and use unique IDs. Matrix columns must match the sample sheet. Preserve leading zeros in identifiers.

| File | Layout and requirements |
| --- | --- |
| [samples.tsv](examples/samples.tsv) | `sample_id`, `group`, optional `batch` and `subject_id`. Use 0 for controls and 1 for cases, with at least five independent participants per group. |
| [G.tsv](examples/G.tsv) or [counts.tsv](examples/counts.tsv) | Genes in rows, samples in columns. Select normalized log2 expression or raw nonnegative integer counts. |
| [M.tsv](examples/M.tsv) | Metabolites in rows, samples in columns. Supply normalized log2 values or select log2 transformation for strictly positive abundances. |
| Separate metabolomics sheet | Same schema as the main sample sheet. Applies only to M. For M alone, the main sheet is sufficient. |
| [edges.tsv](examples/edges.tsv) | `gene_id`, `metabolite_id`, `source`, `relation`. Check species, identifiers, isomers and evidence types before analysis. |
| [sets.gmt](examples/sets.gmt) | One tab-separated line per set with name, description and gene IDs. Omit the header and record the source, version and species. |

Complete probe mapping, metabolite annotation, internal standard and drift checks upstream. Remove blanks and QC samples. Use empty cells, NA or NaN for missing values. Handle censoring and detection limits according to the study design. Raw sequencing reads, instrument spectra, paired or longitudinal observations and additional clinical covariates are outside the web workflow. Remove personal identifiers and import untrusted tables as plain text to avoid spreadsheet formula execution.

## Statistical workflow

1. **Quality control.** For continuous data, remove features with more than 20% missing values in either group, impute feature medians and remove constants. PCA uses scaled data. The batch-adjusted view preserves group effects. PCA displays up to 4,500 samples. Heatmaps show up to 15 features by FDR and 300 samples.
2. **Group comparison.** The default continuous model uses ordinary least squares with an intercept, group and available batch indicators. Features with no residual variance are skipped. Optional limma uses `lmFit` and `eBayes` on the prepared log2 matrix. Its moderated statistics feed screening, integration and ranking. Raw counts use PyDESeq2 with independent filtering. Complete group–batch confounding prevents estimation.
3. **Selection.** Effects are cases minus controls on the log2 scale. Apply Benjamini–Hochberg correction separately per matrix. The `selected` column in `*_screen.tsv` reflects the web thresholds. Counts without adjusted P values remain in the full count table. Python engine plots and `significant.tsv` use FDR below 0.05 and can differ from the selected analysis.
4. **Integration and ORA.** Join selected features through curated evidence, retaining sources and relations. Independent cohorts are linked by identifiers without participant-level correlation. The background consists of testable, annotated genes linked to selected metabolites. Python ORA uses an upper-tail hypergeometric test and BH correction for sets of 10–500 genes.
5. **Enrichment and scoring.** Rank genes by signed test statistics. Python GSEApy uses 1,000 permutations, set sizes 10–500 and seed 42. Python ssGSEA uses imputed continuous expression and sets of 5–500 genes. Scores are relative and plots use row scaling. Run separate GMT collections for distinct questions. Pathway scores do not estimate cell fractions.
6. **R engines.** Python is the default. For supported tasks, `auto` prefers available R packages and can fall back to Python. Explicit `r` mode uses clusterProfiler, fgsea and GSVA where available. Without clusterProfiler it uses an upper-tail hypergeometric test. Without fgsea it samples size-matched gene sets 1,000 times for weighted GSEA, using same-sign null scores for NES and empirical P values. Both alternatives use BH correction. This permutation procedure differs from fgseaMultilevel. R ssGSEA requires GSVA. Optional ropls uses seven-fold cross-validation and 200 permutations with at least seven participants per group. Full-data imputation makes OPLS-DA exploratory.
7. **Prediction.** Each continuous matrix gets a separate regularized logistic model. Stratified nested cross-validation uses five outer folds and three inner folds, selecting regularization by AUC. Imputation and scaling are fitted within folds. The model excludes batch. Review out-of-fold ROC, Brier score, calibration, confusion matrix and linear SHAP values in log odds under feature independence. Avoid whole-cohort feature selection and keep external validation data separate. Small samples can make calibration unstable.

## Review before interpretation

Check group direction, identifier overlap, empty results and confounding. Inspect `report.md`, `settings.json`, `run.txt` and checkpoint signatures for methods, versions and failed steps. Preserve the inputs, study design, evidence versions and project archive. Cite the methods, databases and original studies used. The app provides internal evaluation only.

---

<a id="zh"></a>

[返回英文](#inputs) · [项目首页](README.md#zh)

# 输入、统计与复现说明

## 数据模板

从“环境与帮助”下载合成数据，或直接查看 examples。每个输入最多 20 MiB，UTF-8 文本，逗号或制表符分隔。先在本地将 Excel 首表另存为 CSV。ID 作为字符串读取，保留前导零。首列必须命名且唯一，全部样本列对应样本表。

| 文件 | 内容 | 要求 |
|---|---|---|
| samples.tsv | sample_id、group，可加 batch、subject_id | 每组至少 5 人，0 对照，1 病例，独立受试者 |
| G.tsv 或 counts.tsv | 基因行、样本列 | 已标准化 log2，或选择原始非负整数计数模式，两者只选一个 |
| M.tsv | 代谢物行、样本列 | 已标准化 log2，若使用正值相对丰度需勾选 log2 转换 |
| 单独代谢组样本表 | 同 samples.tsv | 如传入则仅 M 使用。单独分析 M 也可仅传主表 |
| edges.tsv | gene_id、metabolite_id、source、relation | 自备已核实物种、ID、异构体和关系类型的先验证据，先按研究问题筛选 |
| sets.gmt | 集合名称、描述、基因 ID… | 无表头且每行一个集合，以制表符分隔。保存版本、来源和物种 |

上传前完成芯片探针映射、代谢物注释、内标和漂移检查。排除 QC 与空白样本。原始 FASTQ、仪器谱图、重复测量、配对、纵向研究及多协变量模型不在网页范围内。缺失使用空白、NA、NaN。左删失及低于检测限的缺失需按实验设计单独处理。不要上传姓名、病历号等身份信息。对不受信任的文本表格，以纯文本导入，避免自动执行电子表格公式。

## 方法与结果

1. 每组缺失率单独计算，连续矩阵任一组超过 20% 时过滤。按特征中位数填补后去常数列。PCA 先缩放，批次调整展示保留组别。PCA 图只显示前 4500 个样本，热图按 FDR 最多展示 15 项及 300 个样本。
2. 默认 Python 对连续矩阵拟合普通最小二乘，解释变量为截距、组别和可用批次。无经验贝叶斯收缩。跳过无残差方差特征。原始计数使用 PyDESeq2 与独立过滤。组别与批次完全混杂会报错。额外临床协变量不会自动使用。
3. 效应为病例减对照的 log2 差。每个矩阵分别控制 BH-FDR，网页按设定 FDR 和绝对效应阈值过滤。*_screen.tsv 中 selected 是网页最终入选标记，未定义校正值的计数项仅留在完整 counts.tsv。连续矩阵引擎的 significant.tsv、箱线图与单项表观 ROC 固定 FDR < 0.05。引擎 PDF 与自选阈值可能不同。
4. 交集按预筛后的边表连接两组差异特征，保留来源与关系。独立队列不做个体相关或特征拼接。ORA 背景为入选代谢物关联基因中可检验且有注释者。在 Python 中对大小 10–500 的集合做超几何右尾和 BH 校正。没有合格集合时报告失败，不填造结果。
5. GSEA 使用全体有效有符号检验统计量。Python GSEApy prerank 使用 1,000 次置换、集合大小 10–500、种子 42。ssGSEA 对连续表达的填补矩阵评分，Python 集合大小 5–500。结果为相对分数，图中再按行标准化。建议将 GO BP、CC、MF、KEGG、免疫标记 GMT 分别运行。套用任意通路集不会自动产生免疫细胞比例。
6. Python 是默认引擎。auto 对公共接口优先已安装的 R 包，缺失时回退 Python。选择 r 会锁定 R。连续矩阵可独立启用 limma，使用过滤填补后的 log2 矩阵，按可用批次调整，用 lmFit 和 eBayes 得到组间效应与 moderated t，执行 BH 校正。筛选、交集与排序采用此结果。原始计数仍使用 PyDESeq2。R 优先使用 clusterProfiler、fgsea 和 GSVA。指定 r 且缺少前两者时分别使用 phyper 右尾检验和加权 GSEA（按集合大小随机抽取基因 1000 次，以同号零分布计算 NES 和经验 P 值，再做 BH 校正）。结果与 fgseaMultilevel 有差异。ssGSEA 需 GSVA。ropls 的 OPLS-DA 需每组至少 7 人，7 折交叉验证、200 次置换。使用全数据填补，因此仅作探索。检查 R 日志、VIP、拟合对象及 PDF。
7. 预测模型仅使用单个连续矩阵。分层外 5 内 3 折，内层 AUC 选择正则化强度。各折从原始特征开始填补与缩放，模型无批次项。输出折外 ROC、Brier、混淆矩阵、校准与独立特征假设下的线性 SHAP，尺度为 log odds。样本很少时校准分箱不稳定。不要先用全队列筛选特征；若有独立测试集，仅上传开发集。这里没有外部验证或临床性能声明。

## 复查清单

保存原始输入、研究设计、证据版本、软件版本及项目包。查看 report.md、settings.json、run.txt 和 checkpoints 下各模块签名。网页导出成功模块的数据与图形。部分失败请先查看日志。检查组别方向、特征 ID 覆盖、显著项为空的原因、批次混杂和外部验证需求。引用实际使用的方法、数据库及对应原始研究。
