# OmicsPilot 1.0

**[Open the app](https://omicspilot.streamlit.app) · [简体中文](#zh) · [Deployment](DEPLOY.md) · [Methods](METHODS.md) · [License](LICENSE) · [Citation](CITATION.cff)**

OmicsPilot is a Streamlit workbench for comparing two independent groups using transcriptomics, metabolomics, or both. It connects differential genes and metabolites through a curated evidence table. The two assays can come from separate cohorts. The web interface and generated reports are in Chinese.

## Try the synthetic study

Open the app, keep **模拟研究** (synthetic study) selected and click **运行分析** (run analysis). The example includes 80 participants, 200 genes and 40 metabolites. With the default Python settings, expect 20 selected genes, 9 selected metabolites and 20 genes supported by the evidence table. The example contains simulated signals for testing.

To run locally with Docker Compose, use the following commands and open [localhost:8501](http://localhost:8501).

~~~bash
git clone https://github.com/statddd25/OmicsPilot.git
cd OmicsPilot
docker compose up --build
~~~

Compose defaults to Python. See [R setup](DEPLOY.md#r-setup) for the full image and [local installation](DEPLOY.md#python) for Python 3.12.

## Analyze your data

1. Choose **上传数据** (upload data), download the templates and confirm permission to process the data on this server.
2. Supply a sample sheet and at least one feature matrix. Use UTF-8 CSV, TSV or tab-delimited TXT, up to 20 MiB per file. Add a second sample sheet for a separate metabolomics cohort, an evidence table for integration or a GMT file for enrichment.
3. Expand **模型、富集与评分选项** (model, enrichment and scoring options). Select **limma** for continuous data or choose **r** for enrichment and scoring. The report lists the methods actually used.
4. Open **报告下载** (downloads) to save the project ZIP. It contains inputs and logs. Use **清空当前会话** (clear session) when finished.

> Uploads reach the application server. Use only authorized, de-identified data suitable for the hosting environment. Keep sensitive studies on controlled infrastructure.

## What you can run

| Task | Methods and outputs |
| --- | --- |
| Quality control | Missingness and batch checks, PCA, heatmaps |
| Differential analysis | Linear models or limma for continuous data, PyDESeq2 for raw RNA counts, interactive volcano plots |
| Integration | Gene–metabolite links with sources, ORA, ranked GSEA and ssGSEA |
| Prediction | Separate logistic models per assay, nested cross-validation, ROC, calibration and linear SHAP |
| Public data | Database links and optional single-accession downloads via GEOquery |
| Reproducibility | Markdown report, TSV tables, plots, settings, logs and checkpoints |

The hosted R environment supports limma and GSVA. When fgsea or clusterProfiler is unavailable, explicit R mode uses weighted permutation GSEA or a hypergeometric test, respectively. OPLS-DA requires a separate ropls installation. See [method details](METHODS.md).

For exploratory research only. The app accepts processed tables and RNA count matrices. It does not process raw spectra, retrieve evidence automatically or provide multi-user authentication.

## Development

Run `python -m unittest discover -s tests -v`. The [CI workflow](.github/workflows/ci.yml) checks Python, Docker Compose and R syntax. The full image build is manual. Report issues with synthetic examples only. The source uses the MIT license. External data and dependencies retain their own licenses.

- [app.py](app.py) provides the Streamlit interface.
- [pipeline.py](pipeline.py) and [visuals.py](visuals.py) coordinate analysis, export and plotting.
- [engine](engine/) contains the Python and R programs and checkpoint runner.
- [examples](examples/) and [tests](tests/) contain synthetic data and integration tests.

---

<a id="zh"></a>

## 中文说明

[在线分析](https://omicspilot.streamlit.app) · [部署教程](DEPLOY.md#zh) · [分析方法与输入](METHODS.md#zh) · [返回英文](#omicspilot-10)

OmicsPilot 将 GEO 与代谢组联合分析脚本整合为可本地运行的中文网页。支持独立双组研究，使用本地数据与 GMT 基因集。内置完全模拟的 80 人示例。无需 ChatGPT 账号或模型密钥。

### 上传与 R 分析

在联合分析中选择「上传数据」，下载模板并确认授权。每个文件上限 20 MiB。提供 UTF-8 样本表及至少一个矩阵（CSV、TSV 或制表符 TXT）。可另传独立样本表、证据表和 GMT。公开服务器仅适合获准公开处理的脱敏数据。结果包包含输入，下载后请清空会话。

展开「模型、富集与评分选项」，选择 limma 或将富集与评分引擎设为 r。已安装的 R 包显示在设置区。具体方法见报告。

### 先跑一次

在项目根目录执行：

```bash
docker compose up --build
```

访问 [http://localhost:8501](http://localhost:8501)，保持“模拟研究”与默认设置，点击“运行分析”。默认构建 Python 版。若需要 R，见 [完整镜像](DEPLOY.md#full)。

也可使用 Python 3.12：

```bash
python -m venv .venv
# Windows PowerShell 请使用 .\.venv\Scripts\Activate.ps1
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m streamlit run app.py --server.address 127.0.0.1
```

### 网页功能

| 区域 | 功能 |
|---|---|
| 联合分析 | 模拟研究、UTF-8 表格上传、独立队列样本表、手动阈值、缺失与批次检查 |
| 差异与质控 | 批次调整线性模型、PyDESeq2、交互火山图、连续数据 PCA 和热图 |
| 证据与富集 | 关系证据过滤、双侧统计量、交集、ORA、GSEA、ssGSEA |
| 模型验证 | 各连续矩阵单独建立正则逻辑回归，嵌套交叉验证、ROC、校准、混淆矩阵、线性 SHAP |
| 公共数据 | 外部数据库入口、可选 R GEOquery 单编号下载 |
| R 扩展 | 可选 ropls、fgsea、GSVA、clusterProfiler |
| 报告下载 | 中文 Markdown、TSV、引擎 PDF、计划、运行记录和检查点 ZIP |

仅用于探索研究。默认参数在内置模拟数据上得到 20 个基因、9 个代谢物、20 个交集基因。人为设置信号便于检查软件行为，不能外推到真实疾病。无原始谱图处理、自动靶点证据检索、自然语言代理、列线图、linkET 或多用户认证。敏感研究请在受控环境中运行。

### 开发与测试

执行 `python -m unittest discover -s tests -v` 运行测试。[自动化检查](.github/workflows/ci.yml) 覆盖 Python、Docker Compose 和 R 语法。完整镜像需手动触发构建。提交问题时请仅使用合成数据。源码采用 MIT 许可，依赖和外部数据遵循各自许可。

网页入口为 [app.py](app.py)，分析调度与绘图见 [pipeline.py](pipeline.py) 和 [visuals.py](visuals.py)。[engine](engine/) 包含 Python、R 脚本和断点续跑程序。[examples](examples/) 与 [tests](tests/) 提供模拟数据及集成测试。
