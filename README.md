# OmicsPilot 1.0

[在线分析](https://omicspilot.streamlit.app) · [Open app](https://omicspilot.streamlit.app)

**中文科研工作台 · Streamlit / Python / R / Docker**

[中文安装与发布教程](DEPLOY.md) · [分析方法与输入](METHODS.md) · [License](LICENSE) · [Citation](CITATION.cff)

OmicsPilot 将 GEO 与代谢组联合分析脚本整合为可本地运行的中文网页。支持独立双组研究，使用本地数据与 GMT 基因集。内置完全模拟的 80 人示例。无需 ChatGPT 账号或模型密钥。

## 上传与 R 分析

在联合分析中选择「上传数据」，下载模板并确认授权。每个文件上限 20 MiB。提供 UTF-8 样本表及至少一个矩阵（CSV、TSV 或制表符 TXT）。可另传独立样本表、证据表和 GMT。公开服务器仅适合获准公开处理的脱敏数据。结果包包含输入，下载后请清空会话。

展开「模型、富集与评分选项」，选择 limma 或将富集与评分引擎设为 r。已安装的 R 包显示在设置区。具体方法见报告。

## 先跑一次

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

## 网页功能

| 区域 | 功能 |
|---|---|
| 联合分析 | 模拟研究、UTF-8 表格上传、独立队列样本表、手动阈值、缺失与批次检查 |
| 差异与质控 | 批次调整线性模型、PyDESeq2、交互火山图、连续数据 PCA 和热图 |
| 证据与富集 | 关系证据过滤、双侧统计量、交集、ORA、GSEA、ssGSEA |
| 模型验证 | 各连续矩阵单独建立正则逻辑回归，嵌套交叉验证、ROC、校准、混淆矩阵、线性 SHAP |
| 公共数据 | 外部数据库入口、可选 R GEOquery 单编号下载 |
| R 扩展 | 可选 ropls、fgsea、GSVA、clusterProfiler |
| 报告下载 | 中文 Markdown、TSV、引擎 PDF、计划、运行记录和检查点 ZIP |

仅用于探索研究。默认参数在内置模拟数据上得到 20 个基因、9 个代谢物、20 个交集基因。人为设置信号便于检查软件行为，不能外推到真实疾病。无原始谱图处理、自动靶点证据检索、自然语言代理、列线图、linkET 或多用户认证。请仅在本地或受控网络使用上传功能。

## English quick start

Run `docker compose up --build`, open http://localhost:8501 and click the primary button to run the synthetic cohort. This Chinese-language Streamlit app processes log2 matrices or raw RNA counts, tests group differences, joins curated evidence, performs local GMT enrichment and estimates internal prediction performance. Python is the default target. Build with `docker build --target full -t omicspilot-full .` for R extensions. Use `OMICS_DEMO_ONLY=1` for a public demo. Never upload sensitive records to a public instance.

## Development

Run `python -m unittest discover -s tests -v`. The workflow in .github/workflows/ci.yml tests the Python UI, Docker Compose and R parsing. Trigger it manually to build the full R image. Source files are MIT licensed. Dependencies and external data retain their own licenses. Please report reproducible issues with synthetic inputs only.

- app.py — Streamlit interface
- pipeline.py / visuals.py — input validation, orchestration, charts and export
- engine/ — Python/R programs and checkpoint runner
- examples/ — synthetic fixtures and deterministic generator
- tests/ — pipeline and Streamlit integration tests
