# Deploy OmicsPilot 1.0

[English](#docker) · [简体中文](#zh) · [README](README.md) · [Methods](METHODS.md)

## Docker

Install Docker with Compose. From the repository root, start the Python image and open [localhost:8501](http://localhost:8501). Set `OMICS_PORT` in a local `.env` file to change the host port. Compose binds to localhost.

~~~bash
docker compose config
docker compose up --build -d
docker compose ps
docker compose logs -f
~~~

Press Ctrl+C to stop following logs. Download results before stopping the service with `docker compose down`.

## Python

Use Python 3.12 in a virtual environment. On macOS or Linux run the following commands.

~~~bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m pip check
python -m streamlit run app.py --server.address 127.0.0.1
~~~

On Windows, create the environment with `py -3.12 -m venv .venv` and use `.venv\Scripts\python.exe` in place of `python` for the last three commands. Open **环境与帮助** to inspect package versions. Optional tools may appear as missing.

## R setup

For Docker, put the following settings in `.env` and rebuild. Leave GEO access disabled unless the server may contact NCBI.

~~~ini
OMICS_TARGET=full
OMICS_ENABLE_GEO=0
OMICS_DEMO_ONLY=0
~~~

~~~bash
docker compose up -d --build
docker compose exec omicspilot Rscript --vanilla engine/specialist.R check
docker compose exec omicspilot Rscript --vanilla engine/install.R check
~~~

The full build downloads packages from Debian, CRAN and Bioconductor. Compilation may take hours. If it fails, review the first compiler error and check system libraries and R compatibility. Use `OMICS_TARGET=python` to restore the Python build.

For an existing local [R installation](https://cran.r-project.org/), make sure Rscript is on PATH. Windows source builds may require Rtools. Install only the groups you need.

~~~bash
Rscript --vanilla engine/install.R limma geo opls gsea immune ora
Rscript --vanilla engine/specialist.R check
~~~

Restart the local app after installation. Select limma separately from the enrichment engine. To enable GEOquery, set the environment variable `OMICS_ENABLE_GEO=1` before launch. Supply one GSE accession and review each platform separately.

## GitHub and Streamlit Community Cloud

1. Fork the repository or push the source to an empty GitHub repository. Review staged files and exclude credentials, datasets and output archives. Keep the workflow and Streamlit configuration directories.
2. In [Community Cloud](https://share.streamlit.io/), select the repository, branch `main`, entry point `app.py` and Python 3.12. The hosted app uses [requirements.txt](requirements.txt) and [packages.txt](packages.txt). The full Docker image has additional R dependencies.
3. In Streamlit Secrets set `OMICS_DEMO_ONLY = "1"` for synthetic data only or `OMICS_DEMO_ONLY = "0"` for uploads. An environment value of 1 overrides the upload setting. Check the live data-source selector after deployment.

This app has no built-in account management, audit trail or per-user quotas. Limit access, concurrency and request rates at the hosting layer. Keep restricted data on controlled infrastructure. Uploads reach the server and the exported ZIP includes inputs and logs.

## Verification and recovery

Run the synthetic example and inspect the report for completed steps. Repeating the same analysis in the current session reuses verified checkpoints. For a trusted extracted project with the original directory structure, run the following from its parent repository, adjusting the path as needed.

~~~bash
python engine/workflow.py resume work/plan.json --out work/checkpoints --offline
python -m unittest discover -s tests -v
~~~

The CLI resumes engine steps with existing inputs. Use the web app to change thresholds or regenerate reports. The web app cannot import a project ZIP across sessions. Keep the exported project private.

---

<a id="zh"></a>

[返回英文](#docker) · [项目首页](README.md#zh)

# OmicsPilot V1.0 部署与开源教程

适用对象为首次部署的研究人员和维护者。解压源码，进入包含 app.py、compose.yaml 的 OmicsPilot 目录。已具有 Git、Python 或 Docker 的用户可直接选对应路线。首次安装需要联网。建议先用自带示例验证，再接入研究数据。

| 目标 | 方式 | 需要的工具 |
|---|---|---|
| 尽快看到网页 | A | Docker Desktop 或 Docker Engine + Compose v2 |
| 本机调试与研究 | B | 64 位 Python 3.12，可另装 R |
| GEOquery、OPLS-DA、R 富集 | C | Docker 完整镜像或本机 R |
| 开源代码与公开体验 | D | GitHub，另选网页主机 |

## A. Docker 快速启动

1. 安装并启动 [Docker Desktop](https://www.docker.com/products/docker-desktop/) 或 Linux 版 Docker Engine 与 Compose。Windows 使用 Linux 容器。
2. 在解压后的项目目录打开终端。先确认 Docker 正在运行。
3. 执行以下命令。首次拉取镜像和安装依赖需要时间。

```bash
docker version
docker compose version
docker compose config
docker compose up --build -d
docker compose ps
docker compose logs -f
```

看到服务启动后，在浏览器访问 [http://localhost:8501](http://localhost:8501)。按 Ctrl+C 退出日志查看，后台容器仍会运行。点击“运行分析”。默认应看到 20 个入选基因、9 个入选代谢物和 20 个交集基因。进入“报告下载”保存完整项目 ZIP。

结束前先下载结果，再执行：

```bash
docker compose down
```

Compose 默认仅绑定本机回环地址。要修改端口，在项目根目录创建名为 .env 的纯文本文件，写入 `OMICS_PORT=8502`，再次启动后使用相应端口。默认没有挂载持久卷，容器重启可能清空临时数据。避免把真实数据写入代码目录。

## B. 本地 Python

安装 [Python 3.12](https://www.python.org/downloads/)。终端应位于项目根目录。无需激活虚拟环境即可执行以下命令。

**Windows PowerShell**

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install --upgrade pip
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe -m pip check
.\.venv\Scripts\python.exe -m streamlit run app.py --server.address 127.0.0.1
```

**macOS / Linux**

```bash
python3.12 -m venv .venv
.venv/bin/python -m pip install --upgrade pip
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -m pip check
.venv/bin/python -m streamlit run app.py --server.address 127.0.0.1
```

访问 [http://localhost:8501](http://localhost:8501)，停止服务按 Ctrl+C。打开“环境与帮助”查看包版本。GEOparse、SHAP、质谱工具等通用检查项属于可选包，当前网页主路径无需安装它们。项目锁定经过本次测试的直接依赖，传递依赖由 pip 解析。无法找到发行版时先检查 Python 版本、平台与镜像源同步状态，再考虑更换版本并重新测试。

<a id="full"></a>
## C. 添加 R 专项功能

### Docker 完整版

项目根目录新建或编辑 .env，每个选项单独一行。若只需本地 R 计算，将联网选项保持为 0。

```ini
OMICS_TARGET=full
OMICS_ENABLE_GEO=1
OMICS_DEMO_ONLY=0
```

```bash
docker compose up -d --build
docker compose exec omicspilot Rscript --vanilla engine/specialist.R check
docker compose exec omicspilot Rscript --vanilla engine/install.R check
```

完整构建会访问 Debian、CRAN、Bioconductor，可能需要较大内存、磁盘和数小时编译。目标包为 GEOquery、Biobase、ropls、fgsea、GSVA、clusterProfiler 及 ora 组附带包。其余可选包显示 missing 并不影响已安装模块。若完整构建失败，保留第一条编译错误，检查缺失系统库和 R/Bioconductor 兼容性，先将 OMICS_TARGET 改回 python 继续分析。直接执行 docker build 时请显式声明 --target python 或 --target full。

### 已有本机 R

从 [CRAN](https://cran.r-project.org/) 安装与 Bioconductor 兼容的 R，确认终端能找到 Rscript。Windows 源码编译可能需要匹配的 Rtools。以下命令在本机终端执行。

```bash
Rscript --version
Rscript --vanilla engine/install.R limma geo opls gsea immune ora
Rscript --vanilla engine/specialist.R check
```

仅需 OPLS-DA 可执行 `Rscript --vanilla engine/install.R opls`。无参数运行安装器会尝试更多可选包，包括 GitHub 上的 linkET，网页并未接入全部可选包。安装后重启网页，选择后端 r 或 auto。若要下载 GEO，启动网页前在 PowerShell 执行 `$env:OMICS_ENABLE_GEO="1"`，在 macOS/Linux 执行 `export OMICS_ENABLE_GEO=1`。下载仅接受 GSE 数字编号，需访问 NCBI。导出的不同平台分别核查。

## D. GitHub 开源发布

1. 打开 [GitHub 新建仓库](https://github.com/new)，可命名为 OmicsPilot。选择 Public。源码已带 README、MIT LICENSE 和 .gitignore，创建空仓库即可。
2. 检查 LICENSE 与 CITATION.cff。默认署名 OmicsPilot contributors。发布前确认权利、署名、第三方许可和数据授权。示例全为合成数据。不要把私人数据、密钥、分析项目 ZIP、日志或虚拟环境提交到仓库。
3. 在解压后的根目录执行下列命令。把 YOUR_NAME 替换为你的 GitHub 用户名。第一次发布需要完成个人账号授权。

```bash
git init
git branch -M main
git add .
git status --short
git diff --cached --stat
git commit -m "Release OmicsPilot 1.0.0"
git remote add origin https://github.com/YOUR_NAME/OmicsPilot.git
git push -u origin main
```

4. 确认仓库根目录直接显示 app.py，并确认隐藏目录 .github/workflows、.streamlit 已上传。若不使用命令行，可用 GitHub Desktop 添加本地仓库并发布。仅将 ZIP 上传为附件不会触发源码测试。
5. 在 Actions 检查 Python 网页、Compose 和 R 语法任务。手动运行工作流可以额外构建 full 并调用 GSVA 测试。大型 R 构建可能受运行器磁盘配额限制。完成验证后在 Releases 创建 v1.0.0。
6. GitHub 存放源码。提供可运行网页时可在自己的服务器部署，或使用 [Streamlit Community Cloud](https://share.streamlit.io/) 连接该仓库，选择 main、app.py 与 Python 3.12。Community Cloud 通过 packages.txt 安装 R、limma 和 GSVA。Streamlit Secrets 顶层设置 `OMICS_DEMO_ONLY = "0"` 开放上传，设置为 "1" 限制为模拟研究。环境变量设为 1 时始终禁用上传。仅允许已授权、脱敏且适合公共服务器的数据。需要 ropls 的用户请使用 full 镜像。

### 运行边界

此版本无用户账户、队列、访问审计、长期加密存储或计算配额。勿直接暴露允许上传的服务端口。公开服务推荐仅演示模式，并加反向代理限流、并发上限和资源限制。真实研究应在受控主机使用，遵守数据授权与伦理要求。上传到网页的文件会到达服务器，项目 ZIP 含原始输入与日志。不要向公共仓库提交分析结果。

## E. 续跑与验收

同一会话保持输入和参数不变，再点击运行，会核对每个步骤签名与输出哈希。若某个步骤中断，仍完整的步骤可复用。改动参数会切换到新的工作目录。网页关闭前下载项目 ZIP，跨会话保留。不要在服务端解压来自陌生人的项目。

将自己导出的项目解压至可信目录，例如 work。保持脚本与依赖版本一致，在项目源码根目录以已配置的 Python 执行：

```bash
python engine/workflow.py resume work/plan.json --out work/checkpoints --offline
python -m unittest discover -s tests -v
```

命令行恢复针对已经生成输入的引擎步骤，保留原路径布局。修改原始输入、阈值或需重新生成筛选表和报告时请从网页重新分析。没有跨会话 ZIP 导入按钮。Web 进程不在运行时安装依赖，不执行上传的脚本或计划。CLI 安装功能仅用于可信的本地项目。

**本次验证范围**　Python 3.12.16 本机环境已测模拟连续矩阵、原始计数、空交集、恢复、Streamlit 页面及健康检查。当前开发环境缺少 Rscript 和 Docker，尚未实测 R 包安装、镜像构建、真实外网下载和托管部署。发布前请完成相应验收。
