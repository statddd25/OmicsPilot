"""OmicsPilot 1.0 — local-first Streamlit research workspace."""

import hashlib
import io
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path

import altair as alt
import pandas as pd
import streamlit as st
from streamlit.errors import StreamlitSecretNotFoundError
from sklearn.metrics import roc_curve
from sklearn.calibration import calibration_curve
from pipeline import (
    BASE,
    EX,
    RUNNER,
    archive,
    defaults,
    example,
    execute,
    read,
    normalize,
)
from visuals import heatmap, pca, volcano, preview, paper

st.set_page_config(page_title="OmicsPilot · 多组学工作台", layout="wide")
st.markdown(
    """<style>

.block-container{max-width:1250px;padding-top:4.3rem;padding-bottom:5rem}
[data-testid=stSidebar]{border-right:1px solid #e1e4e8}
[data-testid=stSidebar] [role=radiogroup]{gap:3px}
[data-testid=stSidebar] [role=radiogroup] label{padding:8px 12px;border-left:3px solid transparent;width:100%;margin:0}
[data-testid=stSidebar] [role=radiogroup] label>div:first-child{display:none}
[data-testid=stSidebar] [role=radiogroup] label:has(input:checked){background:#e5ebf1;border-color:#315679;color:#213d58;font-weight:600}
[data-testid=stMetric]{border-top:1px solid #cbd2d9;padding:12px 0 7px;font-variant-numeric:tabular-nums}
[data-testid=stMetricValue]{font:normal 34px Georgia,serif;color:#1c3045}
.brand{font:600 29px Georgia,serif;letter-spacing:-1px;color:#182f44;border-top:3px solid #243d56;padding:13px 0 20px}
.brand small{font:400 12px Arial;color:#66717c;letter-spacing:0;margin-left:9px}
.mast{font-size:27px;line-height:1.5;font-weight:600;letter-spacing:.02em;border-bottom:2px solid #293e51;padding-bottom:14px}
.cohort{display:flex;align-items:baseline;gap:22px;flex-wrap:wrap;font-size:14px;color:#48586a;padding:3px 0}
.cohort b{color:#1e3447;font-weight:600}
.cohort span{font-variant-numeric:tabular-nums}
.section{font-weight:600;font-size:17px;padding:10px 0 2px}
.fig{color:#172d43;font-size:15px;font-weight:600;padding-top:8px}
.fig b{font:700 17px Georgia,serif;margin-right:10px;color:#466681}
[data-testid=stMain] [data-baseweb=select]>div,[data-testid=stMain] [data-testid=stNumberInputContainer]{background:white;border:1px solid #cbd2db}
[data-testid=stMain] [data-testid=stBaseButton-primary]{padding:8px 25px}
[data-testid=stMain] h3{font-size:20px}
@media(max-width:650px){.mast{font-size:22px}.cohort{gap:9px 14px}}
</style>""",
    unsafe_allow_html=True,
)
if "temp" not in st.session_state:
    st.session_state.temp = tempfile.TemporaryDirectory(prefix="omics-")
root = Path(st.session_state.temp.name)
demo_only = os.getenv("OMICS_DEMO_ONLY", "0") == "1"
try:
    demo_only = demo_only or str(st.secrets.get("OMICS_DEMO_ONLY", "0")) == "1"
except StreamlitSecretNotFoundError:
    pass
r_available = bool(shutil.which("Rscript"))


@st.cache_data(ttl=180)
def installed_r_packages():
    try:
        probe = subprocess.run(
            ["Rscript", "--vanilla", str(BASE / "engine/install.R"), "check"],
            timeout=20,
            capture_output=True,
            text=True,
            check=True,
        )
        return {
            a[0]
            for line in probe.stdout.splitlines()[1:]
            if len(a := line.split()) == 2 and a[1] != "missing"
        }
    except (OSError, subprocess.SubprocessError):
        return set()


packages = installed_r_packages() if r_available else set()
with st.sidebar:
    st.markdown(
        '<div class="brand">OmicsPilot<small>v1.0</small></div>',
        unsafe_allow_html=True,
    )
    page = st.radio(
        "工作区", ["联合分析", "公共数据", "环境与帮助"], label_visibility="collapsed"
    )
    st.divider()
    st.caption("计算环境")
    st.write("Python 与 R" if r_available else "Python")
    st.caption("演示模式 · 禁止上传" if demo_only else "研究用途 · 仅限脱敏数据")
    if st.button("清空当前会话", width="stretch"):
        st.session_state.temp.cleanup()
        st.session_state.clear()
        st.rerun()
    st.caption("刷新前请下载结果。")
    st.markdown(
        "[GitHub 源码](https://github.com/statddd25/OmicsPilot)　·　[分析方法](https://github.com/statddd25/OmicsPilot/blob/main/METHODS.md)"
    )


def zipfiles(files):
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
        for f in files:
            z.write(f, f.name)
    return buf.getvalue()


if page == "环境与帮助":
    st.title("环境与帮助")
    st.write(
        "先用脱敏或模拟数据测试。每组至少 5 名独立受试者。请在上传前排除空白、QC、重复测量和独立验证集。"
    )
    st.markdown("""**文件约定**\n
- 表达与代谢矩阵均为特征行、样本列，首列是唯一 ID。支持 UTF-8 CSV、TSV。缺失写空白、NA 或 NaN。
- 样本表首列 sample_id，group 为 0 对照、1 病例，可加 batch 和 subject_id。除 batch 外的协变量不会自动纳入模型。
- 关系表含 gene_id、metabolite_id、source、relation。上传前筛选证据、统一物种及 ID。两个独立队列只按知识关系取交集。
- 本地 GMT 每行依次为集合名、说明、基因 ID，制表符分隔。GO、KEGG 和免疫标记集应分开运行。""")
    st.download_button("下载全部示例", zipfiles(EX.glob("*.*")), "templates.zip")
    if st.button("检测环境与依赖"):
        with st.spinner("正在实际导入依赖…"):
            p = subprocess.run(
                [sys.executable, str(RUNNER), "check", "--out", str(root / "health")],
                capture_output=True,
                text=True,
                timeout=180,
            )
            if p.returncode:
                st.error(p.stderr[-900:])
            else:
                st.json(json.loads((root / "health/environment.json").read_text()))
    st.caption("检查器列出部分可选工具。网页只运行预装模块。安装及续跑见 DEPLOY.md。")
    st.stop()

if page == "公共数据":
    st.title("公共数据入口")
    st.write(
        "按疾病、物种与样本来源检索。先核对分组、平台和处理尺度，再整理成上传模板。"
    )
    for name, url in [
        ("NCBI GEO", "https://www.ncbi.nlm.nih.gov/gds/"),
        ("MetaboLights", "https://www.ebi.ac.uk/metabolights/"),
        ("Metabolomics Workbench", "https://www.metabolomicsworkbench.org/"),
    ]:
        st.link_button(name, url)
    st.subheader("下载 GEO 系列矩阵")
    st.caption(
        "仅在本地启用联网下载并安装 R / GEOquery 后可用。各平台分别导出，需自行核定分组。"
    )
    gse = st.text_input("GSE 编号", placeholder="GSE12345").strip().upper()
    if st.button(
        "获取数据",
        disabled=demo_only or not r_available or os.getenv("OMICS_ENABLE_GEO") != "1",
    ):
        if not re.fullmatch("GSE[0-9]{1,9}", gse):
            st.error("请输入有效的 GSE 编号")
        else:
            with (
                tempfile.TemporaryDirectory(dir=root) as directory,
                st.spinner("正在读取 GEO…"),
            ):
                try:
                    p = subprocess.run(
                        [
                            "Rscript",
                            "--vanilla",
                            str(BASE / "engine/specialist.R"),
                            "geo",
                            gse,
                        ],
                        cwd=directory,
                        capture_output=True,
                        text=True,
                        timeout=600,
                    )
                    files = list(Path(directory).glob("*.tsv"))
                    if p.returncode or not files:
                        st.error(p.stderr[-700:] or "无可用矩阵")
                    else:
                        st.download_button(
                            "下载矩阵与样本表", zipfiles(files), gse + ".zip"
                        )
                except subprocess.TimeoutExpired:
                    st.error("下载超时，请检查网络与文件大小")
    st.stop()

st.markdown(
    '<div class="mast">转录组与代谢组联合分析</div>',
    unsafe_allow_html=True,
)
opt = defaults()
source = (
    "模拟研究"
    if demo_only
    else st.radio(
        "数据来源",
        ["模拟研究"] if demo_only else ["模拟研究", "上传数据"],
        horizontal=True,
    )
)
opt["demo"] = source == "模拟研究"
blobs = {}
if opt["demo"]:
    blobs = example()
    st.markdown(
        '<div class="cohort"><b>模拟队列</b><span>对照 40 人　病例 40 人</span><span>200 个基因</span><span>40 个代谢物</span></div>',
        unsafe_allow_html=True,
    )
    with st.expander("查看示例数据与模板"):
        st.dataframe(read(EX / "G.tsv").iloc[:6, :8], hide_index=True)
        st.download_button("下载示例 ZIP", zipfiles(EX.glob("*.*")), "templates.zip")
else:
    st.caption(
        "每个文件最大 20 MiB。仅在可信部署中上传已脱敏的数据。输入将发送到运行本应用的服务器。"
    )
    st.warning(
        "请勿上传姓名、病历号、可识别个体或受限数据。下载的项目包包含输入和日志，完成后请清空当前会话。"
    )
    st.download_button("下载示例 ZIP", zipfiles(EX.glob("*.*")), "templates.zip")
    if not st.checkbox("我确认数据已脱敏，并有权在此服务器处理"):
        st.stop()
    left, right = st.columns(2)
    labels = {
        "samples": "样本表 · 必填",
        "G": "转录组矩阵",
        "M": "代谢物矩阵",
        "msamples": "代谢组独立样本表 · 可选",
        "edges": "代谢物关联基因证据表",
        "sets": "基因集 · GMT",
    }
    for i, (k, label) in enumerate(labels.items()):
        f = [left, right][i % 2].file_uploader(
            label,
            type=["gmt"] if k == "sets" else ["tsv", "csv", "txt"],
            key="file_" + k,
        )
        if f:
            try:
                blobs[k] = normalize(f.getvalue(), f.name)
            except Exception as e:
                st.error(label + " · " + str(e))
                st.stop()
    st.caption(
        "至少上传一个组学矩阵。首列为特征 ID，列名对应样本表 sample_id。两组学样本不一致时请填两张样本表。"
    )
    st.download_button("下载输入模板", zipfiles(EX.glob("*.*")), "templates.zip")

st.markdown('<div class="section">分析设置</div>', unsafe_allow_html=True)
c1, c2, c3 = st.columns([2, 1, 1])
opt["counts"] = (
    c1.selectbox(
        "转录组数据尺度",
        ["已标准化 log2 表达", "原始整数计数"],
        disabled="G" not in blobs,
    )
    == "原始整数计数"
    and "G" in blobs
)
if opt["counts"] and opt["demo"]:
    blobs["G"] = (EX / "counts.tsv").read_bytes()
opt["fdr"] = c2.selectbox("BH-FDR 小于", [0.01, 0.05, 0.1], index=1)
opt["fc"] = c3.number_input("最低 |log2FC|", 0.0, 20.0, 0.0, 0.25)
with st.expander("模型、富集与评分选项", expanded=not opt["demo"]):
    left, right = st.columns(2)
    opt["raw"] = (
        left.checkbox(
            "代谢物为正值丰度，执行 log2", disabled=opt["demo"] or "M" not in blobs
        )
        and not opt["demo"]
    )
    left.caption("未勾选时须提供已标准化的 log2 代谢物数据。")
    opt["ml"] = left.checkbox("逻辑回归与折外预测 · 仅连续矩阵", True)
    continuous = "M" in blobs or ("G" in blobs and not opt["counts"])
    opt["limma"] = (
        left.checkbox(
            "R · limma 差异分析",
            disabled="limma" not in packages or not continuous,
            help="适用于连续 log2 数据。差异筛选、交集和排序使用 limma，原始计数仍用 PyDESeq2。",
        )
        and continuous
        and "limma" in packages
    )
    opt["backend"] = left.selectbox(
        "富集与评分引擎", ["python", "auto", "r"] if r_available else ["python"]
    )
    if r_available:
        left.caption(
            "已安装的 R 包 · "
            + (
                "、".join(
                    sorted(
                        packages
                        & {
                            "GSVA",
                            "ropls",
                            "limma",
                            "clusterProfiler",
                            "fgsea",
                            "GEOquery",
                        }
                    )
                )
                or "未检出"
            )
        )
    if opt["backend"] == "r":
        left.caption(
            "缺少 fgsea 时采用 R 加权 GSEA（1000 次置换），缺少 clusterProfiler 时采用 R 超几何检验。两者均使用 BH 校正。"
        )
    valid = "sets" in blobs and "G" in blobs
    for k, label, ok in [
        ("gsea", "GSEA 排序富集", valid),
        ("ora", "交集基因过度代表分析", valid and "edges" in blobs and "M" in blobs),
        ("immune", "ssGSEA 相对评分", valid and not opt["counts"]),
    ]:
        opt[k] = (
            right.checkbox(label, value=bool(ok), disabled=not ok, key=k + str(ok))
            and ok
        )
    opt["opls"] = (
        right.checkbox(
            "OPLS-DA · 需要 R / ropls",
            disabled="ropls" not in packages or "M" not in blobs,
        )
        and "ropls" in packages
        and "M" in blobs
    )
    right.caption("一个 GMT 对应一次运行。上传真实数据时只勾选与该基因集匹配的模块。")
fingerprint = hashlib.sha256(json.dumps(opt, sort_keys=True).encode())
for k, v in sorted(blobs.items()):
    fingerprint.update(k.encode() + hashlib.sha256(v).digest())
key = fingerprint.hexdigest()
folder = root / key
run, hint = st.columns([1, 3], vertical_alignment="center")
hint.caption(
    "重复运行时复用已完成的步骤。模拟数据仅用于演示。"
    if opt["demo"]
    else "重复运行时复用已完成的步骤。"
)
if run.button("运行分析", type="primary"):
    st.session_state.pop("result", None)
    try:
        with st.status("正在分析，首次运行可能需要几分钟", expanded=True) as status:
            results = execute(
                folder, blobs, opt, lambda msg: st.write("正在处理  ·  " + msg)
            )
            st.session_state.result = (key, results)
            incomplete = any("未完成" in n for n in results[3])
            status.update(
                label="部分步骤失败，请展开运行记录" if incomplete else "分析完成",
                state="error" if incomplete else "complete",
                expanded=False,
            )
    except Exception as e:
        st.error("无法完成本次分析。" + str(e)[:700])
        st.stop()
if "result" not in st.session_state or st.session_state.result[0] != key:
    if opt["demo"]:
        st.markdown(
            '<div class="section" style="border-top:1px solid #cfd6dc;margin-top:10px;padding-top:20px">样本分布</div>',
            unsafe_allow_html=True,
        )
        groups = read(EX / "samples.tsv").set_index("sample_id").group
        for area, code, desc, unit in zip(
            st.columns(2, gap="large"),
            ["G", "M"],
            ["基因表达", "代谢物丰度"],
            ["原始计数" if opt["counts"] else "log₂ 表达量", "log₂ 相对丰度"],
        ):
            values = read(io.BytesIO(blobs[code])).iloc[0]
            area.markdown(
                f'<div class="fig">{desc}　{values.iloc[0]}</div>',
                unsafe_allow_html=True,
            )
            area.altair_chart(
                preview(values.iloc[1:], groups, unit), theme=None, width="stretch"
            )
        st.caption(
            "各取矩阵首项展示原始输入。每个点代表一名受试者，箱体为四分位区间，竖线为中位数。"
        )
    else:
        st.caption("参数更改后请重新运行。")
    st.stop()
summary, art, tables, notes = st.session_state.result[1]
if any("未完成" in n for n in notes):
    st.warning("存在失败步骤。下方只显示已完成的结果，请查看运行记录。")
with st.expander("运行记录与质控"):
    st.dataframe(pd.DataFrame(summary).T.astype(str))
    st.code("\n".join(notes), language=None)
if not tables:
    st.stop()
st.divider()
st.subheader("研究结果")
if opt["limma"]:
    st.caption("连续矩阵差异检验使用 R · limma。项目包中的 Python 差异结果仅供对照。")
ev = read(folder / "evidence.tsv") if "links" in art else None
nums = st.columns(3)
for i, (k, label) in enumerate([("G", "入选基因"), ("M", "入选代谢物")]):
    nums[i].metric(label, int(tables[k].selected.sum()) if k in tables else "—")
nums[2].metric("交集基因", ev.gene_id.nunique() if ev is not None else "—")
tabs = st.tabs(["差异与质控", "关联证据", "富集与评分", "模型验证", "报告下载"])
with tabs[0]:
    k = st.radio(
        "查看组学",
        list(tables),
        format_func=lambda v: dict(G="转录组", M="代谢组")[v],
        horizontal=True,
    )
    d = art[k]
    a = tables[k]
    l, r = st.columns(2)
    l.markdown('<div class="fig"><b>A</b>差异火山图</div>', unsafe_allow_html=True)
    if (d / "scores_before.tsv").exists():
        r.markdown('<div class="fig"><b>B</b>主成分分析</div>', unsafe_allow_html=True)
        adjusted = st.session_state.get("pca" + k, False)
    if not a.empty:
        l.altair_chart(volcano(a, opt["fdr"], opt["fc"]), theme=None, width="stretch")
    if len(a) > 4500:
        l.caption("图中显示 FDR 最小的 4500 项。表中包含全部有效检验。")
    if (d / "scores_before.tsv").exists():
        x = read(d / ("scores_adjusted.tsv" if adjusted else "scores_before.tsv"))
        x.columns = ["sample_id", "PC1", "PC2"]
        meta = read(folder / summary[k]["meta"])
        x = x.merge(meta[["sample_id", "group"]], on="sample_id")
        x["group"] = x.group.map({"0": "对照", "1": "病例"})
        x[["PC1", "PC2"]] = x[["PC1", "PC2"]].astype(float)
        vf = d / ("variance_adjusted.json" if adjusted else "variance_before.json")
        variance = json.loads(vf.read_text()) if vf.exists() else None
        r.altair_chart(pca(x.iloc[:4500], variance), theme=None, width="stretch")
        l.caption(f"虚线标记 FDR = {opt['fdr']} 的筛选阈值。")
        if "batch" in meta:
            r.checkbox("校正批次效应", key="pca" + k)
        if not a.empty:
            st.markdown(
                '<div class="fig"><b>C</b>差异特征热图</div>', unsafe_allow_html=True
            )
            z = read(d / "imputed.tsv")
            z = z.set_index(z.columns[0]).loc[
                a.id.head(15), meta.sort_values("group").sample_id.head(300)
            ]
            st.altair_chart(heatmap(z), theme=None, width="stretch")
            st.caption("按 FDR 排序，展示最多 300 个样本。仅用于探索。")
    else:
        r.info(
            "原始计数采用 PyDESeq2。完整结果包含未通过独立过滤的条目，见项目包 counts.tsv。"
        )
    st.dataframe(a, hide_index=True, width="stretch")
    st.download_button(
        "下载当前统计表", a.to_csv(sep="\t", index=False).encode(), k + "_screen.tsv"
    )
    if k == "M" and "opls" in art:
        st.dataframe(read(art["opls"] / "vip.tsv"))
with tabs[1]:
    if ev is None:
        st.info("需同时提供两种组学和已核实的关系表。")
    elif ev.empty:
        st.info("没有命中。请核对 ID 体系和证据覆盖，不建议为获得交集而降低阈值。")
    else:
        st.caption(
            "该表按差异代谢物与差异基因的已给定关系取交集，不代表个体相关或因果。"
        )
        st.dataframe(ev, hide_index=True, width="stretch")
        st.download_button(
            "下载证据表", (folder / "evidence.tsv").read_bytes(), "evidence.tsv"
        )
with tabs[2]:
    if not any(k in art for k in ("ora", "gsea", "immune")):
        st.info("请上传匹配的 GMT 并启用相应模块。无交集时自动跳过 ORA。")
    for k, file, label in [
        ("ora", "ora.tsv", "交集基因 ORA"),
        ("gsea", "gsea.tsv", "全基因 GSEA"),
        ("immune", "ssgsea.tsv", "ssGSEA 相对评分"),
    ]:
        if k in art:
            st.markdown("**" + label + "**")
            t = read(art[k] / file)
            st.dataframe(t, hide_index=True, width="stretch")
            if k == "immune":
                st.caption("相对分数不能作为细胞比例。实际含义取决于 GMT。")
                if len(t):
                    st.altair_chart(
                        heatmap(t.set_index(t.columns[0]).iloc[:15, :300]),
                        theme=None,
                        width="stretch",
                    )
            st.download_button("下载 " + label, (art[k] / file).read_bytes(), file)
with tabs[3]:
    fitted = [k for k in tables if (art[k] / "metrics.json").exists()]
    if not fitted:
        st.info("仅连续矩阵支持该基线模型。")
    for k in fitted:
        d = art[k]
        m = json.loads((d / "metrics.json").read_text())
        st.markdown(
            f"**{k} · 逻辑回归**　折外 AUC {m['auc']:.3f}　 Brier {m['brier']:.3f}"
        )
        o = read(d / "oof.tsv")
        y = o.group.astype(int)
        score = o.probability.astype(float)
        fpr, tpr, _ = roc_curve(y, score)
        obs, pred = calibration_curve(y, score, n_bins=5, strategy="quantile")
        for col, xv, yv, xlabel, ylabel in zip(
            st.columns(2),
            [fpr, pred],
            [tpr, obs],
            ["假阳性率", "平均预测概率"],
            ["真阳性率", "观察比例"],
        ):
            df = pd.DataFrame({"x": xv, "y": yv, "i": range(len(xv))})
            line = (
                alt.Chart(df)
                .mark_line(point=True, color="#41698b")
                .encode(
                    x=alt.X("x:Q", title=xlabel, scale=alt.Scale(domain=[0, 1])),
                    y=alt.Y("y:Q", title=ylabel, scale=alt.Scale(domain=[0, 1])),
                    order="i:Q",
                )
            )
            ref = (
                alt.Chart(pd.DataFrame({"x": [0, 1], "y": [0, 1]}))
                .mark_line(color="#A3B5B8", strokeDash=[5, 4])
                .encode(x="x:Q", y="y:Q")
            )
            col.altair_chart(
                paper((ref + line).properties(height=220)), theme=None, width="stretch"
            )
        st.dataframe(
            pd.crosstab(
                y.rename("真实"), (score >= 0.5).astype(int).rename("预测")
            ).reindex(index=[0, 1], columns=[0, 1], fill_value=0)
        )
        st.caption(
            "外 5 内 3 折，固定阈值 0.5。折内填补与缩放，使用全部输入特征，不校正模型批次。仅内部验证。"
        )
        phi = (
            read(d / "linear_shap_logit.tsv")
            .iloc[:, 1:]
            .astype(float)
            .abs()
            .mean()
            .nlargest(10)
        )
        st.bar_chart(
            phi.rename("平均绝对贡献 · log odds"), horizontal=True, color="#41698b"
        )
with tabs[4]:
    st.markdown((folder / "report.md").read_text(encoding="utf8"))
    st.download_button(
        "下载 Markdown 报告", (folder / "report.md").read_bytes(), "report.md"
    )
    st.download_button(
        "下载完整项目 ZIP",
        archive(folder, art),
        "OmicsPilot-project.zip",
        type="primary",
    )
    st.caption(
        "包含原始输入、日志、统计表、图形、运行计划和检查点。仅在受信任的环境中保存或恢复。"
    )
