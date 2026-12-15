"""Web-facing adapter. All paths, scripts and step types are selected by the server."""

import csv, io, json, os, subprocess, sys, zipfile
from pathlib import Path
import pandas as pd
import numpy as np

BASE = Path(__file__).resolve().parent
EX = BASE / "examples"
RUNNER = BASE / "engine/workflow.py"
FILES = ("samples", "G", "M", "edges", "sets", "counts", "msamples")


def normalize(blob, name):
    if len(blob) > 20 * 1024**2:
        raise ValueError("文件超过 20 MiB")
    text = blob.decode("utf-8-sig")
    if "\0" in text:
        raise ValueError("只接受 UTF-8 文本")
    if name.lower().endswith(".gmt"):
        lines = text.splitlines()
        if not lines or any(len(line.split("\t")) < 3 for line in lines):
            raise ValueError("GMT 至少需要名称、说明和基因 ID")
        return text.encode()
    reader = csv.reader(
        io.StringIO(text),
        delimiter="," if name.lower().endswith(".csv") else "\t",
        strict=True,
    )
    header = next(reader, [])
    if (
        not header
        or len(set(header)) != len(header)
        or any(not x.strip() for x in header)
    ):
        raise ValueError("请提供非空且唯一的列名，第一列也要命名")
    out = io.StringIO()
    if any(any(c in v for c in "\t\r\n") for v in header):
        raise ValueError("列名不能包含制表符或换行")
    out.write("\t".join(header) + "\n")
    for row in reader:
        if len(row) != len(header) or any(any(c in x for c in "\t\r\n") for x in row):
            raise ValueError("列数不一致或包含嵌入换行")
        out.write("\t".join(row) + "\n")
    return out.getvalue().encode()


def read(path):
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


def save(df, path):
    df.to_csv(path, sep="\t", index=False)


def prepare(root, blobs, opt):
    root.mkdir(parents=True, exist_ok=True)
    for key, data in blobs.items():
        if key not in FILES:
            raise ValueError("未知输入")
        (root / (key + (".gmt" if key == "sets" else ".tsv"))).write_bytes(data)
    if "samples" not in blobs or not ("G" in blobs or "M" in blobs):
        raise ValueError("需要样本表与至少一个组学矩阵")
    if "edges" in blobs:
        e = read(root / "edges.tsv")
        if (
            not {"gene_id", "metabolite_id", "relation", "source"} <= set(e)
            or e.empty
            or e.apply(lambda c: c.str.strip().eq("").any()).any()
        ):
            raise ValueError("请检查关系表的四列和空值")
    summary = {}
    for k in ["G", "M"]:
        if k not in blobs:
            continue
        meta = "msamples" if k == "M" and "msamples" in blobs else "samples"
        m = read(root / (meta + ".tsv"))
        if (
            m.columns[0] != "sample_id"
            or "group" not in m
            or set(m.group) != {"0", "1"}
            or m.group.value_counts().min() < 5
        ):
            raise ValueError("样本表首列 sample_id，group 取 0/1，每组至少 5 人")
        for col in ["sample_id", "subject_id"]:
            if col in m and (
                m[col].duplicated().any() or m[col].str.strip().eq("").any()
            ):
                raise ValueError("仅支持独立样本，ID 需唯一且非空")
        if "split" in m and m.split.nunique() > 1:
            raise ValueError("已有数据拆分，请仅上传开发集并移除 split 列")
        if "batch" in m:
            if m.batch.str.strip().eq("").any():
                raise ValueError("batch 缺失")
            design = np.c_[
                np.ones(len(m)),
                m.group.astype(int),
                pd.get_dummies(m.batch, drop_first=True, dtype=float),
            ]
            if np.linalg.matrix_rank(design) < design.shape[1]:
                raise ValueError("批次与组别完全混杂")
        a = read(root / (k + ".tsv"))
        if (
            a.empty
            or a.iloc[:, 0].duplicated().any()
            or a.iloc[:, 0].str.strip().eq("").any()
            or set(a.columns[1:]) != set(m.sample_id)
        ):
            raise ValueError(k + " 的特征 ID 或样本匹配有误")
        vals = (
            a.iloc[:, 1:]
            .replace({"": np.nan, "NA": np.nan, "NaN": np.nan})
            .astype(float)
        )
        if np.isinf(vals.to_numpy()).any():
            raise ValueError("不接受无穷值")
        if (
            k == "G"
            and opt["counts"]
            and (
                vals.isna().any().any()
                or (vals < 0).any().any()
                or (vals % 1 != 0).any().any()
            )
        ):
            raise ValueError("计数模式只接受非负整数，无缺失")
        if k == "M" and opt["raw"]:
            if (vals <= 0).any().any():
                raise ValueError("转换 log2 前请处理零值与负值")
            save(pd.concat([a.iloc[:, 0], np.log2(vals)], axis=1), root / "logM.tsv")
        summary[k] = dict(
            features=len(a),
            control=int((m.group == "0").sum()),
            case=int((m.group == "1").sum()),
            missing=int(vals.isna().sum().sum()),
            meta=meta + ".tsv",
        )
    (root / "settings.json").write_text(
        json.dumps(dict(options=opt, summary=summary), indent=2)
    )
    return summary


def execute(root, blobs, opt, notify=lambda msg: None):
    summary = prepare(root, blobs, opt)
    out = root / "checkpoints"
    artifacts = {}
    notes = []
    tasks = []

    def phase(steps):
        if not steps:
            return
        tasks.extend(steps)
        plan = root / f"phase{len(tasks)}.json"
        plan.write_text(json.dumps(steps, indent=2))
        notify(" · ".join(s["id"] for s in steps))
        p = subprocess.run(
            [
                sys.executable,
                str(RUNNER),
                "resume",
                str(plan),
                "--offline",
                "--out",
                str(out),
            ],
            capture_output=True,
            text=True,
            timeout=2400,
            env={**os.environ, "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1"},
        )
        notes.append(p.stdout)
        for step in steps:
            key = step["id"]
            state = out / (key + ".json")
            if not state.exists() or (out / (key + ".last-failure.json")).exists():
                continue
            rec = json.loads(state.read_text())
            folder = out / rec.get("dir", "")
            if rec["status"] == "complete":
                artifacts[key] = folder / (
                    "results" if step["mode"] in ("baseline", "explore") else ""
                )
            elif (folder / "run.log").exists():
                notes.append((folder / "run.log").read_text(errors="replace")[-800:])
        if p.returncode:
            notes.append(p.stderr[-1000:])
            if not all(s["id"] in artifacts for s in steps):
                notes.append("部分任务未完成，请查阅运行日志。")
        (root / "run.txt").write_text("\n".join(notes), encoding="utf8")

    def task(key, mode, inputs, engine="python"):
        return dict(id=key, mode=mode, inputs=inputs, engine=engine)

    iscount = opt["counts"]
    phase(
        [
            task(
                k,
                "counts"
                if k == "G" and iscount
                else ("baseline" if opt["ml"] else "explore"),
                ["logM.tsv" if k == "M" and opt["raw"] else k + ".tsv", v["meta"]],
            )
            for k, v in summary.items()
        ]
    )
    continuous = [k for k in summary if k in artifacts and not (iscount and k == "G")]
    use_limma = opt.get("limma", False)
    if use_limma:
        phase(
            [
                task(
                    "limma" + k,
                    "limma",
                    [
                        str((artifacts[k] / "imputed.tsv").relative_to(root)),
                        summary[k]["meta"],
                    ],
                    "r",
                )
                for k in continuous
            ]
        )
    tables = {}
    for k in summary:
        if k not in artifacts:
            continue
        source = "limma" + k if use_limma and k in continuous else k
        if source not in artifacts:
            continue
        d = artifacts[source]
        if k == "G" and iscount:
            a = read(d / "counts.tsv").rename(
                columns={"log2FoldChange": "log2FC", "pvalue": "p", "padj": "FDR"}
            )
        else:
            a = read(d / "differential.tsv")
        a = a.rename(columns={a.columns[0]: "id"})
        for col in ("log2FC", "p", "FDR", "stat"):
            a[col] = pd.to_numeric(a[col], errors="coerce")
        a = a.dropna(subset=["FDR", "log2FC"]).sort_values("FDR")
        a["selected"] = (a.FDR < opt["fdr"]) & (a.log2FC.abs() >= opt["fc"])
        tables[k] = a
        save(a, root / (k + "_screen.tsv"))
    backend = opt["backend"]
    enrich = []
    if {"G", "M"} <= tables.keys() and "edges" in blobs:
        g, m = tables["G"], tables["M"]
        e = read(root / "edges.tsv")
        edges = e[e.metabolite_id.isin(m.loc[m.selected, "id"])]
        save(edges, root / "filtered.tsv")
        save(
            g.loc[g.selected, ["id"]].rename(columns={"id": "gene_id"}),
            root / "deg.tsv",
        )
        phase([task("links", "intersect", ["deg.tsv", "filtered.tsv"])])
        if "links" in artifacts:
            hits = read(artifacts["links"] / "hits.tsv")
            h = hits.merge(g.rename(columns={"id": "gene_id"}), on="gene_id").merge(
                m.rename(columns={"id": "metabolite_id"}),
                on="metabolite_id",
                suffixes=("_G", "_M"),
            )
            save(h, root / "evidence.tsv")
            bg = set(g.id) & set(edges.gene_id)
            if len(hits) and "sets" in blobs and opt["ora"]:
                for label, values in [("genes", set(hits.gene_id)), ("bg", bg)]:
                    (root / (label + ".txt")).write_text(
                        "\n".join(sorted(values)) + "\n", encoding="utf8"
                    )
                enrich.append(
                    task("ora", "ora", ["genes.txt", "sets.gmt", "bg.txt"], backend)
                )
    if "G" in tables and "sets" in blobs:
        if opt["gsea"]:
            ranks = tables["G"].copy()
            ranks["stat"] = pd.to_numeric(ranks["stat"], errors="coerce")
            save(ranks[[ranks.columns[0], "stat"]].dropna(), root / "rank.tsv")
            enrich.append(task("gsea", "gsea", ["rank.tsv", "sets.gmt"], backend))
        if opt["immune"] and not iscount:
            enrich.append(
                task(
                    "immune", "immune", ["@G/results/imputed.tsv", "sets.gmt"], backend
                )
            )
    if opt["opls"] and "M" in tables:
        enrich.append(
            task("opls", "opls", ["@M/results/imputed.tsv", summary["M"]["meta"]], "r")
        )
    # Resolve references to the current verified outputs before each standalone phase.
    if enrich:
        for s in enrich:
            for i, v in enumerate(s["inputs"]):
                if v.startswith("@"):
                    s["inputs"][i] = str(
                        (artifacts[v[1]] / "imputed.tsv").relative_to(root)
                    )
        phase(enrich)
    if "links" in artifacts and opt["ora"] and "sets" in blobs and not len(hits):
        notes.append("交集为空，跳过 ORA。")
    (root / "plan.json").write_text(json.dumps(tasks, indent=2))
    report = [
        "# OmicsPilot 1.0",
        "模拟数据，仅供演示。" if opt["demo"] else "用户上传数据，仅供研究。",
        f"病例 1 对照 0；BH-FDR < {opt['fdr']}，|log2FC| ≥ {opt['fc']}。",
    ]
    for k, a in tables.items():
        v = summary[k]
        report.append(
            f"## {k} · 对照 {v['control']}，病例 {v['case']}，原始特征 {v['features']}，缺失单元 {v['missing']}"
        )
        report.append(
            (
                "PyDESeq2 原始计数。"
                if k == "G" and iscount
                else ("limma 经验贝叶斯 · " if use_limma else "Python · ")
                + "log2 线性模型，按可用批次调整。任一组缺失超过 20% 即过滤，按特征中位数填补。"
            )
            + f"有效检验 {len(a)}，入选 {int(a.selected.sum())}。"
        )
        if (artifacts[k] / "metrics.json").exists():
            metrics = json.loads((artifacts[k] / "metrics.json").read_text())
            report.append(
                f"逻辑回归嵌套交叉验证，折外 AUC {metrics['auc']:.3f}，Brier {metrics['brier']:.3f}。无外部验证。"
            )
    if "links" in artifacts:
        report.append(
            f"证据关系 {len(h)} 条，交集基因 {h.gene_id.nunique()} 个。仅为关联。"
        )
    for s in tasks:
        key = s["id"]
        if key in artifacts:
            versions = json.loads((out / (key + ".json")).read_text())["signature"][
                "versions"
            ]
            report.append(f"- {key} 完成 · {json.dumps(versions)}")
        else:
            report.append("- " + key + " 失败，请查看日志。")
    report.extend(
        [
            "启用 limma 时，G/M 目录的 Python 差异表及单特征图仅作对照。原始引擎 significant.tsv、单特征 PDF 固定 FDR < 0.05。自选阈值请以 *_screen.tsv 为准。",
            "ssGSEA 是相对评分，富集不表示激活，OPLS-DA 仅作探索。",
        ]
    )
    (root / "report.md").write_text("\n\n".join(report), encoding="utf8")
    return summary, artifacts, tables, notes


def archive(root, artifacts):
    stream = io.BytesIO()
    with zipfile.ZipFile(stream, "w", zipfile.ZIP_DEFLATED) as z:
        for p in root.iterdir():
            if p.is_file():
                z.write(p, p.name)
        for key, d in artifacts.items():
            state = root / "checkpoints" / (key + ".json")
            z.write(state, state.relative_to(root).as_posix())
            folder = state.parent / json.loads(state.read_text())["dir"]
            for p in folder.rglob("*"):
                if p.is_file():
                    z.write(p, p.relative_to(root).as_posix())
    return stream.getvalue()


def example():
    return {
        p.stem: p.read_bytes()
        for p in EX.iterdir()
        if p.suffix in (".tsv", ".gmt") and p.stem != "counts"
    }


def defaults():
    return dict(
        counts=False,
        ml=True,
        raw=False,
        fdr=0.05,
        fc=0.0,
        backend="python",
        gsea=True,
        ora=True,
        immune=True,
        opls=False,
        demo=True,
    )
