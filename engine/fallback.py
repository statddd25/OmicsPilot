"""Local TSV/GMT only. Run through workflow.py."""

import csv, sys
from pathlib import Path
import numpy as np
import pandas as pd


def read(f):
    with open(f, encoding="utf-8-sig") as h:
        cols = next(csv.reader(h, delimiter="\t"))
    if len(set(cols)) != len(cols) or not all(v.strip() for v in cols):
        raise ValueError("duplicate/blank header")
    a = pd.read_csv(f, sep="\t", dtype=str, keep_default_na=False)
    if a.empty or a.iloc[:, 0].duplicated().any() or a.iloc[:, 0].str.strip().eq("").any():
        raise ValueError("empty or invalid IDs")
    return a.set_index(cols[0])


def ids(f):
    return set(filter(None, map(str.strip, Path(f).read_text(encoding="utf-8-sig").splitlines())))


mode, first, second, *extra = sys.argv[1:]
if mode != "ora":
    x = read(first).astype(float)
    if not np.isfinite(x).all().all():
        raise ValueError("missing/nonfinite matrix")
if mode == "counts":
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats

    m = read(second)
    if set(m.index) != set(x.columns) or (x < 0).any().any() or (x % 1 != 0).any().any():
        raise ValueError("need matched nonnegative integer counts")
    m = m.loc[x.columns]
    if (
        set(m.group) != {"0", "1"}
        or m.group.value_counts().min() < 3
        or ("subject_id" in m and (m.subject_id.duplicated().any() or m.subject_id.eq("").any()))
    ):
        raise ValueError("need independent samples, >=3 per group")
    batch = "batch" in m and m.batch.nunique() > 1
    if batch and m.batch.eq("").any():
        raise ValueError("missing batch")
    d = DeseqDataSet(
        counts=x.T.astype(int), metadata=m, design="~batch+group" if batch else "~group", n_cpus=1
    )
    if np.linalg.matrix_rank(d.obsm["design_matrix"]) < d.obsm["design_matrix"].shape[1]:
        raise ValueError("confounded")
    d.deseq2()
    s = DeseqStats(d, contrast=["group", "1", "0"], n_cpus=1)
    s.summary()
    s.results_df.to_csv("counts.tsv", sep="\t")
    sys.exit()
sets = {}
for line in Path(second).read_text(encoding="utf-8-sig").splitlines():
    term, _, *genes = line.split("\t")
    if not term or term in sets or not any(genes):
        raise ValueError("bad GMT")
    sets[term] = sorted(set(genes) - {""})
if not sets:
    raise ValueError("empty GMT")
if mode == "ora":
    from scipy.stats import hypergeom, false_discovery_control

    query, bg = ids(first), ids(extra[0])
    if not query or not query <= bg:
        raise ValueError("check background")
    bg = bg.intersection(set().union(*sets.values()))
    hits = query & bg
    if not hits:
        raise ValueError("no annotated overlap")
    rows = []
    for term, genes in sets.items():
        g = bg.intersection(genes)
        if 10 <= len(g) <= 500:
            h = g & hits
            rows.append(
                [
                    term,
                    len(bg),
                    len(hits),
                    len(g),
                    len(h),
                    ",".join(sorted(h)),
                    hypergeom.sf(len(h) - 1, len(bg), len(g), len(hits)),
                ]
            )
    if not rows:
        raise ValueError("no eligible terms")
    a = pd.DataFrame(rows, columns="term background mapped_query size k genes p".split())
    a["FDR"] = false_discovery_control(a.p)
    a.sort_values("p").to_csv("ora.tsv", sep="\t", index=False)
else:
    import gseapy as gp

    options = dict(gene_sets=sets, threads=1, seed=42, outdir=None, max_size=500)
    if mode == "gsea":
        if x.shape[1] != 1 or not x.min().iloc[0] < 0 < x.max().iloc[0]:
            raise ValueError("signed ranking required")
        a = gp.prerank(
            rnk=x.iloc[:, 0].sort_values(ascending=False),
            min_size=10,
            permutation_num=1000,
            **options,
        )
        a.res2d.to_csv("gsea.tsv", sep="\t", index=False)
    elif mode == "immune":
        pd.DataFrame(
            [(k, len(set(v) & set(x.index)), len(v)) for k, v in sets.items()],
            columns=["term", "mapped", "total"],
        ).to_csv("coverage.tsv", sep="\t", index=False)
        a = gp.ssgsea(data=x, min_size=5, **options)
        a.res2d.pivot(index="Term", columns="Name", values="NES").to_csv("ssgsea.tsv", sep="\t")
