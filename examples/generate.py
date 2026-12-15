"""Synthetic matched cohorts only. No real identifiers or annotations."""

from pathlib import Path
import numpy as np
import pandas as pd

out = Path(__file__).resolve().parent
rng = np.random.default_rng(42)
y = np.repeat([0, 1], 40)
b = np.tile([0, 1], 40)
ids = [f"S{i:03}" for i in range(80)]
pd.DataFrame(dict(sample_id=ids, group=y, batch=b)).to_csv(
    out / "samples.tsv", sep="\t", index=False
)
for prefix, n, signal in [("G", 200, 20), ("M", 40, 8)]:
    x = rng.normal(7, 1, (80, n)) + 0.35 * b[:, None]
    x[:, :signal] += y[:, None] * np.where(np.arange(signal) % 3 == 0, -1.1, 1.15)
    frame = pd.DataFrame(x.T, index=[f"{prefix}{i + 1}" for i in range(n)], columns=ids)
    frame.to_csv(out / f"{prefix}.tsv", sep="\t", index_label="feature", float_format="%.5f")
    if prefix == "G":
        counts = rng.poisson(2**x.T)
        pd.DataFrame(counts, index=frame.index, columns=ids).to_csv(
            out / "counts.tsv", sep="\t", index_label="feature"
        )
with (out / "edges.tsv").open("w") as f:
    print("gene_id", "metabolite_id", "source", "relation", sep="\t", file=f)
    for i in range(200):
        print("G" + str(i + 1), "M" + str(i // 5 + 1), "synthetic", "mock", sep="\t", file=f)
with (out / "sets.gmt").open("w") as f:
    for i in range(10):
        print(
            f"Demo_{i + 1:02}",
            "mock",
            *[f"G{j + 1}" for j in range(i * 20, i * 20 + 20)],
            sep="\t",
            file=f,
        )
