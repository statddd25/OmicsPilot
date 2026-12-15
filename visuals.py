"""Interactive plot specifications, with no remote chart data."""

import altair as alt
import numpy as np

PALETTE = ["#087F77", "#E17340"]


def point(data, x, y, hue, domain, colors, tips):
    return (
        alt.Chart(data)
        .mark_circle(size=53, opacity=0.78)
        .encode(
            x=alt.X(x + ":Q", scale=alt.Scale(zero=False)),
            y=alt.Y(y + ":Q", scale=alt.Scale(zero=False)),
            color=alt.Color(
                hue + ":N",
                scale=alt.Scale(domain=domain, range=colors),
                legend=alt.Legend(title=None, orient="bottom"),
            ),
            tooltip=tips,
        )
        .properties(height=300)
        .interactive()
    )


def volcano(a):
    d = a.head(4500).copy()
    d["−log10 FDR"] = -np.log10(d.FDR.clip(lower=1e-300))
    d["direction"] = np.where(d.selected, np.where(d.log2FC > 0, "上调", "下调"), "未入选")
    return point(
        d,
        "log2FC",
        "−log10 FDR",
        "direction",
        ["下调", "未入选", "上调"],
        ["#177DAB", "#B6C7D0", "#DB6447"],
        ["id", "log2FC", "FDR", "direction"],
    )


def pca(x):
    return point(
        x, "PC1", "PC2", "group", ["对照", "病例"], PALETTE, ["sample_id", "group", "PC1", "PC2"]
    )


def heatmap(x):
    x = x.astype(float)
    x = x.sub(x.mean(axis=1), axis=0).div(x.std(axis=1).replace(0, np.nan), axis=0)
    data = x.rename_axis("feature").rename_axis("sample", axis=1).stack().rename("z").reset_index()
    return (
        alt.Chart(data)
        .mark_rect()
        .encode(
            x=alt.X(
                "sample:N",
                sort=list(x.columns),
                title="样本 · 按组排列",
                axis=alt.Axis(labels=False, ticks=False),
            ),
            y=alt.Y("feature:N", sort=list(x.index), title=None),
            color=alt.Color(
                "z:Q",
                scale=alt.Scale(
                    domain=[-2, 0, 2], range=["#167AA1", "#F3F5F2", "#D96241"], clamp=True
                ),
            ),
            tooltip=["feature", "sample", "z"],
        )
        .properties(height=max(100, len(x) * 21))
    )
