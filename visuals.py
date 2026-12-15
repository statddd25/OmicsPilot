"""Shared typography, scales and marks for the interactive figures."""

import altair as alt
import numpy as np
import pandas as pd

BLUE, RED, GREY = "#41698b", "#a74846", "#bdc3c9"
GROUPS = ["对照", "病例"]
PALETTE = [BLUE, RED]


def paper(chart):
    return (
        chart.configure_view(stroke=None)
        .configure_axis(
            domainColor="#939ca6",
            tickSize=4,
            tickColor="#939ca6",
            gridColor="#e9ebed",
            gridWidth=0.6,
            labelColor="#47515c",
            labelFontSize=11,
            titleFontSize=12,
            titleFontWeight=500,
            titlePadding=9,
            titleColor="#263444",
            labelPadding=5,
        )
        .configure_axisX(grid=False)
        .configure_legend(labelFontSize=12, labelColor="#384551", symbolSize=74, offset=12)
        .configure(background="white", font="Arial, sans-serif")
    )


def preview(values, meta, title):
    raw = pd.DataFrame({"sample": values.index, "value": values.values.astype(float)})
    raw["group"] = raw["sample"].map(meta).map({"0": "对照", "1": "病例"})
    raw["jitter"] = np.random.default_rng(13).uniform(-0.19, 0.19, len(raw))
    source = alt.Chart(raw).encode(
        y=alt.Y(
            "group:N",
            title=None,
            sort=GROUPS,
            axis=alt.Axis(domain=False, ticks=False, grid=False),
        ),
        x=alt.X(
            "value:Q",
            title=title,
            scale=alt.Scale(zero=False),
            axis=alt.Axis(tickCount=5),
        ),
        color=alt.Color("group:N", scale=alt.Scale(domain=GROUPS, range=PALETTE), legend=None),
    )
    pts = source.mark_circle(size=26, opacity=0.65).encode(
        yOffset=alt.YOffset("jitter:Q", scale=alt.Scale(domain=[-0.5, 0.5])),
        tooltip=["sample", "group", alt.Tooltip("value:Q", format=".3f")],
    )
    boxes = source.mark_boxplot(
        size=23,
        outliers=False,
        box={"fillOpacity": 0.10, "strokeWidth": 1.2},
        median={"color": "#17273a", "strokeWidth": 2},
        ticks=True,
    )
    return paper((boxes + pts).properties(height=132))


def volcano(a, fdr=0.05, fc=0):
    d = a.head(4500).copy()
    d["score"] = -np.log10(d.FDR.clip(lower=1e-300))
    d["direction"] = np.where(d.selected, np.where(d.log2FC > 0, "上调", "下调"), "未入选")
    pts = (
        alt.Chart(d)
        .mark_circle(opacity=0.85, size=39, stroke="white", strokeWidth=0.35)
        .encode(
            x=alt.X("log2FC:Q", title="log₂ fold change", axis=alt.Axis(tickCount=6)),
            y=alt.Y("score:Q", title="−log₁₀ FDR"),
            color=alt.Color(
                "direction:N",
                scale=alt.Scale(domain=["下调", "未入选", "上调"], range=[BLUE, GREY, RED]),
                legend=alt.Legend(title=None, orient="bottom"),
            ),
            tooltip=[
                "id",
                alt.Tooltip("log2FC:Q", format=".3f"),
                alt.Tooltip("FDR:Q", format=".3g"),
                "direction",
            ],
        )
    )
    threshold = (
        alt.Chart(pd.DataFrame({"cut": [-np.log10(fdr)]}))
        .mark_rule(color="#747e87", strokeDash=[4, 4])
        .encode(y="cut:Q")
    )
    layers = [threshold]
    if fc and fc <= d.log2FC.abs().max():
        layers.append(
            alt.Chart(pd.DataFrame({"cut": [-fc, fc]}))
            .mark_rule(color="#747e87", strokeDash=[4, 4])
            .encode(x="cut:Q")
        )
    layers.append(pts)
    return paper(alt.layer(*layers).properties(height=265).interactive())


def pca(x, variance=None):
    def label(i):
        return f"PC{i + 1} ({variance[i]:.1%})" if variance else f"PC{i + 1}"

    pts = (
        alt.Chart(x)
        .mark_point(filled=True, size=54, opacity=0.86, stroke="white", strokeWidth=0.5)
        .encode(
            x=alt.X("PC1:Q", title=label(0), scale=alt.Scale(zero=False)),
            y=alt.Y("PC2:Q", title=label(1), scale=alt.Scale(zero=False)),
            color=alt.Color(
                "group:N",
                title=None,
                scale=alt.Scale(domain=GROUPS, range=PALETTE),
                legend=alt.Legend(orient="bottom"),
            ),
            shape=alt.Shape(
                "group:N",
                title=None,
                scale=alt.Scale(domain=GROUPS, range=["circle", "diamond"]),
                legend=alt.Legend(orient="bottom"),
            ),
            tooltip=[
                "sample_id",
                "group",
                alt.Tooltip("PC1:Q", format=".2f"),
                alt.Tooltip("PC2:Q", format=".2f"),
            ],
        )
    )
    return paper(pts.properties(height=265).interactive())


def heatmap(x):
    x = x.astype(float)
    x = x.sub(x.mean(axis=1), axis=0).div(x.std(axis=1).replace(0, np.nan), axis=0)
    data = x.rename_axis("feature").rename_axis("sample", axis=1).stack().rename("z").reset_index()
    return paper(
        alt.Chart(data)
        .mark_rect()
        .encode(
            x=alt.X(
                "sample:N",
                sort=list(x.columns),
                title="样本",
                axis=alt.Axis(labels=False, ticks=False, domain=False),
            ),
            y=alt.Y(
                "feature:N",
                sort=list(x.index),
                title=None,
                axis=alt.Axis(ticks=False, domain=False, labelOverlap=False),
            ),
            color=alt.Color(
                "z:Q",
                title="Z",
                scale=alt.Scale(
                    domain=[-2, 0, 2],
                    range=["#325e87", "#faf9f5", "#a13e40"],
                    interpolate="lab",
                    clamp=True,
                ),
            ),
            tooltip=["feature", "sample", alt.Tooltip("z:Q", format=".2f")],
        )
        .properties(height=max(100, len(x) * 21))
    )
