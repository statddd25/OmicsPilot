"""Independent binary samples, normalized log2 data. Run in a new output directory."""

import sys, csv, json
from pathlib import Path
import numpy as np, pandas as pd, scipy, sklearn
from scipy.stats import t, false_discovery_control
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
from sklearn.impute import SimpleImputer
from sklearn.pipeline import make_pipeline
from sklearn.model_selection import StratifiedKFold, GridSearchCV
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    roc_auc_score,
    RocCurveDisplay,
    ConfusionMatrixDisplay,
    brier_score_loss,
)

plt.rcParams.update(
    {
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#657382",
        "axes.labelcolor": "#24374a",
        "axes.prop_cycle": plt.cycler(color=["#41698b", "#a74846"]),
        "pdf.fonttype": 42,
        "legend.frameon": False,
        "font.size": 10,
    }
)
matrix, meta, dest = sys.argv[1:4]


def read(file):
    with open(file, encoding="utf-8-sig") as f:
        h = next(csv.reader(f, delimiter="\t"))
    if len(set(h)) != len(h) or any(not v.strip() for v in h):
        raise ValueError("duplicate or blank header")
    a = pd.read_csv(file, sep="\t", dtype=str, keep_default_na=False)
    if a.iloc[:, 0].duplicated().any() or a.iloc[:, 0].str.strip().eq("").any():
        raise ValueError("invalid IDs")
    return a.set_index(h[0])


x = read(matrix).T.replace({"": np.nan, "NA": np.nan, "NaN": np.nan}).astype(float)
m = read(meta)
if set(m.index) != set(x.index) or np.isinf(x).any().any():
    raise ValueError("sample mismatch or infinite data")
m = m.loc[x.index]
if "subject_id" in m and m.subject_id.duplicated().any():
    raise ValueError("repeated measures unsupported")
if set(m.group) != set(["0", "1"]) or m.group.value_counts().min() < 5:
    raise ValueError("need >=5 independent subjects per class, coded 0/1")
y = m.group.astype(int).to_numpy()
B = np.empty((len(y), 0))
if "batch" in m:
    if m.batch.str.strip().eq("").any():
        raise ValueError("missing batch")
    B = pd.get_dummies(m.batch, drop_first=True, dtype=float).values
D = np.column_stack([np.ones(len(y)), y, B])
df = len(y) - D.shape[1]
if df < 2 or np.linalg.matrix_rank(D) < D.shape[1]:
    raise ValueError("confounded design")
out = Path(dest)
out.mkdir(parents=True, exist_ok=False)


def save(a, name):
    a.to_csv(out / (name + ".tsv"), sep="\t")


def plot(name):
    plt.tight_layout()
    plt.savefig(out / (name + ".pdf"))
    plt.close()


miss = x.isna().groupby(y).mean().T
save(miss, "missing_by_group")
z = x.loc[:, miss.max(axis=1) <= 0.2]
z = z.fillna(z.median())
z = z.loc[:, z.std() > 0]
if z.shape[1] < 2:
    raise ValueError("too few features")
save(z.T, "imputed")
beta = np.linalg.lstsq(D, z.values, rcond=None)[0]
se = np.sqrt(((z.values - D @ beta) ** 2).sum(0) / df * np.linalg.inv(D.T @ D)[1, 1])
ok = se > 1e-12
p = 2 * t.sf(abs(beta[1, ok] / se[ok]), df)
if not ok.any():
    raise ValueError("no residual variance")
r = pd.DataFrame(
    {
        "log2FC": beta[1, ok],
        "stat": beta[1, ok] / se[ok],
        "p": p,
        "FDR": false_discovery_control(p),
    },
    index=z.columns[ok],
).sort_values("p")
r.index.name = "feature_id"
save(r, "differential")
save(r[r.FDR < 0.05], "significant")
for name, a in [("before", z), ("adjusted", z - B @ beta[2:])]:
    pc = PCA(2, random_state=42)
    scores = pc.fit_transform(StandardScaler().fit_transform(a))
    save(pd.DataFrame(scores, index=x.index, columns=["PC1", "PC2"]), "scores_" + name)
    save(
        pd.DataFrame(pc.components_.T, index=z.columns, columns=["PC1", "PC2"]),
        "loadings_" + name,
    )
    for g in [0, 1]:
        plt.scatter(
            *scores[y == g].T, label=["Control", "Case"][g], marker=["o", "D"][g], s=24, alpha=0.85
        )
    v = pc.explained_variance_ratio_
    (out / f"variance_{name}.json").write_text(json.dumps(v.tolist()))
    plt.xlabel(f"PC1 {v[0]:.1%}")
    plt.ylabel(f"PC2 {v[1]:.1%}")
    plt.legend()
    plot("PCA_" + name)
plt.scatter(
    r.log2FC,
    -np.log10(r.FDR.clip(lower=1e-300)),
    c=np.where(r.FDR < 0.05, np.where(r.log2FC > 0, "#a74846", "#41698b"), "#bdc3c9"),
    s=9,
)
plt.xlabel("log2 fold change")
plt.axhline(-np.log10(0.05), ls="--", color="#747e87", lw=0.8)
plt.ylabel("-log10 FDR")
plot("volcano")
for i, key in enumerate(r[r.FDR < 0.05].index[:5]):
    a = z[key].values
    plt.boxplot([a[y == g] for g in [0, 1]], tick_labels=["0", "1"])
    plt.scatter(y + 1 + np.random.default_rng(i).uniform(-0.09, 0.09, len(y)), a, s=8)
    plt.title(f"{key}   FDR={r.loc[key, 'FDR']:.3g}")
    plot(f"box_{i + 1}")
    RocCurveDisplay.from_predictions(y, a * np.sign(r.loc[key, "log2FC"]))
    plt.title(str(key) + " apparent ROC")
    plot(f"apparent_ROC_{i + 1}")
if "--explore" in sys.argv:
    sys.exit(0)
# No feature selection from the exploratory differential results.
pred = np.zeros(len(y))
fold = np.zeros(len(y), int)
params = []
explanations = []
for k, (tr, te) in enumerate(StratifiedKFold(5, shuffle=True, random_state=42).split(x, y), 1):
    model = make_pipeline(
        SimpleImputer(strategy="median", keep_empty_features=True),
        StandardScaler(),
        LogisticRegression(max_iter=3000),
    )
    grid = GridSearchCV(
        model,
        {"logisticregression__C": [0.01, 0.1, 1, 10]},
        cv=StratifiedKFold(3, shuffle=True, random_state=k),
        scoring="roc_auc",
        error_score="raise",
    )
    grid.fit(x.iloc[tr], y[tr])
    params.append(grid.best_params_)
    pred[te] = grid.predict_proba(x.iloc[te])[:, 1]
    fold[te] = k
    pipe = grid.best_estimator_
    train = pipe[:-1].transform(x.iloc[tr])
    test = pipe[:-1].transform(x.iloc[te])
    lr = pipe[-1]
    base = lr.intercept_[0] + train.mean(0) @ lr.coef_[0]
    phi = (test - train.mean(0)) * lr.coef_[0]
    np.testing.assert_allclose(base + phi.sum(1), lr.decision_function(test), atol=1e-8)
    explanations.append(pd.DataFrame(phi, index=x.index[te], columns=x.columns))
save(pd.concat(explanations).loc[x.index], "linear_shap_logit")
save(pd.DataFrame(dict(group=y, probability=pred, fold=fold), index=x.index), "oof")
RocCurveDisplay.from_predictions(y, pred)
plt.title("Nested CV | logistic regression")
plot("ROC")
ConfusionMatrixDisplay.from_predictions(y, pred >= 0.5)
plot("confusion")
(out / "metrics.json").write_text(
    json.dumps(
        dict(
            auc=float(roc_auc_score(y, pred)),
            brier=float(brier_score_loss(y, pred)),
            threshold=0.5,
            params=params,
            seed=42,
            versions=[
                np.__version__,
                pd.__version__,
                scipy.__version__,
                sklearn.__version__,
            ],
        ),
        indent=2,
    )
)
