"""Run a trusted analysis plan, one verified checkpoint per step."""

import argparse, hashlib, json, os, re, shutil, subprocess, sys, tempfile, time
from pathlib import Path

HERE = Path(__file__).resolve().parent
REQ = {
    "numpy": "numpy",
    "pandas": "pandas",
    "scipy": "scipy>=1.11",
    "matplotlib": "matplotlib>=3.9",
    "sklearn": "scikit-learn>=1.3",
    "gseapy": "gseapy>=1.1",
    "pydeseq2": "pydeseq2>=0.5",
    "GEOparse": "GEOparse",
    "six": "six",
    "shap": "shap",
    "statsmodels": "statsmodels",
    "xgboost": "xgboost",
    "pyopenms": "pyopenms",
    "pyteomics": "pyteomics",
    "requests": "requests",
    "openpyxl": "openpyxl",
}
PY = {
    "baseline": "numpy pandas scipy matplotlib sklearn",
    "intersect": "",
    "counts": "numpy pandas pydeseq2",
    "ora": "numpy pandas scipy",
    "immune": "numpy pandas gseapy",
    "gsea": "numpy pandas gseapy",
}
PY["explore"] = PY["baseline"]
R = {
    "limma": "limma",
    "geo": "GEOquery Biobase",
    "opls": "ropls",
    "gsea": "fgsea",
    "ora": "clusterProfiler",
    "immune": "GSVA",
}
EXPECTED = {
    "limma": "differential.tsv",
    "baseline": "metrics.json differential.tsv oof.tsv",
    "intersect": "hits.tsv",
    "counts": "counts.tsv",
    "ora": "ora.tsv",
    "gsea": "gsea.tsv",
    "immune": "coverage.tsv ssgsea.tsv",
    "opls": "vip.tsv opls.rds",
    "geo": "matrix1.tsv metadata1.tsv",
}
EXPECTED["explore"] = "differential.tsv scores_before.tsv"
PROBE = """
import importlib, importlib.metadata as md, json, sys
from importlib.util import find_spec
out={}
for name,spec in json.loads(sys.argv[1]).items():
 try:
  mod=importlib.import_module(name)
  dist,_,low=spec.partition('>=')
  try: ver=md.version(dist)
  except md.PackageNotFoundError: ver=mod.__version__
  if low:
   from packaging.version import Version
   if Version(ver)<Version(low): raise ValueError('upgrade '+ver)
  out[name]=ver
 except Exception as e: out[name]='ERROR '+str(e)
print(json.dumps(out))
"""


def probe(exe, names):
    if not names:
        return {}
    v = subprocess.check_output(
        [exe, "-c", PROBE, json.dumps({k: REQ[k] for k in names})], text=True
    )
    return json.loads(v.splitlines()[-1])


def atomic(p, obj):
    with tempfile.NamedTemporaryFile(
        dir=p.parent, mode="w", encoding="utf8", delete=False
    ) as f:
        json.dump(obj, f, ensure_ascii=False, indent=2)
    os.replace(f.name, p)


def digest(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def files(d):
    return {
        str(p.relative_to(d)): digest(p) for p in sorted(d.rglob("*")) if p.is_file()
    }


def check_r():
    if not shutil.which("Rscript"):
        return {}
    p = subprocess.run(
        ["Rscript", "--vanilla", HERE / "install.R", "check"],
        capture_output=True,
        text=True,
    )
    if p.returncode:
        print(p.stderr, file=sys.stderr)
        return {}
    lines = p.stdout.strip().splitlines()
    return {
        "R": lines[0],
        **dict(line.split() for line in lines[1:] if len(line.split()) == 2),
    }


def ensure_python(names):
    exe = str(local if local.exists() else sys.executable)
    result = probe(exe, names)
    missing = [REQ[k] for k, v in result.items() if v.startswith("ERROR")]
    if missing and not args.offline:
        if not local.exists():
            subprocess.run(
                [
                    sys.executable,
                    "-m",
                    "venv",
                    "--system-site-packages",
                    root / ".geo-env",
                ],
                check=True,
            )
        exe = str(local)
        with (root / "install.log").open("a") as log:
            subprocess.run(
                [
                    exe,
                    "-m",
                    "pip",
                    "install",
                    "--retries",
                    "1",
                    "--timeout",
                    "30",
                    *missing,
                ],
                stdout=log,
                stderr=subprocess.STDOUT,
                check=True,
            )
        result = probe(exe, names)
    bad = {k: v for k, v in result.items() if v.startswith("ERROR")}
    if bad:
        raise RuntimeError(bad)
    return exe, {
        "python": subprocess.check_output([exe, "-V"], text=True).strip(),
        **result,
    }


def backend(mode, engine):
    global r
    if engine not in ("auto", "r", "python"):
        raise ValueError("engine")
    if mode in R and engine != "python":
        keys = R[mode].split()

        def ready():
            return all(r.get(k, "missing") != "missing" for k in keys)

        if engine == "r" and r and mode in ("ora", "gsea") and not ready():
            return "Rscript", {
                "R": r["R"],
                "method": "R phyper + BH"
                if mode == "ora"
                else "R weighted GSEA, 1000 permutations + BH",
                "implementation": digest(HERE / "portable.R"),
            }
        if r and not ready() and not args.offline:
            with (root / "install.log").open("a") as log:
                subprocess.run(
                    ["Rscript", "--vanilla", HERE / "install.R", mode],
                    stdout=log,
                    stderr=subprocess.STDOUT,
                )
            r = check_r()
        if ready():
            return "Rscript", {k: r[k] for k in ["R"] + keys}
    if mode not in PY or engine == "r":
        raise RuntimeError("required backend unavailable: " + mode)
    if mode in R and engine == "auto":
        print(mode, "R unavailable; using Python")
    return ensure_python(PY[mode].split())


def step(s):
    name = s["id"]
    mode = s["mode"]
    if mode not in EXPECTED or len(s["inputs"]) != {"geo": 1, "ora": 3}.get(mode, 2):
        raise ValueError("mode/inputs")
    paths = []
    for value in s["inputs"]:
        if mode == "geo":
            if not re.fullmatch("GSE[0-9]+", value):
                raise ValueError("invalid GSE")
            paths.append(value)
        elif value.startswith("@"):
            ref, key = value[1:].split("/", 1)
            if key not in done[ref]["outputs"]:
                raise ValueError("unknown output")
            paths.append(str(root / done[ref]["dir"] / key))
        else:
            paths.append(str((plan.parent / value).resolve(strict=True)))
    state = root / (name + ".json")
    if mode == "geo" and args.offline:
        if state.exists() and not args.force:
            old = json.loads(state.read_text(encoding="utf8"))
            sig = old.get("signature", {})
            if (
                old.get("status") == "complete"
                and sig.get("step") == s
                and sig.get("inputs") == paths
                and sig.get("script") == digest(HERE / "specialist.R")
                and sig.get("runner") == digest(Path(__file__))
                and old.get("outputs")
                and files(root / old["dir"]) == old["outputs"]
            ):
                print(name, "reuse offline GEO snapshot", old["dir"])
                return old
        raise RuntimeError("no verified offline GEO snapshot")
    exe, versions = backend(mode, s.get("engine", "auto"))
    script = HERE / (
        "specialist.R"
        if exe == "Rscript"
        else {
            "explore": "analyze.py",
            "baseline": "analyze.py",
            "intersect": "intersect.py",
        }.get(mode, "fallback.py")
    )
    sig = dict(
        step=s,
        inputs=[digest(Path(p)) if mode != "geo" else p for p in paths],
        versions=versions,
        script=digest(script),
        runner=digest(Path(__file__)),
    )
    if state.exists() and not args.force:
        try:
            old = json.loads(state.read_text(encoding="utf8"))
            if (
                old["status"] == "complete"
                and old["signature"] == sig
                and old["outputs"]
                and files(root / old["dir"]) == old["outputs"]
            ):
                print(name, "reuse", old["dir"])
                return old
        except (KeyError, ValueError, OSError):
            pass
    work = Path(tempfile.mkdtemp(prefix=name + "-", dir=root))
    rec = dict(status="running", signature=sig, dir=work.name, start=time.time())
    atomic(state, rec)
    cmd = [exe, script, *paths]
    if mode in ("baseline", "explore"):
        cmd.append("results")
        if mode == "explore":
            cmd.append("--explore")
    elif exe == "Rscript":
        cmd = [exe, "--vanilla", script, mode, *paths]
    elif mode != "intersect":
        cmd.insert(2, mode)
    with (work / "run.log").open("w") as log:
        if mode == "intersect":
            with (work / "hits.tsv").open("w") as dst:
                subprocess.run(cmd, cwd=work, stdout=dst, stderr=log, check=True)
        else:
            subprocess.run(
                cmd, cwd=work, stdout=log, stderr=subprocess.STDOUT, check=True
            )
    dest = work / "results" if mode in ("baseline", "explore") else work
    for item in EXPECTED[mode].split():
        if not (dest / item).stat().st_size:
            raise ValueError("empty " + item)
    if mode != "geo" and sig["inputs"] != [digest(Path(p)) for p in paths]:
        raise RuntimeError("input changed")
    rec.update(status="complete", outputs=files(work), end=time.time())
    atomic(state, rec)
    print(name, "complete", work)
    return rec


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("action", choices=["check", "run", "resume", "install"])
    parser.add_argument("target", nargs="?")
    parser.add_argument("--out", default="geo-run")
    parser.add_argument("--offline", action="store_true")
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()
    root = Path(args.out).resolve()
    root.mkdir(parents=True, exist_ok=True)
    local = (
        root / ".geo-env" / ("Scripts/python.exe" if os.name == "nt" else "bin/python")
    )
    r = check_r()
    if args.action in ("check", "install"):
        names = args.target.split(",") if args.target else list(REQ)
        if not set(names) <= set(REQ):
            parser.error("unknown dependency")
        if args.action == "install":
            ensure_python(names)
        exe = str(local if local.exists() else sys.executable)
        report = dict(
            executable=exe,
            python=subprocess.check_output([exe, "-V"], text=True).strip(),
            packages=probe(exe, names),
            R=r or "Rscript absent or check failed",
            tools={k: shutil.which(k) for k in ["Rscript", "R", "fastqc", "msconvert"]},
            free_GiB=round(shutil.disk_usage(root).free / 2**30, 2),
        )
        atomic(root / "environment.json", report)
        print(json.dumps(report, indent=2))
        sys.exit()
    if not args.target:
        parser.error("provide plan.json")
    plan = Path(args.target).resolve()
    steps = json.loads(plan.read_text(encoding="utf-8-sig"))
    names = [s["id"] for s in steps]
    if (
        not names
        or len(set(names)) != len(names)
        or any(
            not re.fullmatch("[a-zA-Z0-9_-]+", n) or n == "environment" for n in names
        )
    ):
        parser.error("invalid or duplicate step id")
    protected = {plan}
    for item in steps:
        if item["mode"] != "geo":
            protected.update(
                (plan.parent / v).resolve()
                for v in item["inputs"]
                if not v.startswith("@")
            )
    reserved = {"environment.json", "install.log"}
    reserved.update(
        n + suffix for n in names for suffix in (".json", ".last-failure.json")
    )
    if protected.intersection((root / f).resolve() for f in reserved):
        parser.error(
            "output would overwrite plan or input; use a separate --out directory"
        )
    done = {}
    for s in steps:
        name = s["id"]
        try:
            done[name] = step(s)
            (root / (name + ".last-failure.json")).unlink(missing_ok=True)
        except (Exception, KeyboardInterrupt) as e:
            state = root / (name + ".json")
            try:
                rec = json.loads(state.read_text(encoding="utf8"))
            except (OSError, ValueError):
                rec = {}
            if rec.get("status") == "complete":
                state = root / (name + ".last-failure.json")
            if rec.get("status") != "running":
                rec = {"step": s}
            rec.update(status="failed", error=repr(e), end=time.time())
            atomic(state, rec)
            print(name, "failed", rec.get("dir", ""), repr(e), file=sys.stderr)
    sys.exit(int(len(done) != len(steps)))
