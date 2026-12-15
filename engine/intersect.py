"""Intersect harmonized gene IDs, preserving evidence. Inputs are filtered TSVs."""

import csv, sys


def read(path, required):
    with open(path, encoding="utf-8-sig", newline="") as f:
        rows = csv.DictReader(f, delimiter="\t")
        fields = rows.fieldnames or []
        if len(set(fields)) != len(fields) or not set(required) <= set(fields):
            raise ValueError((path, required, fields))
        for i, r in enumerate(rows, 2):
            if None in r or any(
                not (r[k] or "").strip() or r[k].strip().upper() in {"NA", "NAN", "NULL"}
                for k in required
            ):
                raise ValueError((path, i))
            yield [r[k].strip() for k in required]


a, b = sys.argv[1:]
genes = {g for (g,) in read(a, ["gene_id"])}
edges = set(map(tuple, read(b, ["gene_id", "metabolite_id", "source", "relation"])))
hits = {e[0] for e in edges} & genes
w = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
w.writerow(["gene_id", "metabolite_id", "source", "relation"])
w.writerows(sorted(e for e in edges if e[0] in hits))
print(f"DEGs={len(genes)} unique_hits={len(hits)}", file=sys.stderr)
