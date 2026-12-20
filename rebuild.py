#!/usr/bin/env python
"""Rebuild a board's submitted file and check it byte for byte.

    python -B rebuild.py --board heart --data-root /path/to/data --out out/heart [--check-data]

--data-root is a directory laid out as in DATA.tsv (released/, panels/, public/); --check-data first verifies the
SHA-256 of every file listed there. Exit status 0 only if the rebuilt file is byte-identical to the submitted one.
"""
import argparse, json, os, sys

ap = argparse.ArgumentParser()
ap.add_argument("--board", required=True, choices=("t1", "heart", "embryo", "t3"))
ap.add_argument("--data-root", required=True)
ap.add_argument("--out", required=True)
ap.add_argument("--check-data", action="store_true")
a = ap.parse_args()

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
if a.check_data:
    from ve_carriershift.pipeline import sha256
    for line in open(os.path.join(HERE, "DATA.tsv")).read().splitlines()[1:]:
        rel, _, digest, _ = line.split("\t")
        ok = sha256(os.path.join(a.data_root, rel)) == digest
        print(("ok      " if ok else "MISMATCH") + " " + rel)
        if not ok:
            sys.exit(2)
from ve_carriershift.boards import load      # board modules import numpy lazily, inside the step functions
B = load(a.board)
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    if B.threads:
        os.environ[k] = str(B.threads)
for k, v in B.config.get("env", {}).items():
    os.environ[k] = v

from ve_carriershift import pipeline
path, ctx = pipeline.run(B, os.path.abspath(a.data_root), os.path.join(HERE, "params"), os.path.abspath(a.out))
got = pipeline.sha256(path)
ok = got == B.sha256
rep = dict(board=B.name, submission=B.submission, file=path, sha256=got, sha256_submitted=B.sha256, identical=ok, steps=ctx.log)
json.dump(rep, open(os.path.join(os.path.abspath(a.out), "REBUILD.json"), "w"), indent=1, default=str)
print(("IDENTICAL " if ok else "DIFFERENT ") + f"{B.name}: {got}")
sys.exit(0 if ok else 1)
