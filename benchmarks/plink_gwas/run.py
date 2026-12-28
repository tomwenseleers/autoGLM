"""Run from a fresh private directory containing these scripts and the seven tutorial inputs."""

import os
import subprocess as sp
import sys
from pathlib import Path

folder = Path(__file__).resolve().parent


def run(*cmd):
    sp.run(cmd, cwd=folder, check=True)


if any((d / ".git").exists() for d in [folder, *folder.parents]):
    raise SystemExit("Use a fresh private copy of this folder outside any Git repository.")
run(sys.executable, "reference.py", "prepare", "effects", "pcs", "audit", "quant1", "qual1")
for trait in ("quant1", "qual1"):
    tests = [(trait, "raw"), ("qwas", "raw"), ("founders", "pc")]
    tests.append(("founders", "raw"))
    for panel, adjusted in tests:
        run(
            os.environ.get("RSCRIPT", "Rscript"),
            "--vanilla",
            "subset.R",
            trait,
            panel,
            adjusted,
            "support",
        )
run(sys.executable, "compare.py")

run(sys.executable, "followup.py")
run(os.environ.get("RSCRIPT", "Rscript"), "--vanilla", "check_locus.R")
