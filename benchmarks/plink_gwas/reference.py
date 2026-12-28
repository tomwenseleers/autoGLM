"""Reproduce the two simulated PLINK tutorial outcomes on their own cohort."""

import csv
import json
import os
import shutil
import subprocess as sp
import sys
import tempfile
import time
from pathlib import Path

import zstandard as zstd

here = Path(__file__).resolve().parent
os.chdir(here)
exe = os.environ.get("PLINK2", "plink2")


def plink(tag, args):
    t = time.perf_counter()
    print(tag, time.ctime(), round(shutil.disk_usage(here).free / 2**30, 2), "GiB free", flush=True)
    env = {**os.environ, "OMP_NUM_THREADS": "12"}
    with open(tag + ".console", "wb") as dest:
        r = sp.run(
            [
                exe,
                *args,
                "--out",
                tag,
                "--threads",
                "12",
                "--memory",
                ("13500" if tag == "qcd" else "5000"),
                "--seed",
                "20261228",
            ],
            stdout=dest,
            stderr=sp.STDOUT,
            env=env,
        )
    tm = time.perf_counter() - t
    if r.returncode:
        print(Path(tag + ".console").read_text(errors="replace")[-808:])
        raise RuntimeError("PLINK error " + tag)
    Path(tag + ".runtime").write_text(str(tm))
    print(tag, "done", round(tm, 3), "seconds", flush=True)


def prep():
    if not Path("qcd.runtime").is_file():
        f = Path("all_hg38.pgen.zst")
        with f.open("rb") as pf:
            total = zstd.frame_content_size(pf.read(64))
        assert 0 < total < 12 * 2**30 and shutil.disk_usage(here).free > total + 15 * 2**30
        with tempfile.TemporaryDirectory(prefix="pgen-", dir=here) as temp:
            path = Path(temp) / "all_hg38.pgen"
            with f.open("rb") as inp, path.open("wb") as out:
                zstd.ZstdDecompressor().copy_stream(inp, out)
            assert path.stat().st_size == total
            plink(
                "qcd",
                [
                    "--pgen",
                    path,
                    "--psam",
                    "all_hg38.psam",
                    "--pvar",
                    "all_hg38.pvar.zst",
                    "--autosome",
                    "--snps-only",
                    "--hwe",
                    "0.05",
                    "keep-fewhet",
                    "--maf",
                    "0.05",
                    "--set-all-var-ids",
                    "@:#$r,$a",
                    "--make-pgen",
                ],
            )
    if not Path("ld.runtime").exists():
        plink("ld", ["--pfile", "qcd", "--indep-pairphase", "100", "0.8"])
    if not Path("qwas.runtime").exists():
        plink("qwas", ["--pfile", "qcd", "--extract", "ld.prune.in", "--make-bed"])
    assert Path("qwas.bed").stat().st_size > 10000
    ids = [line.split()[1] for line in Path("qwas.fam").read_text().splitlines()]
    assert len(set(ids)) == len(ids) == 3202
    snps = sum(1 for _ in open("qwas.bim"))
    assert Path("qwas.bed").stat().st_size == 3 + ((len(ids) + 3) // 4) * snps
    print("GWAS input", len(ids), snps, flush=True)
    for trait in ("quant1", "qual1"):
        pref = "simgwas_" + trait
        data = {r["IID"]: r[pref] for r in csv.DictReader(open(pref + ".pheno"))}
        assert set(ids) == set(data.keys())
        Path(trait + ".tsv").write_text(
            "#IID\t" + pref + "\n" + "".join(i + "\t" + data[i] + "\n" for i in ids)
        )


def alleles():
    for trait in ("quant1", "qual1"):
        ef = list(csv.DictReader(open("simgwas_" + trait + ".effects")))
        d = {r["ID"] for r in ef}
        assert len(d) == len(ef) == 10000
        causal = {r["ID"] for r in ef if float(r["x"]) != 0}
        snps = 0
        found = set()
        with open("qwas.bim") as f:
            for row in f:
                snps += 1
                vid = row.split()[1]
                if vid in d:
                    found.add(vid)
        print(
            trait,
            snps,
            len(d),
            "represented",
            len(found),
            "causal",
            len(causal),
            "represented",
            len(causal & found),
            flush=True,
        )
        Path(trait + ".in").write_text("".join(i + "\n" for i in sorted(d)))
        info = dict(
            trait=trait,
            markers=snps,
            pool=len(d),
            represented=len(found),
            causal=len(causal),
            present=len(causal & found),
        )
        Path(trait + ".json").write_text(json.dumps(info))


def audit():
    for pref in ["qwas", "quant1", "qual1", "founders"]:
        f = Path(pref + ".bim")
        if not f.exists():
            continue
        n = sum(1 for _ in open(pref + ".fam"))
        p = sum(1 for _ in f.open())
        print(pref, n, p)
        for trait in ("quant1", "qual1"):
            if pref in ("quant1", "qual1") and pref != trait:
                continue
            if not Path(trait + ".json").is_file():
                continue
            ef = list(csv.DictReader(open("simgwas_" + trait + ".effects")))
            truth = {r["ID"] for r in ef if float(r["x"]) != 0}
            fam = Path(pref + ".fam").read_text().splitlines()
            selected = {r.split()[1] for r in fam}
            assert len(selected) == len(fam)
            have = set()
            for row in f.open():
                v = row.split()[1]
                if v in truth:
                    have.add(v)
            print(trait, "available causal", len(have), "out of", len(truth))


def pcs():
    if not Path("founders.runtime").exists():
        plink("founders", ["--bfile", "qwas", "--keep-founders", "--make-bed"])
    if not Path("pcs.eigenvec").exists():
        plink("pcs", ["--bfile", "founders", "--pca", "10", "meanimpute"])
    for t in ("quant1", "qual1"):
        if not Path(t + ".bed").exists():
            plink(t, ["--bfile", "qwas", "--extract", t + ".in", "--make-bed"])


def marginal(trait="quant1"):
    metrics = []
    truth = {
        r["ID"] for r in csv.DictReader(open("simgwas_" + trait + ".effects")) if float(r["x"]) != 0
    }
    for panel, adjusted in [
        ("qwas", False),
        ("founders", False),
        ("founders", True),
        (trait, False),
    ]:
        n = sum(1 for _ in open(panel + ".fam"))
        p = sum(1 for _ in open(panel + ".bim"))
        tag = f"{panel}_{trait}_" + ("pc" if adjusted else "unadjusted")
        options = ["--glm"]
        if trait == "qual1":
            options += ["no-firth"]
        if adjusted:
            options += ["hide-covar", "--covar", "pcs.eigenvec"]
        else:
            options += ["allow-no-covars"]
        threshold = max(1e-6, 0.05 / p)
        suffix = "linear" if trait == "quant1" else "logistic"
        f = Path(tag + ".simgwas_" + trait + ".glm." + suffix)
        if not (f.is_file() and Path(tag + ".runtime").is_file()):
            plink(
                tag,
                [
                    "--bfile",
                    panel,
                    "--pheno",
                    trait + ".tsv",
                    *options,
                    "--pfilter",
                    str(threshold),
                ],
            )
        hits = [
            (r["ID"], float(r["P"]))
            for r in csv.DictReader(f.open(), delimiter="\t")
            if r["P"] not in ("NA", "nan") and r.get("TEST", "ADD") == "ADD"
        ]
        for cutoff, lim in [("tutorial", 1.0e-6), ("Bonferroni", 0.05 / p)]:
            found = {s for s, pval in hits if pval <= lim}
            rec = dict(
                trait=trait,
                panel=panel,
                n=n,
                p=p,
                adjusted=adjusted,
                threshold=cutoff,
                method="PLINK2",
                time=float(Path(tag + ".runtime").read_text()),
                causal=len(truth),
                called=len(found),
                tp=len(found & truth),
                off_target=len(found - truth),
            )
            metrics.append(rec)
            print(rec, flush=True)
    with open(trait + "_plink.csv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=metrics[0])
        writer.writeheader()
        writer.writerows(metrics)


if __name__ == "__main__":
    stages = sys.argv[1:] or ["prepare", "effects", "pcs", "quant1"]
    for stage in stages:
        if stage == "prepare":
            prep()
        elif stage == "effects":
            alleles()
        elif stage == "pcs":
            pcs()
        elif stage == "audit":
            audit()
        elif stage in ("quant1", "qual1"):
            marginal(stage)
        else:
            raise ValueError(stage)
