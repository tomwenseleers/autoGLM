"""PC-adjusted marginal scans for clumping, plus marginal p-values of selected SNPs."""

import csv
from pathlib import Path
import math
from reference import plink

P = 1_910_654
CUTOFFS = {"tutorial": 1.0e-6, "Bonferroni": 0.05 / P}


def report(tag, trait):
    ext = "linear" if trait == "quant1" else "logistic"
    return Path(f"{tag}.simgwas_{trait}.glm.{ext}")


def run(tag, args):
    if not Path(tag + ".runtime").is_file():
        plink(tag, args)


def scan(trait, panel, selected=None):
    adj = panel == "founders"
    label = panel + "_" + trait + ("_pc" if adj else "_unadjusted")
    settings = ["--bfile", panel, "--pheno", trait + ".tsv", "--glm"]
    if trait == "qual1":
        settings += ["no-firth"]
    if adj:
        settings += ["hide-covar", "--covar", "pcs.eigenvec"]
    else:
        settings += ["allow-no-covars"]
    if selected is not None:
        label += "_targets"
        settings += ["--extract", str(selected)]
    else:
        settings += ["--pfilter", "1e-6"]
    if not report(label, trait).exists():
        plink(label, settings)
    filename = report(label, trait)
    with filename.open() as inp:
        pv = {
            r["ID"]: float(r["P"])
            for r in csv.DictReader(inp, delimiter="\t")
            if r.get("TEST", "ADD") == "ADD" and r["P"] not in ("NA", "nan")
        }
    assert all(0 <= p <= 1 and math.isfinite(p) for p in pv.values())
    return filename, pv


def rows(filename):
    with open(filename, newline="") as f:
        return list(csv.DictReader(f))


def write(filename, data):
    with open(filename, "w", newline="") as dest:
        writer = csv.DictWriter(dest, fieldnames=data[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)


def benchmark():
    clumped, marginals = [], []
    for trait in ["quant1", "qual1"]:
        true = {z["ID"] for z in rows("simgwas_" + trait + ".effects") if float(z["x"]) != 0}
        for panel, adj in [("founders", "pc"), ("qwas", "raw")]:
            tag = f"private_{panel}_{trait}"
            selected = set(
                Path(f"subset_{trait}_{panel}_{adj}_support.ids").read_text().splitlines()
            )
            src = Path(tag + ".extract")
            # This small follow-up scan exists only to retrieve the raw p-values
            # for the original selected variants, even where p exceeded 1e-6.
            src.write_text("".join(i + "\n" for i in sorted(selected)))
            _, small = scan(trait, panel, src)
            assert set(small) == selected
            write(
                tag + "_marginal.csv",
                [
                    dict(ID=i, p_single=small[i], p_genome_bonf=min(1.0, P * small[i]))
                    for i in sorted(selected)
                ],
            )
            marginals.append(
                dict(
                    panel=panel,
                    outcome=trait,
                    selected=len(selected),
                    genome_bonf=sum(v <= CUTOFFS["Bonferroni"] for v in small.values()),
                    tutorial=sum(v <= CUTOFFS["tutorial"] for v in small.values()),
                )
            )
            if panel != "founders":
                continue
            filename, pv = scan(trait, panel)
            for i, v in small.items():
                assert pv[i] == v if i in pv else v > 1e-6
            # Check the scan before clumping. A qualifying lead marker is
            # scored by its exact ID even if a different marker tags the locus.
            for cutoff, lim in CUTOFFS.items():
                selected_p = {i for i, v in pv.items() if v <= lim}
                (previous,) = [
                    r
                    for r in rows(trait + "_plink.csv")
                    if r["panel"] == panel
                    and r["threshold"] == cutoff
                    and r["adjusted"].lower() == "true"
                ]
                assert len(selected_p) == int(previous["called"])
                assert len(selected_p & true) == int(previous["tp"])
                stem = f"clumps_{trait}_{cutoff}"
                args = [
                    "--bfile",
                    panel,
                    "--clump",
                    str(filename),
                    "--clump-unphased",
                    "--clump-kb",
                    "250",
                    "--clump-r2",
                    "0.2",
                    "--clump-allow-overlap",
                    "--clump-p1",
                    str(lim),
                    "--clump-p2",
                    "1e-6",
                ]
                run(stem, args)
                with open(stem + ".clumps") as f:
                    leads = {r["ID"] for r in csv.DictReader(f, delimiter="\t")}
                assert leads <= selected_p and len(leads) > 0
                clumped.append(
                    dict(
                        outcome=trait,
                        cutoff=cutoff,
                        markers=P,
                        signals=len(true),
                        raw=len(selected_p),
                        raw_exact=len(selected_p & true),
                        lead=len(leads),
                        lead_exact=len(leads & true),
                        lead_other=len(leads - true),
                    )
                )
    write("clumping.csv", clumped)
    write("marginal_overlap.csv", marginals)
    print(clumped)
    print(marginals)


if __name__ == "__main__":
    benchmark()
