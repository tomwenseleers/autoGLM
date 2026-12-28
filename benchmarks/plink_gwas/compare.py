"""Collect the summary tables. Use only after fitting the two outcomes."""

import csv
from pathlib import Path

root = Path(__file__).resolve().parent
results = []


def rows(f):
    with f.open(newline="") as input:
        return list(csv.DictReader(input))


def compare(name, meth, cut, n, p, adj, called, truth, correct, time):
    assert 0 <= correct <= min(len(truth), called)
    results.append(
        dict(
            outcome=trait,
            subset=name,
            n=int(n),
            p=int(p),
            PCs=10 if adj.lower() == "true" else 0,
            method=meth,
            cutoff=cut,
            signals=len(truth),
            selected=called,
            exact=correct,
            other=called - correct,
            missed=len(truth) - correct,
            recall_pct=round(100 * correct / len(truth), 3),
            precision_pct=round(100 * correct / called, 3) if called else "",
            seconds=round(float(time), 3),
        )
    )


for trait in ["quant1", "qual1"]:
    truth = {a["ID"] for a in rows(root / f"simgwas_{trait}.effects") if float(a["x"]) != 0}
    assert len(truth) == (49 if trait == "quant1" else 23)
    for f in sorted(root.glob("subset_" + trait + "_*.csv")):
        (item,) = rows(f)
        assert item["status"] == "converged" and item["saturated"] == "FALSE"
        selected = set(f.with_suffix(".ids").read_text().splitlines())
        assert len(selected) == int(item["called"]) and len(selected & truth) == int(item["tp"])
        compare(
            item["panel"],
            "autoSelect",
            "support",
            item["n"],
            item["p"],
            item["adjusted"],
            len(selected),
            truth,
            len(selected & truth),
            item["seconds"],
        )
    for item in rows(root / f"{trait}_plink.csv"):
        compare(
            item["panel"],
            "PLINK2",
            item["threshold"],
            item["n"],
            item["p"],
            item["adjusted"],
            int(item["called"]),
            truth,
            int(item["tp"]),
            item["time"],
        )
assert len(results) == 24
for row in results:
    assert row["p"] in (10000, 1910654)
    if row["method"] == "autoSelect":
        pair = [
            z
            for z in results
            if z["method"] == "PLINK2"
            and (z["outcome"], z["subset"], z["n"], z["p"], z["PCs"])
            == (row["outcome"], row["subset"], row["n"], row["p"], row["PCs"])
        ]
        assert len(pair) == 2
results.sort(key=lambda i: (i["outcome"], -i["p"], -i["PCs"], -i["n"], i["method"], i["cutoff"]))
with (root / "comparison.csv").open("w", newline="") as out:
    table = csv.DictWriter(out, fieldnames=results[0].keys())
    table.writeheader()
    table.writerows(results)
for z in results:
    if z["method"] == "autoSelect":
        print(z)
