"""Check staging inputs, without reading any individual genotypes."""

import csv
from pathlib import Path
import math

for trait in ("quant1", "qual1"):
    for panel in ("founders", "qwas"):
        stem = f"private_{panel}_{trait}"
        ids = (
            Path(f"subset_{trait}_{panel}_{'pc' if panel == 'founders' else 'raw'}_support.ids")
            .read_text()
            .splitlines()
        )
        hits = list(csv.DictReader(open(stem + "_full_selections.csv")))
        assert len(hits) == len(ids)
        assert len(set(ids)) == len(ids)
        assert set(h["ID"] for h in hits) == set(ids)
        for z in hits:
            assert abs(float(z["p_genome_bonf"]) - min(1.0, 1910654 * float(z["p_single"]))) < 1e-10
            tested = [i for i in [1, 2, 3] if z[f"p_holdout_fold{i}"]]
            assert len(tested) == int(z["times_selected"])
            if not tested:
                assert not z["p_universal_across_folds"] and not z["p_Holm_across_folds"]
                continue
            assert (
                abs(
                    float(z["p_Holm_across_folds"])
                    - min(1.0, 3 * min(float(z[f"p_holm_fold{i}"]) for i in tested))
                )
                < 1e-8
            )
            assert (
                abs(
                    float(z["p_boot_across_folds"])
                    - min(1.0, 3 * min(float(z[f"p_boot_holm_fold{i}"]) for i in tested))
                )
                < 1e-8
            )
            weighted = 0.0
            for i in tested:
                with open(stem + f"_{i}_tests.csv") as f:
                    lines = list(csv.DictReader(f))
                (e,) = [float(row["log_e"]) for row in lines if row["ID"] == z["ID"]]
                weighted += math.exp(e) / len(lines)
            assert abs(float(z["p_universal_across_folds"]) - min(1.0, 3 / weighted)) < 1e-8
        print(panel, trait, len(hits), "verified")
