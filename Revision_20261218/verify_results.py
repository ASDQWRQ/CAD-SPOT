"""Check the default study replay with independent recomputation of priorities."""
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
RESULTS = HERE / "Results"
EXPECTED = HERE / "Expected"
TABLES = ["section_meta_inputs", "section_random_effects", "spatial_method_counts",
          "spatial_method_comparisons", "coordinate_permutations",
          "heteroscedasticity_summary", "heteroscedasticity_replicates"]


def verify():
    for name in TABLES:
        ref, got = [pd.read_table(folder / (name + ".tsv")) for folder in (EXPECTED, RESULTS)]
        pd.testing.assert_frame_equal(ref, got, rtol=1e-8, atol=1e-8)
        print(f"OK: {name}, {len(got)} rows")
    pairs = pd.read_table(EXPECTED / "spatial_method_comparisons.tsv")
    counts = pd.read_table(EXPECTED / "spatial_method_counts.tsv")
    for cohort, folder in [("ovarian", "Primary"), ("pdac", "PDAC_Transfer")]:
        reference = pd.read_table(HERE.parent / folder / "Results/composition_coordinates.tsv.gz")
        lists = {}
        for mode in ("positive_product", "positive_support", "legacy"):
            d = pd.read_table(RESULTS / f"{cohort}_{mode}_coordinates.tsv.gz")
            keys = ["sample_id", "barcode"]
            pd.testing.assert_frame_equal(reference[keys], d[keys])
            a, b, h = d.target_resid_z, d.reference_resid_z, d.neighbor_reference_resid_z
            product = a.clip(lower=0) * b.clip(lower=0)
            priority = {"positive_product": product, "positive_support": product*h.clip(lower=0),
                        "legacy": (a+b+h+a*h)/4}[mode]
            np.testing.assert_allclose(d.priority_score, priority, rtol=1e-8, atol=1e-8)
            eligible = (a > 0) & (b > 0) & ((mode == "positive_product") | (h > 0))
            np.testing.assert_array_equal(d.ranking_eligible, eligible)
            for section, sub in d.groupby("sample_id"):
                p = priority.loc[sub.index]
                scale = 1.4826*(p-p.median()).abs().median() or p.std(ddof=0) or 1.
                mask = eligible.loc[sub.index] & ((p-p.median())/scale >= 3)
                np.testing.assert_array_equal(sub.cadspot_candidate, mask)
                row = counts[(counts.sample_id == section) & (counts.method == mode)]
                np.testing.assert_equal(int(mask.sum()), int(row.candidates.item()))
                order = sub.loc[eligible.loc[sub.index] & (p > 0)].sort_values(
                    ["priority_score", "barcode"], ascending=[False, True])
                lists[section, mode] = order.barcode.tolist()
        for row in pairs[pairs.cohort == cohort].itertuples():
            for k in (10, 25, 50):
                left = set(lists[row.sample_id, row.method_left][:k])
                right = set(lists[row.sample_id, row.method_right][:k])
                np.testing.assert_equal(len(left & right), getattr(row, f"top{k}_shared"))
        print(f"OK: {cohort}, {len(reference)} spots x 3 modes")


if __name__ == "__main__":
    verify()
