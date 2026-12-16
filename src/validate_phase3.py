"""Independent numerical checks of the Phase 3 calculations."""
import csv
import json
from pathlib import Path

import numpy as np
from scipy import stats
from analyze_phase3 import adjust

ROOT = Path(__file__).resolve().parents[1]
r = json.loads((ROOT/"reports/phase3/results.json").read_text())
with (ROOT/r["config"]["input"]).open(encoding="utf-8-sig",newline="") as f:
    rows=list(csv.DictReader(f))
stage=np.array([a["stage"] for a in rows])
early=np.isin(stage,["I","II"])
advanced=np.isin(stage,["III","IV"])
for gene,item in zip(r["config"]["genes"],r["comparisons"]):
    x=np.array([float(a[f"{gene}_log2"]) for a in rows])
    reference=stats.ttest_ind(x[advanced],x[early],equal_var=False)
    ci=reference.confidence_interval()
    np.testing.assert_allclose([item["t"],item["pvalue"],item["df"],item["ci_low"],item["ci_high"]],
                               [reference.statistic,reference.pvalue,reference.df,ci.low,ci.high],rtol=1e-12)
x=np.array([float(a["MKI67_log2"]) for a in rows])
a=r["anova"]
f_manual=(a["ss_between"]/3)/(a["ss_within"]/a["df2_classical"])
np.testing.assert_allclose(a["f_classical"],f_manual,rtol=1e-12)
np.testing.assert_allclose(a["p_welch"],stats.f.sf(a["f_welch"],3,a["df2_welch"]),rtol=1e-12)
table=np.array([[134,401],[135,399]])
chi=stats.chi2_contingency(table,correction=False)
np.testing.assert_allclose([r["proportions"]["z"]**2,r["proportions"]["pvalue"]],
                          [chi.statistic,chi.pvalue],rtol=1e-12)
np.testing.assert_allclose(adjust([.01,.04,.03,.2]),[.04,.05333333333333334,.05333333333333334,.2])
np.testing.assert_allclose(adjust([.01,.04,.03,.2],"holm"),[.04,.09,.09,.2])
for s in r["simulation"]:
    assert abs(s["simulated_se"]/s["theoretical_se"]-1)<.04
assert sum(a["n"] for a in r["stage_summary"])==r["stage_n"]==1069
assert r["marker_n"]==1094 and r["missing_stage"]==25
assert r["proportions"]["min_expected"]>5
assert .95<=r["median"]["exact_coverage"]<.96
assert all(not a["reject_bh"] for a in r["comparisons"])
assert a["p_holm"] < .05
assert not np.any(~np.isfinite(x))
print("PASS: cohort continuity, four Welch tests/CIs, ANOVA sums of squares/tail, z versus chi-square,")
print("      BH/Holm reference examples, simulation SE, median coverage, expected counts, conclusions.")
