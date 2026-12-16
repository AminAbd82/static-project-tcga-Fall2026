"""Patient-level estimation and inference for the archived TCGA-BRCA cohort.

Run from any directory. No network access and no edits to earlier phases.
All inferential statements require the working independent-patient model;
TCGA is not a probability sample of the population of breast cancer patients.
"""
from __future__ import annotations

import csv
import hashlib
import json
import platform
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scipy
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "reports/phase3"
FIG = ROOT / "figures/phase3"


def adjust(pvalues, method="bh"):
    """BH FDR or Holm FWER adjusted p-values in the original order."""
    p = np.asarray(pvalues, dtype=float)
    order = np.argsort(p)
    m = len(p)
    if method in ("bh", "by"):
        factor = np.sum(1/np.arange(1,m+1)) if method == "by" else 1
        adjusted = np.minimum.accumulate((p[order] * m * factor / np.arange(1, m + 1))[::-1])[::-1]
    elif method == "holm":
        adjusted = np.maximum.accumulate(p[order] * np.arange(m, 0, -1))
    else:
        raise ValueError(method)
    result = np.empty(m)
    result[order] = np.minimum(adjusted, 1)
    return result


def summary(x, confidence=.95):
    n = len(x)
    sd = x.std(ddof=1)
    se = sd / np.sqrt(n)
    half = stats.t.ppf((1 + confidence) / 2, n - 1) * se
    return dict(n=n, mean=x.mean(), sd=sd, se=se, ci_low=x.mean()-half,
                ci_high=x.mean()+half, median=np.median(x), skewness=stats.skew(x, bias=False))


def welch(a, b, confidence=.95):
    """Mean(a) minus Mean(b), Welch-Satterthwaite inference."""
    na, nb = len(a), len(b)
    va, vb = a.var(ddof=1), b.var(ddof=1)
    se = np.sqrt(va/na + vb/nb)
    df = (va/na + vb/nb)**2 / ((va/na)**2/(na-1) + (vb/nb)**2/(nb-1))
    difference = a.mean()-b.mean()
    half = stats.t.ppf((1+confidence)/2, df)*se
    pooled = np.sqrt(((na-1)*va+(nb-1)*vb)/(na+nb-2))
    g = (1-3/(4*(na+nb)-9))*difference/pooled
    return dict(n_advanced=na, n_early=nb, mean_advanced=a.mean(), mean_early=b.mean(),
                sd_advanced=np.sqrt(va), sd_early=np.sqrt(vb), difference=difference,
                se=se, df=df, t=difference/se, pvalue=2*stats.t.sf(abs(difference/se), df),
                ci_low=difference-half, ci_high=difference+half, hedges_g=g,
                geometric_plus1_ratio=2**difference,
                ratio_ci_low=2**(difference-half), ratio_ci_high=2**(difference+half))


def save_table(name, rows):
    rows = list(rows)
    with (OUT/name).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def clean(value):
    if isinstance(value, dict):
        return {k:clean(v) for k,v in value.items()}
    if isinstance(value, (list, tuple)):
        return [clean(v) for v in value]
    if isinstance(value, np.generic):
        return value.item()
    return value


def savefig(fig, name):
    for fmt in ("png", "svg"):
        fig.savefig(FIG/f"{name}.{fmt}", dpi=180, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def main():
    cfg = json.loads((ROOT/"config/phase3.json").read_text())
    source = ROOT/cfg["input"]
    phase2 = json.loads((ROOT/cfg["phase2_results"]).read_text())
    digest = hashlib.sha256(source.read_bytes()).hexdigest()
    if digest != phase2["input_sha256"]:
        raise ValueError("Input differs from the Phase 2 cohort")
    with source.open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.DictReader(stream))
    for key in ("patient_id", "case_id"):
        ids = [r[key] for r in rows]
        if not all(ids) or len(ids) != len(set(ids)):
            raise ValueError(f"Patients must have unique nonempty {key}")
    if any(r["has_both"] != "True" or not r["sample_id"].split("-")[-1].startswith("01") for r in rows):
        raise ValueError("Expected clinical data linked to primary-tumor RNA")
    stage = np.array([r["stage"] for r in rows])
    if set(stage)-{"",*cfg["stages"]}:
        raise ValueError("Unexpected stage")
    def values(column):
        return np.array([float(r[column]) if r[column] else np.nan for r in rows])
    log = values("MKI67_log2")
    raw = values("MKI67_fpkm_uq")
    if not np.allclose(np.log2(raw+1), log, equal_nan=True):
        raise ValueError("Incorrect expression scale")
    observed = np.isfinite(log)
    x, raw_x = log[observed], raw[observed]
    early = np.isin(stage, cfg["early_stage"])
    advanced = np.isin(stage, cfg["advanced_stage"])
    valid_stage = early|advanced
    OUT.mkdir(parents=True, exist_ok=True)
    FIG.mkdir(parents=True, exist_ok=True)
    alpha, confidence = cfg["alpha"], cfg["confidence_level"]
    seeds = np.random.SeedSequence(cfg["seed"]).spawn(12)
    b = cfg["bootstrap_resamples"]
    options = dict(n_resamples=b, batch=200, confidence_level=confidence, method="BCa")
    log_boot = stats.bootstrap((x,), np.mean, rng=np.random.default_rng(seeds[0]), **options)
    raw_boot = stats.bootstrap((raw_x,), np.mean, rng=np.random.default_rng(seeds[1]), **options)
    median_boot = stats.bootstrap((x,), np.median, rng=np.random.default_rng(seeds[2]), **options)
    estimates = []
    for name, data, boot in (("MKI67_log2_mean", x, log_boot), ("MKI67_fpkm_uq_mean", raw_x, raw_boot)):
        s = summary(data, confidence)
        s.update(parameter=name, bootstrap_se=boot.standard_error,
                 bca_low=boot.confidence_interval.low, bca_high=boot.confidence_interval.high)
        estimates.append(s)
    sorted_x = np.sort(x)
    k = int(stats.binom.ppf((1-confidence)/2, len(x), .5))
    median_result = dict(estimate=np.median(x), order_k=k,
                         exact_low=sorted_x[k-1], exact_high=sorted_x[len(x)-k],
                         exact_coverage=1-2*stats.binom.cdf(k-1,len(x),.5),
                         bca_low=median_boot.confidence_interval.low,
                         bca_high=median_boot.confidence_interval.high,
                         bootstrap_se=median_boot.standard_error)
    comparisons = []
    for gene in cfg["genes"]:
        v = values(f"{gene}_log2")
        finite = np.isfinite(v)
        item = welch(v[advanced&finite], v[early&finite], confidence)
        item.update(gene=gene, missing=int((~finite).sum()))
        comparisons.append(item)
    for item, q in zip(comparisons, adjust([r["pvalue"] for r in comparisons])):
        item.update(p_bh=q, reject_bh=bool(q<alpha))
    for item, q in zip(comparisons, adjust([r["pvalue"] for r in comparisons],"by")):
        item["p_by_sensitivity"] = q
    groups = [x for x in (log[(stage==s)&observed] for s in cfg["stages"])]
    stage_summary = [dict(stage=s, **summary(g,confidence)) for s,g in zip(cfg["stages"],groups)]
    ordinary = stats.f_oneway(*groups)
    unequal = stats.f_oneway(*groups,equal_var=False)
    levene = stats.levene(*groups,center="median")
    group_sizes = np.array([len(g) for g in groups])
    variances = np.array([g.var(ddof=1) for g in groups])
    weights = group_sizes/variances
    denominator = np.sum((1-weights/weights.sum())**2/(group_sizes-1))
    welch_df2 = (len(groups)**2-1)/(3*denominator)
    grand = log[valid_stage&observed].mean()
    ss_between = sum(len(g)*(g.mean()-grand)**2 for g in groups)
    ss_within = sum(np.sum((g-g.mean())**2) for g in groups)
    eta2 = ss_between/(ss_between+ss_within)
    anova = dict(f_classical=ordinary.statistic, p_classical=ordinary.pvalue,
                 df1=3, df2_classical=int(group_sizes.sum()-4),
                 f_welch=unequal.statistic, df2_welch=welch_df2, p_welch=unequal.pvalue,
                 levene_statistic=levene.statistic, levene_p=levene.pvalue,
                 ss_between=ss_between, ss_within=ss_within, eta_squared=eta2,
                 variance_ratio=variances.max()/variances.min())
    cutoff = phase2["median"]
    if not np.isclose(cutoff,np.median(x),rtol=0,atol=1e-12):
        raise ValueError("Frozen threshold no longer matches Phase 2")
    high = log>cutoff
    mask = observed&valid_stage
    hits = [int(np.sum(mask&advanced&(high==h))) for h in (True,False)]
    totals = [int(np.sum(mask&(high==h))) for h in (True,False)]
    proportions = np.array(hits)/totals
    pooled_p = sum(hits)/sum(totals)
    se_null = np.sqrt(pooled_p*(1-pooled_p)*sum(1/np.array(totals)))
    z = (proportions[0]-proportions[1])/se_null
    wilson = [stats.binomtest(a,n).proportion_ci(confidence_level=confidence,method="wilson")
              for a,n in zip(hits,totals)]
    diff = proportions[0]-proportions[1]
    # Newcombe hybrid-score interval, independent groups, no continuity correction.
    diff_low = diff-np.sqrt((proportions[0]-wilson[0].low)**2+(wilson[1].high-proportions[1])**2)
    diff_high = diff+np.sqrt((wilson[0].high-proportions[0])**2+(proportions[1]-wilson[1].low)**2)
    overall_ci = stats.binomtest(sum(hits),sum(totals)).proportion_ci(confidence_level=confidence,method="wilson")
    prop = dict(cutoff=cutoff, high_hits=hits[0], high_n=totals[0], low_hits=hits[1], low_n=totals[1],
                high_p=proportions[0], low_p=proportions[1], difference=diff,
                ci_low=diff_low, ci_high=diff_high, z=z, pvalue=2*stats.norm.sf(abs(z)),
                overall_p=pooled_p, overall_low=overall_ci.low, overall_high=overall_ci.high,
                high_low=wilson[0].low, high_high=wilson[0].high,
                low_low=wilson[1].low, low_high=wilson[1].high,
                min_expected=float(min(n*p for n in totals for p in (pooled_p,1-pooled_p))))
    prop["p_holm"], anova["p_holm"] = adjust([prop["pvalue"], anova["p_welch"]],"holm")
    # Resample whole patients independently within the two clinical groups.
    a,bdata = log[advanced&observed], log[early&observed]
    def difference_stat(a,b,axis=-1):
        return a.mean(axis=axis)-b.mean(axis=axis)
    difference_boot = stats.bootstrap((a,bdata), difference_stat, method="percentile",
                    n_resamples=b,batch=200,confidence_level=confidence,
                    rng=np.random.default_rng(seeds[3]))
    comparisons[0].update(bootstrap_low=difference_boot.confidence_interval.low,
                          bootstrap_high=difference_boot.confidence_interval.high,
                          bootstrap_se=difference_boot.standard_error)
    simulation, sampling_draws = [], []
    for i,n in enumerate(cfg["simulation_sizes"]):
        rng = np.random.default_rng(seeds[4+i])
        draws = x[rng.integers(0,len(x),size=(b,n))].mean(axis=1)
        sampling_draws.append(draws)
        simulation.append(dict(sample_size=n, repetitions=b, empirical_population_mean=x.mean(),
                               mean_of_means=draws.mean(), simulated_se=draws.std(ddof=1),
                               theoretical_se=x.std(ddof=0)/np.sqrt(n)))
    result = dict(config=cfg,input_sha256=digest,cohort_n=len(rows),marker_n=len(x),
                  stage_n=int(mask.sum()), missing_stage=int((~valid_stage).sum()),
                  missing_age=int(np.isnan(values("age_years")).sum()),
                  estimates=estimates,median=median_result,comparisons=comparisons,
                  stage_summary=stage_summary,anova=anova,proportions=prop,simulation=simulation,
                  software=dict(python=platform.python_version(),numpy=np.__version__,
                                scipy=scipy.__version__,matplotlib=matplotlib.__version__))
    (OUT/"results.json").write_text(json.dumps(clean(result),indent=2,ensure_ascii=False,allow_nan=False)+"\n")
    for name, content in (("estimates.csv",estimates),("gene_comparisons.csv",comparisons),
                          ("stage_summary.csv",stage_summary),("sampling_summary.csv",simulation)):
        # The primary comparison has extra bootstrap fields.
        if name=="gene_comparisons.csv":
            keys = list(dict.fromkeys(k for r in content for k in r))
            content = [{k:r.get(k,"") for k in keys} for r in content]
        save_table(name,clean(content))
    save_table("bootstrap_draws.csv",(dict(replicate=i+1,log_mean=log_boot.bootstrap_distribution[i],
                   raw_mean=raw_boot.bootstrap_distribution[i],median=median_boot.bootstrap_distribution[i],
                   log_mean_advanced_minus_early=difference_boot.bootstrap_distribution[i]) for i in range(b)))
    save_table("secondary_tests.csv",[dict(test="two_proportions",statistic=z,p_raw=prop["pvalue"],p_holm=prop["p_holm"]),
                  dict(test="welch_anova",statistic=anova["f_welch"],p_raw=anova["p_welch"],p_holm=anova["p_holm"])])
    plt.rcParams.update({"font.size":10,"axes.spines.top":False,"axes.spines.right":False})
    fig,axes = plt.subplots(1,3,figsize=(10,3.1),layout="constrained")
    for ax,n,draws,s in zip(axes,cfg["simulation_sizes"],sampling_draws,simulation):
        ax.hist(draws,bins=40,density=True,color="#307296",alpha=.85)
        support=np.linspace(draws.min(),draws.max(),200)
        ax.plot(support,stats.norm.pdf(support,x.mean(),s["theoretical_se"]),color="#be5828")
        ax.axvline(x.mean(),ls="--",color="0.25")
        ax.set(title=f"n={n}, SE={s['simulated_se']:.3f}",xlabel="Mean MKI67 log2(FPKM-UQ + 1)",ylabel="Density",xlim=(2.2,3.75))
    savefig(fig,"01_sampling_distribution")
    fig,axes=plt.subplots(1,2,figsize=(9,3.4),layout="constrained")
    for ax,data,boot,label in zip(axes,(raw_x,x),(raw_boot,median_boot),("Raw-expression mean (FPKM-UQ)","Median log2(FPKM-UQ + 1)")):
        draws=boot.bootstrap_distribution
        ax.hist(draws,bins=45,color="#307296",alpha=.85,density=True)
        for bound in boot.confidence_interval:
            ax.axvline(bound,color="#be5828",ls="--")
        ax.set(xlabel=label,ylabel="Bootstrap density",title="Patient bootstrap: BCa 95% limits")
    savefig(fig,"02_bootstrap_intervals")
    fig,ax=plt.subplots(figsize=(7,3.5),layout="constrained")
    for i,r in enumerate(comparisons):
        ax.errorbar(r["difference"],i,xerr=[[r["difference"]-r["ci_low"]],[r["ci_high"]-r["difference"]]],fmt="o",capsize=4,color="#307296")
        ax.text(.98,i,f"BH p={r['p_bh']:.3g}",ha="right",va="center",transform=ax.get_yaxis_transform())
    ax.axvline(0,color="0.4",ls="--")
    ax.set(yticks=range(4),yticklabels=cfg["genes"],xlabel="Mean log2-expression difference: III-IV minus I-II",title="Marginal 95% Welch intervals; four-gene BH family")
    ax.invert_yaxis(); ax.margins(x=.35)
    savefig(fig,"03_gene_differences")
    fig,(left,right)=plt.subplots(1,2,figsize=(9,3.4),layout="constrained")
    left.boxplot(groups,tick_labels=[f"{s}\n(n={len(g)})" for s,g in zip(cfg["stages"],groups)],showmeans=True)
    left.set(xlabel="Pathological stage",ylabel="MKI67 log2(FPKM-UQ + 1)")
    for s,g in zip(cfg["stages"],groups):
        theoretical,ordered=stats.probplot(g,fit=False)
        right.plot(theoretical,(ordered-g.mean())/g.std(ddof=1),".",ms=3,label=s)
    right.plot([-3,3],[-3,3],"--",color="0.3")
    right.set(xlabel="Normal theoretical quantile",ylabel="Within-stage standardized expression",title="Q-Q diagnostic")
    right.legend(title="Stage",frameon=False)
    savefig(fig,"04_stage_diagnostics")
    fig,ax=plt.subplots(figsize=(6.5,3.3),layout="constrained")
    for i,(p,ci) in enumerate(zip(proportions,wilson)):
        ax.errorbar(i,p,yerr=[[p-ci.low],[ci.high-p]],fmt="o",capsize=5,color="#307296")
    ax.set(xticks=[0,1],xticklabels=[f"Above median\n{hits[0]}/{totals[0]}",f"At/below median\n{hits[1]}/{totals[1]}"],
           ylabel="Advanced-stage proportion (95% Wilson CI)",ylim=(.18,.33),xlim=(-.5,1.5))
    savefig(fig,"05_stage_proportions")
    print(json.dumps(clean(dict(genes=comparisons,anova=anova,proportions=prop,estimates=estimates,median=median_result)),indent=2))


if __name__ == "__main__":
    main()
