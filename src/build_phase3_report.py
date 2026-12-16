"""Substitute verified JSON results into the Persian XeLaTeX report."""
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory

ROOT=Path(__file__).resolve().parents[1]


def main():
    r=json.loads((ROOT/"reports/phase3/results.json").read_text())
    values={}
    def add(prefix,data):
        for key,value in data.items():
            if isinstance(value,(float,int)):
                values[prefix+key]=str(value) if isinstance(value,int) else f"{value:.4f}"
    add("log_",r["estimates"][0]); add("raw_",r["estimates"][1]); add("med_",r["median"])
    add("main_",r["comparisons"][0]); add("prop_",r["proportions"]); add("anova_",r["anova"])
    for key in ("difference","ci_low","ci_high","overall_p","overall_low","overall_high","high_p","low_p"):
        values["pct_"+key]=f"{100*r['proportions'][key]:.2f}"
    values["eta_pct"]=f"{100*r['anova']['eta_squared']:.2f}"
    values["input_sha256"]=r["input_sha256"]
    values["software"]=", ".join(f"{k} {v}" for k,v in r["software"].items())
    def number(x): return f"{x:.4f}"
    def row(items): return " & ".join(items)+r" \\"+"\n"
    values["gene_rows"]="".join(row([r"\lr{"+g['gene']+"}"]+
                [r"\num{"+number(g[k])+"}" for k in ("difference","ci_low","ci_high","pvalue","p_bh","hedges_g")]) for g in r["comparisons"])
    values["stage_rows"]="".join(row([r"\lr{"+g['stage']+"}",str(g["n"])]+
                [r"\num{"+number(g[k])+"}" for k in ("mean","sd","ci_low","ci_high")]) for g in r["stage_summary"])
    values["simulation_rows"]="".join(row([str(g["sample_size"])]+
                [r"\num{"+number(g[k])+"}" for k in ("mean_of_means","simulated_se","theoretical_se")]) for g in r["simulation"])
    text=(ROOT/"reports/phase3/report_fa.tex").read_text()
    for key,value in values.items(): text=text.replace("@@"+key+"@@",value)
    unresolved=re.findall(r"@@[^@]+@@",text)
    if unresolved: raise ValueError(f"Unresolved report fields: {unresolved}")
    compiler=shutil.which("xelatex")
    if not compiler: raise SystemExit("Install XeLaTeX with xepersian.")
    with TemporaryDirectory(prefix="tcga-phase3-") as tmp:
        tex=Path(tmp)/"phase3.tex"; tex.write_text(text)
        for _ in range(2):
            run=subprocess.run([compiler,"-interaction=nonstopmode","-halt-on-error",f"-output-directory={tmp}",str(tex)],
                 cwd=ROOT,env=dict(os.environ,openin_any="p",openout_any="p"),capture_output=True,text=True)
            if run.returncode: raise SystemExit(run.stdout+run.stderr)
        (ROOT/"reports/phase3/build.log").write_text(run.stdout)
        shutil.copyfile(Path(tmp)/"phase3.pdf",ROOT/"reports/phase3.pdf")
    print("Built reports/phase3.pdf")


if __name__=="__main__": main()
