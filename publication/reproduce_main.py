"""Recalculate the reported point estimates from the supplied analysis-unit measurements.
Run from any directory with Python 3.11, NumPy, pandas, and SciPy.
"""
import sys
import numpy as np
import pandas as pd
from results_reader import read_results
from scipy.stats import spearmanr
from pathlib import Path
from itertools import product
p=Path(__file__).resolve().parent
def units(file): return pd.read_csv(p/"analysis_units"/(file+".csv"))
def zmean(frame, label="rho"):
    v=frame[[label,"study"]].dropna().copy()
    v[label]=np.arctanh(np.clip(v[label],-.99999,.99999))
    return np.tanh(v.groupby("study")[label].mean().mean())
def check(name,actual,reference,tolerance=5e-8):
    assert np.isfinite(actual) and abs(actual-reference)<tolerance, (name,actual,reference)
    print(f"{name:49s} {actual: .6f}")
w=p
atlas=units("atlas_rna")
tab=read_results(w,"Atlas primary")
for target in ["inflammatory","resident_associated"]:
    for m,label in [("base","base"),("C1Q","C1Q_adjusted"),("full","expanded")]:
        sub=atlas[(atlas.target==target)&(atlas.model==m)]
        ref=tab[(tab.program==target)&(tab.endpoint=="HLAII")&(tab.model==label)].iloc[0]
        assert len(sub)==ref.n_patients==51 and sub.study.nunique()==9
        check(f"Atlas / {target} / {m}",zmean(sub),ref.estimate)
cv=units("heldout").groupby(["study","model"]).r2.mean().groupby("model").mean()
held=read_results(w,"Held-out").query("endpoint == 'HLAII'").set_index("quantity").estimate
for name in ["M0","M1","M1_F","M1_I","M2"]:
    if name in cv.index and name in held:check(f"Held-out / {name}",cv[name],held[name])
both=[x for x in cv.index if x in ["M2","M1_both","M1_FI","M1_F_I"]]
assert len(both)==1, cv.index
for model,official in [("M1_F","FOLR2_programme_added"),("M1_I","inflammatory_programme_added"),(both[0],"both_programmes_added")]:
    check("Held-out increment / "+model,cv[model]-cv.M1,held[official])
state=read_results(w,"Patient state estimates").query("target == 'inflammatory' and endpoint == 'HLAII'").rename(columns={"study_id":"study"})
out=read_results(w,"State paired differences")
for (source,pop),g in state.groupby(["source","population"]):
    for frame in (["GEO_all","clinical_concordant"] if source=="GSE302903" else ["all"]):
        sub=g if frame!="clinical_concordant" else g[g.donor_id!="T3"]
        for support in ["all_supported","multiple_supported"]:
            keep=sub.dropna(subset=["A","B","C"])
            if support=="multiple_supported":keep=keep[keep.n_states>=2]
            row=out.query("source==@source and population==@pop and analysis_set==@frame and support==@support and endpoint=='HLAII' and target=='inflammatory'").iloc[0]
            assert len(keep)==row.patients
            check(f"{source}/{pop}/{frame}/{support} C−B",zmean(keep,"C")-zmean(keep,"B"),row.C_minus_B)
            if source!="Atlas" and pop=="strict_monocyte_marker_low" and support=="all_supported":
                sheet="GSE294300" if source=="GSE294300" else ("GSE302903 GEO" if frame=="GEO_all" else "GSE302903 listed")
                ext=read_results(w,sheet).query("population==@pop and target=='inflammatory' and endpoint=='HLAII' and model=='expanded'").iloc[0]
                check("External full / "+sheet,zmean(sub,"A"),ext.estimate)
spatial=units("spatial")
for condition,ref in [("primary",2.555932827311318),("overlap_before",2.206486869875733),("overlap_after",1.0935190233288603),("invasive_front",.2086619039196332)]:
    vals=spatial[spatial.analysis==condition].groupby("person").pp.mean()
    check("T-cell percentage points / "+condition,vals.mean(),ref)
    if condition=="overlap_after":
        vectors=np.asarray(list(product([-1,1],repeat=len(vals))))
        pv=(np.abs(vectors@vals.values/len(vals))>=abs(vals.mean())-1e-12).mean()
        check("Two-sided patient sign-flip / overlap_after",pv,.0635,.00005)
cl=units("treatment");tab=read_results(w,"Clinical correlations")
for sample,g in [("all20",cl),("common10",cl[cl.adequate_both])]:
    effect=spearmanr(g.whole,g.regression).statistic-spearmanr(g.lineage,g.regression).statistic
    ref=tab.query("population==@sample and endpoint=='heterodimer' and quantity=='whole_minus_lineage'").iloc[0]
    check("Dependent correlations / "+sample,effect,ref.estimate)
print("All checks passed. Confidence intervals, multiplicity families and refit scripts are in the indexed data and methods.")
