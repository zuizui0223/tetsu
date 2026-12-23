"""Verify the revised graphical evidence against archived numerical outputs.

Fig. 3 uses the unchanged 21 December figure ledger, whose underlying environment
Actions outputs are indexed in the archived result report and supplementary tables.
This audit verifies numerical transcription, not raw-source reconstruction.
"""
import json
from pathlib import Path
b=Path("docs/railway_edges")
def j(n): return json.loads((b/n).read_text())
L=j("hwi_paper_20261223_figure_ledger.json")
old=j("hwi_paper_20261221_figure_ledger.json")
r=j("hwi_537_partition_replay_verified.json")["effects"]
agb=j("hwi_537_partition_agb_replay_verified.json")["effects"]
scope=j("HWI_537_SCOPED_STATUS_SUCCESS_20261213.json")["models_original_covariates"]["scoped_both"]
line=j("hwi_lineage_20261220.json")
phy=j("hwi_phylo_20261220.json")
eco=j("hwi_behavior_20261218.json")["primary"]
freq=j("hwi_frequency_temporal_20261220.json")["main"]["panel"]
checks=[]
def ck(row, x, digits):
    vals=[x.get("estimate",x.get("value")), *x.get("interval95_approx",x.get("ci",[]))]
    assert all(abs(a-b)<=0.5*10**(-digits)+1e-10 for a,b in zip(row[1:4],vals)) and len(vals)==3,(row,vals)
    checks.append(row[0])
def e(x,k): return x[k]["active_minus_inactive"]
p=L["fig1"]["panels"]
for row,k in zip(p[0]["rows"],["g0_jaccard","g1_jaccard","low_minus_high"]): ck(row,e(r,k),4)
for row,x,k in zip(p[1]["rows"],[agb,scope,r,r],["low_minus_high","low_minus_high","balanced_difference","imbalance_difference"]): ck(row,e(x,k),4)
assert dict(L["fig1"]["counts"])==line["family"]["within"]["support"]["continents"]
checks.append("continental counts")
p=L["fig2"]["panels"]
for row,x in zip(p[0]["rows"],[line["family"]["within"]["fit"]["before"],line["family"]["within"]["fit"]["within"],line["genus"]["within"]["fit"]["within"],phy["baseline"]["fit"]["matched"]]): ck(row,x,5)
for row,k in zip(p[1]["rows"],["base","joint"]): ck(row,eco["fit"][k],5)
for row,k in zip(p[2]["rows"],["jaccnow","j2018_2022now","jcurrent"]): ck(row,freq["fit"][k],5)
for row,idx in zip(L["fig3"]["panels"][0]["rows"],[0,3,4,5]):
    assert row[1:4]==old["fig3"]["panels"][1]["rows"][idx][1:4]
    checks.append(row[0])
report=(b/"hwi_environment_direction_results_20261220_ja.md").read_text()
assert "p=.151" in report and "0.057" in report and "0.0410|0.02" in report and "0.0555|0.01" in report
assert [r[4] for r in L["fig3"]["panels"][0]["rows"]]==["—       —","0.020     0.151","—       —","0.010     0.057"]
checks.append("environment randomization probabilities")
print(json.dumps({"verified":checks,"scope":"archived source summaries and previous directional ledger; no raw refit"},indent=2))
