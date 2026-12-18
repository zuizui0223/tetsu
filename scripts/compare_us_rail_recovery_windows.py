"""Reconstruct equal-block US rail vs background contrasts from US STB study artifacts.

Arguments: directory of the three source JSON members, destination JSON.
Input archive IDs and hashes are listed in the output. Estimates are in fractions.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.stats import t

SOURCES = {
    "stb_equal_window_turnover.json": [15469395969, "8c84db469196dfafd62adedd6c7a22d63e1b224f6332a9164d04639453eb9d77"],
    "stb_composition_recovery.json": [15465583439, "4380b088f308c20505d8491848c873431318f5bbbe40d301d920579aeeaa0451"],
    "stb_glcfcs30d.json": [15176922937, "01b4deb66a8b0ef06350da17ea0fec575a708bb2f3d4511eb728b42546d59163"],
}

def interval(values):
    avg = np.mean(values)
    margin = t.ppf(.975,len(values)-1)*np.std(values,ddof=1)/np.sqrt(len(values))
    return {"estimate":float(avg),"interval95":[float(avg-margin),float(avg+margin)]}

def main(folder, output):
    turnover, convergence, original = [json.loads((folder/name).read_bytes()) for name in SOURCES]
    assert turnover["prior_composition_sha256"] == SOURCES["stb_composition_recovery.json"][1]
    assert convergence["original_artifact_sha256"] == SOURCES["stb_glcfcs30d.json"][1]
    result={"archive_ids_zip_sha256":SOURCES,"pathways":{},"previous_pathway_match":original["primary_matched_comparison"]}
    for kind, blocks in turnover["anonymous_block_means"].items():
        effects=turnover["effects"][kind]
        def vector(key):
            values=np.array([row["values"][key] for row in blocks])
            stat=interval(values)
            assert np.allclose(stat["interval95"],effects[key]["interval95"],atol=1e-12,rtol=0)
            assert abs(stat["estimate"]-effects[key]["estimate"])<1e-12
            return values
        counts=sum(r["n_dockets"] for r in blocks)
        assert (counts,len(blocks))==((89,59) if kind=="abandoned" else (45,38))
        terms={}
        for metric in ("net","gross"):
            stem="turnover_full_"+metric+"_"
            excess={}
            for period in ("pre","post"):
                excess[period]=vector(stem+"near_"+period)-vector(stem+"background_"+period)
                terms[metric+"_"+period+"_excess"]=interval(excess[period])
            delta=excess["post"]-excess["pre"]
            assert np.allclose(delta,vector(stem+"paired_change"))
            terms[metric+"_change_in_excess"]=interval(delta)
        previous=convergence["effects"][kind]["all"]
        result["pathways"][kind]={"dockets":counts,"blocks":len(blocks),"near_minus_background":terms,"convergence":{k:previous["full_"+k] for k in ("baseline_distance","last_distance","total_span_minus_pre","near_component_span_minus_pre","background_component_span_minus_pre")}}
    output.write_text(json.dumps(result,indent=2,allow_nan=False),encoding="utf8")

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    main(args.folder,args.output)
