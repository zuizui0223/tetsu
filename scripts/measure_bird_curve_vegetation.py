"""Classify vegetation alongside the same nine positions on every 5-km window."""
import numpy as np
import pandas as pd
from measure_bird_curve_terrain import work,cache
from sample_named_bird_rail_habitat import sample_pixels
if __name__=="__main__":
    xy=np.load(cache/"shape_samples.npz")["coords"]
    # 1/10 of the offset to 500 m gives approximately 50 m on each side.
    near=xy[:,:,[0]]+0.1*(xy[:,:,[2,3]]-xy[:,:,[0]])
    points=np.concatenate([near,xy[:,:,[2,3]]],axis=2)
    pix,n=sample_pixels(points,work/"named_rail_habitat_cache")
    out={}
    for label,r in (("near",pix[:,:,:2]),("outer",pix[:,:,2:])):
        ok=r!=0
        for field,classes in (("wood",[10,95]),("lowveg",[20,30,90,100])):
            out[label+field]=np.divide(np.isin(r,classes).sum((1,2)),ok.sum((1,2)),out=np.full(len(r),np.nan),where=ok.sum((1,2))>=12)
    pd.DataFrame(out).to_csv(cache/"along_vegetation.csv",index=False)
    print(n,len(pix))
