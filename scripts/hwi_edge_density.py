"""Use the pinned boundary measurement script from f5c77f92 on PYTHONPATH."""
import numpy as np
import measure_hwi_boundary_vegetation_continuity as base

def density(mask):
    # km per square km. Internal cell joins only, each adjoining pair counted once.
    return (np.count_nonzero(mask[1:]!=mask[:-1])+np.count_nonzero(mask[:,1:]!=mask[:,:-1]))*.01

old=base.patch_metrics
def metrics(arr,vertical):
    out=old(arr,vertical)
    if out is not None:
        out['woody']['edge_km_per_km2']=density(np.isin(arr,base.MASKS['woody']))
    return out

if __name__=='__main__':
    example=np.zeros((100,100),bool)
    assert density(example)==0
    example[:50]=True
    assert density(example)==density(~example)==1 and density(example.T)==1
    assert density(np.indices(example.shape).sum(0)%2)==198
    original_measure=base.measure
    def measure(*args):
        base.patch_metrics=metrics
        try:
            return original_measure(*args)
        finally:
            base.patch_metrics=old
    base.measure=measure
    base.main()
