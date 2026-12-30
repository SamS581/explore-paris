"""Compare only matching native CP42/44 raw images in frozen approximate ROIs.
Existing documentary photographs are a relative reference, not view-matched pixel ground truth.
"""
from pathlib import Path
import json
import numpy as np
from PIL import Image
R=Path(__file__).resolve().parents[1]; P=R/'proof'
C={
 'right_palace_roof':{'right':([330,159,344,199],[312,159,324,199])},
 'palace_glazing_center':{'left':([212,164,218,187],[203,164,209,187]),'right':([441,151,447,183],[433,151,439,183])}
}
def lin(p):
    return np.where(p<=.04045,p/12.92,((p+.055)/1.055)**2.4)
def med(A,b):
    x,y,u,v=b
    return np.median(lin(A[y:v,x:u,:]/255.),axis=(0,1))
def ratio(A,b,s):
    L=np.array([.2126,.7152,.0722]);g=med(A,b);w=med(A,s)
    return {'median_linear_glass':g.tolist(),'median_linear_stone':w.tolist(),'relative_linear_luma':float((g@L)/(w@L))}
result={}
for camera,parts in C.items():
    pair=[P/f'{camera}_day_raw_cp{q}.png'for q in (42,44)]
    if not all(p.exists()for p in pair):continue
    A,B=[np.array(Image.open(p).convert('RGB')).astype(float)for p in pair]
    assert A.shape==B.shape==(360,640,3)
    D=abs(B-A)
    result[camera]={'actual_mean_abs_delta_rgb8':float(D.mean()),'actual_fraction_pixel_max_delta_gt5':float((D.max(axis=2)>5).mean()),'approximate_fixed_regions':{n:{'glazing_xyxy':g,'stone_xyxy':s,'cp42':ratio(A,g,s),'cp44':ratio(B,g,s)}for n,(g,s)in parts.items()}}
out={'actual_matched_views':result,'source_documentary_held_relative_linear_luma':{'right':.211,'left':.310},'limits':'Fixed approximate native render ROIs, relative luma only; independent source photograph view and lighting differ, no calibrated albedo or pixel-error claim.'}
(P/'cp44_actual_comparison.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
