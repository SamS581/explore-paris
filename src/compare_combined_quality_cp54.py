"""Exact matched CP53/CP54 views; source-luma references are documentary only.
Unrelated CP48 crack/bright controls retained for actual combined visual gate.
"""
from pathlib import Path
import numpy as np,json,gzip
from PIL import Image
R=Path(__file__).resolve().parents[1];F=R/'proof';J=json.load(gzip.open(F/'low_gap_actual_identity_cp48.json.gz','rt'))
REG={'palace_glazing_center':{'left':([212,164,218,187],[203,164,209,187]),'right':([441,151,447,183],[433,151,439,183])},'right_palace_roof_translate2m':{'right':([330,165,342,195],[312,165,324,195])}}
def lin(p):
 return np.where(p<=.04045,p/12.92,((p+.055)/1.055)**2.4)
def ratio(A,a,b):
 def med(q):
  x,y,u,v=q
  return np.median(lin(A[y:v,x:u]/255.),axis=(0,1))
 L=np.array([.2126,.7152,.0722]);return float((med(a)@L)/(med(b)@L))
out={}
for k,regions in REG.items():
 files=[F/f'{k}_day_raw_cp{i}.png'for i in (53,54)]
 if not all(f.exists()for f in files):continue
 a,b=[np.array(Image.open(f).convert('RGB')).astype(float)for f in files];assert a.shape==b.shape==(360,640,3)
 diff=abs(a-b);rows=[]
 for label in sorted({q['label']for q in J['cameras'][k]['records']}):
  xy=np.array([r['pixel_xy']for r in J['cameras'][k]['records']if r['label']==label]);x,y=xy.T;u,v=a[y,x],b[y,x]
  rows.append({'roi':label,'sample_count':len(x),'cp53_below65':int((u.mean(1)<65).sum()),'cp54_below65':int((v.mean(1)<65).sum()),'actual_mean_abs_rgb8_delta':float(abs(u-v).mean())})
 out[k]={'glass_stone_relative_linear_luma':{side:{'rois_xyxy':q,'cp53':ratio(a,*q),'cp54':ratio(b,*q),'documentary_held_relative_luma':.211 if side=='right'else .310}for side,q in regions.items()},'cp48_frozen_regions':rows,'whole_frame_mean_abs_rgb8_delta':float(diff.mean()),'whole_frame_pixels_max_delta_gt5':int((diff.max(2)>5).sum())}
Q={'actual_matches':out,'limits':'Fixed approximate glass/stone ROI relative luma; photographs not exact matched illumination/view or calibrated material. CP53 crack controls should remain stable; compare actual inspection. No global quality claim.'}
(F/'cp54_actual_comparison.json').write_text(json.dumps(Q,indent=2)+'\n');print(json.dumps(Q,indent=2))
