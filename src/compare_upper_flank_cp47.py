"""Exact CP42/47 wide matched render comparison on frozen original CP45 ROIs.
Reports black-gap lightening and control stability; not photographic error.
"""
import pathlib,json,gzip,numpy as np
from PIL import Image
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof';Q=json.load(gzip.open(F/'palace_void_actual_identity_cp45.json.gz','rt'))
A,B=[np.array(Image.open(F/f'palace_glazing_center_day_raw_cp{i}.png').convert('RGB')).astype(float)for i in [42,47]]
assert A.shape==B.shape==(360,640,3)
D=abs(B-A);r=[]
for label in ['left_dark','right_dark','central_control']:
 xy=np.array([p['pixel_xy']for p in Q['records']if p['label']==label]);x,y=xy.T;a,b=A[y,x],B[y,x]
 r.append({'label':label,'pixels':len(x),'cp42_mean_rgb8':float(a.mean()),'cp47_mean_rgb8':float(b.mean()),'cp42_below_65':int((a.mean(1)<65).sum()),'cp47_below_65':int((b.mean(1)<65).sum()),'mean_abs_delta_rgb8':float(abs(b-a).mean())})
out={'actual_fixed_rois':r,'whole_frame_mean_abs_delta_rgb8':float(D.mean()),'whole_frame_fraction_pixels_max_delta_gt5':float((D.max(2)>5).mean()),'limits':'Dark region recovery and stable bright reference controls. Not pixel-wise documentary photo comparison or absolute material reflectance. Visual review required.'}
(F/'cp47_actual_comparison.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
