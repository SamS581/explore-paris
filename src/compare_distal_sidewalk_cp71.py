"""Matched CP68/CP71 raw render diagnostics; source class target, not photo MAE."""
import pathlib,json,gzip,numpy as np
from PIL import Image
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof';D=R/'data'
J=json.load(gzip.open(D/'distal_sidewalk_source_cp71.json.gz','rt'));Q=json.load(gzip.open(F/'distal_road_identity_cp69.json.gz','rt'));T={(r['camera'],tuple(r['pixel_xy']))for r in J['exact_actual_source_targets']}
res={}
for c in ('distal_basin','distal_basin_translate2m'):
 a=F/f'{c}_day_raw_cp68.png';b=F/f'{c}_day_raw_cp71.png'
 if not b.exists():continue
 X=np.array(Image.open(a).convert('RGB'),float)/255.;Y=np.array(Image.open(b).convert('RGB'),float)/255.;delta=np.abs(Y-X).mean(2);assert X.shape==Y.shape==(360,640,3)
 out={}
 for label in ('source_visible_sidewalk','other_ground','fence','broad_upper_control'):
  if label=='broad_upper_control':
   vals=delta[:160,:];x=X[:160,:];y=Y[:160,:]
  else:
   pos=[]
   for r in Q['cameras'][c]['pixels']:
    key=(c,tuple(r['pixel_xy']));isf=(r['object']or'').startswith('cp68_low_garden')
    z=key in T if label=='source_visible_sidewalk'else isf if label=='fence'else key not in T and not isf
    if z:pos.append(r['pixel_xy'])
   xx,yy=np.array(pos).T;vals=delta[yy,xx];x=X[yy,xx];y=Y[yy,xx]
  out[label]={'n':int(vals.size),'mean_abs_rgb_delta':float(vals.mean()),'p90_abs_rgb_delta':float(np.quantile(vals,.9)),'baseline_rgb_median':np.median(x.reshape(-1,3),axis=0).tolist(),'candidate_rgb_median':np.median(y.reshape(-1,3),axis=0).tolist()}
 res[c]=out
(F/'distal_sidewalk_actual_comparison_cp71.json').write_text(json.dumps({'actual_matched':res,'limits':'Source polygon target and controls, not reference-photo error. Shading interreflection changes near geometry are plausible; upper control indicates unrelated render drift. Visual review required.'},indent=2)+'\n');print(res)
