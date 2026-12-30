"""Source-geometry projected actual cornice ROI and frozen prior controls.
No source-photo pixel accuracy or post-hoc selection."""
import json,gzip,pathlib,numpy as np
from PIL import Image,ImageDraw
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof';D=R/'data';N=np.load(D/'right_palace_cornice_cp57.npz');B=json.load(open(F/'scene_audit_cp42.json'));J=json.load(gzip.open(F/'low_gap_actual_identity_cp48.json.gz','rt'));out={}
for k in ['right_palace_roof_translate2m','palace_glazing_center']:
 ff=[F/f'{k}_day_raw_cp{i}.png'for i in [56,57]]
 if not all(x.exists()for x in ff):continue
 a,b=[np.array(Image.open(x).convert('RGB')).astype(float)for x in ff]
 camera=next(q for q in B['camera_checks']if q['name']==k);p=np.array(camera['position_m']);f=np.array(camera['target_m'])-p;f/=np.linalg.norm(f);r=np.cross(f,[0,0,1]);r/=np.linalg.norm(r);u=np.cross(r,f);px=640*camera['lens_mm']/36.;v=N['vertices']-p;z=v@f;xy=np.c_[320+px*(v@r)/z,180-px*(v@u)/z]
 # Supersampled projected support mask; include pixel centers within actual
 # source projected candidate support, independent of raw pixel values.
 im=Image.new('L',(640*4,360*4),0);paint=ImageDraw.Draw(im)
 for face in N['faces']:paint.polygon([tuple(q*4)for q in xy[face]],fill=255)
 m=np.asarray(im)[2::4,2::4]>0;diff=abs(a-b);u0,v0=a[m],b[m]
 controls=[]
 for label in sorted({q['label']for q in J['cameras'][k]['records']}):
  pts=np.array([q['pixel_xy']for q in J['cameras'][k]['records']if q['label']==label]);x,y=pts.T;old,new=a[y,x],b[y,x];controls.append({'roi':label,'actual_mean_abs_delta_rgb8':float(abs(old-new).mean()),'cp56_below65':int((old.mean(1)<65).sum()),'cp57_below65':int((new.mean(1)<65).sum())})
 out[k]={'source_projected_cornice_pixels':int(m.sum()),'cp56_roi_mean_rgb8':float(u0.mean()),'cp57_roi_mean_rgb8':float(v0.mean()),'roi_mean_abs_rgb8_delta':float(abs(u0-v0).mean()),'roi_max_delta_gt5_pixels':int((abs(u0-v0).max(1)>5).sum()),'fixed_cp48_controls':controls,'whole_frame_mean_abs_rgb8_delta':float(diff.mean()),'whole_frame_pixels_max_delta_gt5':int((diff.max(2)>5).sum())}
(F/'cp57_actual_comparison.json').write_text(json.dumps({'matches':out,'limits':'Source projected geometric ROI and frozen actual controls, no photographic error claim. Visible shade and layered relief physically from geometry, material same as prior.'},indent=2)+'\n');print(json.dumps(out,indent=2))
