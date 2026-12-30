"""Compare exact previously fixed CP55 views with source-projected slot ROIs.
Upper visible section z37..lintel only; documentary shape is not pixel ground truth.
"""
import json,gzip,pathlib,numpy as np
from PIL import Image
from shapely.geometry import Polygon,Point
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof';D=R/'data';Q=json.load(open(D/'palace_flanking_recess_cp56.json'));B=json.load(open(F/'scene_audit_cp42.json'));J=json.load(gzip.open(F/'low_gap_actual_identity_cp48.json.gz','rt'));out={}
for k in ['right_palace_roof_translate2m','palace_glazing_center']:
 ff=[F/f'{k}_day_raw_cp{i}.png'for i in [55,56]]
 if not all(x.exists()for x in ff):continue
 a,b=[np.array(Image.open(x).convert('RGB')).astype(float)for x in ff]
 cam=next(q for q in B['camera_checks']if q['name']==k);p=np.array(cam['position_m']);f=np.array(cam['target_m'])-p;f/=np.linalg.norm(f);r=np.cross(f,[0,0,1]);r/=np.linalg.norm(r);u=np.cross(r,f);px=640*cam['lens_mm']/36.
 def proj(q):
  d=np.array(q)-p;zz=d@f;return [320+px*(d@r)/zz,180-px*(d@u)/zz]
 slots=[]
 for q in Q['slots']:
  aa,bb=q['outer_opening_xy_m'];lo=37.;hi=q['source_existing_central_lintel_rel_m'];poly=Polygon([proj([*x,z])for x,z in [(aa,lo),(bb,lo),(bb,hi),(aa,hi)]])
  bounds=poly.bounds;xy=np.array([(x,y)for y in range(int(bounds[1]),int(bounds[3])+1)for x in range(int(bounds[0]),int(bounds[2])+1)if poly.covers(Point(x+.5,y+.5))]);assert len(xy)>0;x,y=xy.T;old,new=a[y,x],b[y,x]
  slots.append({'side':q['side'],'source_projected_roi_polygon_px':list(poly.exterior.coords)[:-1],'sample_count':len(xy),'cp55_mean_rgb8':float(old.mean()),'cp56_mean_rgb8':float(new.mean()),'actual_mean_abs_delta_rgb8':float(abs(old-new).mean())})
 controls=[]
 for label in sorted({q['label']for q in J['cameras'][k]['records']}):
  xy=np.array([q['pixel_xy']for q in J['cameras'][k]['records']if q['label']==label]);x,y=xy.T;old,new=a[y,x],b[y,x];controls.append({'roi':label,'actual_mean_abs_delta_rgb8':float(abs(old-new).mean()),'cp55_below65':int((old.mean(1)<65).sum()),'cp56_below65':int((new.mean(1)<65).sum())})
 diff=abs(a-b);out[k]={'source_slot_upper_visible_regions':slots,'fixed_cp48_controls':controls,'whole_frame_mean_abs_rgb8_delta':float(diff.mean()),'whole_frame_pixels_max_delta_gt5':int((diff.max(2)>5).sum())}
(F/'cp56_actual_comparison.json').write_text(json.dumps({'matched_actuals':out,'limits':'Source-derived approximate camera-projected ROIs, not exact photo match. Source documented narrow dark slots, relative appearance only.'},indent=2)+'\n');print(json.dumps(out,indent=2))
