"""Exact two-view actual source-class material comparison, not source photo error."""
import pathlib,json,gzip,hashlib,numpy as np
from PIL import Image
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof';D=R/'data';f=json.load(gzip.open(D/'corrected_lawn_material_clip_cp67.json.gz','rt'))['frozen_source_ray_classification'];out={}
for key in ('distal_basin','distal_basin_translate2m'):
 p=F/f'{key}_day_raw_cp66.png';q=F/f'{key}_day_raw_cp67.png';a=np.array(Image.open(p).convert('RGB'),float)/255;b=np.array(Image.open(q).convert('RGB'),float)/255;e={}
 for m in (True,False):
  rows=[r for r in f if r['camera']==key and r['candidate_lawn']==m];xy=np.array([r['pixel_xy']for r in rows]);x=a[xy[:,1],xy[:,0]];y=b[xy[:,1],xy[:,0]]
  e['source_lawn'if m else'unaffected']={'frozen_hit_count':len(rows),'source_requalified_bright_control_count':sum(r['control']for r in rows)if m else 0,'mean_abs_RGB_delta':float(abs(x-y).mean()),'p90_delta':float(np.quantile(abs(x-y).mean(1),.9)),'before_median_RGB':np.median(x,0).tolist(),'after_median_RGB':np.median(y,0).tolist(),'before_dark_count':int(sum(x.mean(1)<45/255)),'after_dark_count':int(sum(y.mean(1)<45/255))}
 assert e['source_lawn']['mean_abs_RGB_delta']>.05 and e['unaffected']['mean_abs_RGB_delta']<.004
 j=json.load(open(F/f'scene_audit_{key}_cp67.json'));assert j['actual_source_complete_CP66_geometry_preserved']and j['actual_912_original_hit_positions_unchanged_max_m']<.002 and j['actual_154_catch_crest_controls_unchanged']==154 and j['actual_417_connector_unchanged']==417
 out[key]={'source_raw':p.name,'source_sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'candidate_raw':q.name,'candidate_sha256':hashlib.sha256(q.read_bytes()).hexdigest(),'frozen_metrics':e,'actual_all_physical_gates_passed':True}
out['selection']='Scoped optional source-confirmed exterior lawn class only, both exact matched views passed. Current lawn remains flat/no blades, conservative border is schematic and surrounding pale surface/left residual remain. No photorealism or exact site-specific reflectance claim. CP66 prior preserved; CP2 main remains selected.'
(F/'corrected_lawn_actual_pair_cp67.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
