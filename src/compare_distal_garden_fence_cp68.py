"""Exact actual two-view source-mapped low fence comparison, not photo metric."""
import pathlib,json,hashlib,numpy as np,collections
from PIL import Image
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof'
out={}
for key in ('distal_basin','distal_basin_translate2m'):
 p=F/f'{key}_day_raw_cp67.png';q=F/f'{key}_day_raw_cp68.png';a=np.array(Image.open(p).convert('RGB'),float)/255;b=np.array(Image.open(q).convert('RGB'),float)/255;stats={}
 for n,(x,y,u,v)in {'new_fence_foreground':(235,195,640,355),'upper_control':(0,0,640,155),'left_control':(0,150,160,250)}.items():
  z=abs(a[y:v,x:u]-b[y:v,x:u]);stats[n]={'roi_xyxy':[x,y,u,v],'mean_RGB_delta':float(z.mean()),'pixels_mean_RGB_delta_gt_0_15':int((z.mean(2)>.15).sum())}
 assert stats['new_fence_foreground']['pixels_mean_RGB_delta_gt_0_15']>500 and stats['upper_control']['mean_RGB_delta']<.001 and stats['left_control']['mean_RGB_delta']<.001
 j=json.load(open(F/f'scene_audit_{key}_cp68.json'));assert j['actual_source_post_count']==9 and j['actual_source_line_count']==7 and j['actual_footprint_ground_contact_rays']==81 and len(j['actual_bar_ground_clearance_and_top_rays'])==65 and j['actual_old_154_basin_crest_controls_unchanged']==154 and j['actual_old_417_route_unchanged']==417 and j['actual_2_camera_clearance_unchanged']==2
 out[key]={'baseline_raw':p.name,'baseline_sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'candidate_raw':q.name,'candidate_sha256':hashlib.sha256(q.read_bytes()).hexdigest(),'actual_foreground_region_metrics':stats,'actual_old_frozen_ray_count_by_camera':{str(k):v for k,v in collections.Counter((r['camera'],r['status'])for r in j['actual_ray_records']).items()},'actual_physical_gates_passed':True}
out['selection']='Scoped optional actual low mapped enclosure. Two fixed matched views passed, documented incomplete source-supported spans only. Physical low single-bar style based on dated photographs, exact plan positions measured but heights/paint/diameters inferred. Surrounding lawn/paving/left defect and architecture remain schematic. CP67/66/62 preserved; main CP2 unchanged. No photorealism or safety-rated actual fence claim.'
(F/'distal_garden_fence_actual_pair_cp68.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
