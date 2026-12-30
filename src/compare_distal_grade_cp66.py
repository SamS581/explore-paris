"""Actual CP62→CP66 two-view appearance and control comparison, not photo error."""
import json,pathlib,hashlib,numpy as np
from PIL import Image
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof'
REG={'distal_basin':{'right_strip':(285,210,640,246),'left_patch':(0,159,48,184),'right_control':(290,252,640,280),'left_control':(0,196,70,238)},'distal_basin_translate2m':{'right_strip':(285,195,640,234),'left_patch':(0,159,65,185),'right_control':(290,242,640,270),'left_control':(0,196,70,238)}}
O={}
for key,regions in REG.items():
 p=F/f'{key}_day_raw_candidate_cp62.png';q=F/f'{key}_day_raw_cp66.png';a=np.array(Image.open(p).convert('RGB'),float)/255;b=np.array(Image.open(q).convert('RGB'),float)/255;assert a.shape==b.shape==(360,640,3);m={}
 for n,xy in regions.items():
  x,y,u,v=xy;r=a[y:v,x:u];s=b[y:v,x:u];mask=r.mean(2)<45/255 if 'control' not in n else r.mean(2)>150/255;before=int((r.mean(2)<45/255).sum());after=int((s.mean(2)<45/255).sum());m[n]={'roi_xyxy':xy,'prior_dark_pixel_count_mean_RGB8_lt45':before,'candidate_dark_pixel_count_mean_RGB8_lt45':after,'prior_mask_mean_rgb':r[mask].mean(0).tolist(),'candidate_same_mask_mean_rgb':s[mask].mean(0).tolist(),'same_mask_mean_abs_RGB_change':float(abs(r-s)[mask].mean())}
 assert m['right_strip']['candidate_dark_pixel_count_mean_RGB8_lt45']<.015*m['right_strip']['prior_dark_pixel_count_mean_RGB8_lt45']
 assert m['right_control']['same_mask_mean_abs_RGB_change']<.02 and m['left_control']['same_mask_mean_abs_RGB_change']<.005
 j=json.load(open(F/f'scene_audit_{key}_cp66.json'));assert j['actual_all_912_predicted_first_hits_match'] and j['actual_cp62_catch_crest_and_controls_unchanged']==154 and j['actual_connector_route_417_unchanged']==417 and j['actual_changed_independently_source_requalified_controls']==294
 O[key]={'exact_baseline_raw':p.name,'baseline_sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'candidate_raw':q.name,'candidate_sha256':hashlib.sha256(q.read_bytes()).hexdigest(),'metrics':m,'all_physical_gates_passed':True}
O['selection']='Scoped optional right exterior terrain grade component, exact two views passed. CP62 prior preserved and CP2 main untouched; no claim photorealism. Left dark patch remains explicit. Material/sky/architecture unchanged. Threshold-dark pixel comparison is an appearance defect proxy, not source photographic error; geometry and independently qualified grades are validated separately.'
(F/'distal_vertex_grade_actual_pair_cp66.json').write_text(json.dumps(O,indent=2)+'\n')
