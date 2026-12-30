"""CP80 raw actual appearance comparison, not photometric reference error."""
import pathlib,json,gzip,hashlib,numpy as np
from PIL import Image
R=pathlib.Path(__file__).resolve().parents[1] if '__file__'in globals()and __file__!='<stdin>' else pathlib.Path('.');F=R/'proof'
A=F/'distal_basin_day_raw_cp71.png';B=F/'distal_basin_day_raw_cp80.png';M=json.load(open(F/'distal_tree_exact_removal_preflight_cp80.json'));Q=json.load(gzip.open(F/'distal_crown_identity_cp79.json.gz'));C=json.load(open(F/'scene_audit_distal_basin_cp80.json'));x=np.asarray(Image.open(A).convert('RGB'),float)/255.;y=np.asarray(Image.open(B).convert('RGB'),float)/255.;assert x.shape==y.shape==(360,640,3);delta=np.mean(abs(x-y),axis=2);gone={}
for t in M['records']:
 for k in ['leaf','trunk']:
  q=t[k];gone.setdefault(q['object'],set()).update(q['faces'])
sel=[];ctrl=[]
for r in Q['records']:
 h=r['first'];p=r['pixel_xy']
 if h and h['object'] in gone and h['face'] in gone[h['object']] and h['object']!='trunk':sel.append(p)
 else:ctrl.append(p)
assert len(sel)==68
def vals(p,a):
 q=np.array(p);return a[q[:,1],q[:,0]]
O={'baseline_raw_sha256':hashlib.sha256(A.read_bytes()).hexdigest(),'candidate_raw_sha256':hashlib.sha256(B.read_bytes()).hexdigest(),'same_camera_name':C['camera'],'source_selected_leaf_pixels':len(sel),'raw_cp79_other_sample_count':len(ctrl),'selected_raw_rgb_mean_abs_change':float(np.mean(vals(sel,delta))),'other_raw_green_sample_rgb_mean_abs_change':float(np.mean(vals(ctrl,delta))),'whole_raw_rgb_mean_abs_change':float(np.mean(delta)),'foreground_lower_160px_rgb_mean_abs_change':float(np.mean(delta[200:])),'upper_160px_rgb_mean_abs_change':float(np.mean(delta[:160])),'actual_809_first_hit_counts':C['actual_frozen_809_green_ray_counts'],'actual_417_route_and_head_clearance':C['actual_417_route_support_and_head_clearance'],'actual_912_foreground_rays_unchanged':C['actual_old_912_foreground_rays_unchanged'],'limits':'Matched exact synthetic raw comparison only; numeric changes not reference-photo error or realism measure. Upper canopy source height physically affects some previous sky/geometry occlusion. Lower geometry controls remain exact. Qualitative raw view inspection required.'}
print(json.dumps(O,separators=(',',':')))
