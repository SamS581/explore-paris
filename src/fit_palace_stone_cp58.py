"""Documentary relative appearance, calibrated texture scale; NOT material identification."""
import json, pathlib, hashlib
from PIL import Image
import numpy as np
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';M=R/'materials';F=R/'proof'
W=np.array([.2126,.7152,.0722])
def linear(a):return np.where(a<=.04045,a/12.92,((a+.055)/1.055)**2.4)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
refs={r['file']:r for r in json.load(open(F/'cascade_reference_sources_cp35.json'))}
rois=json.load(open(D/'palace_glazing_material_cp44.json'))['regions']
out=[]
for r in rois:
 p=R/'references'/r['photo'];src=refs[p.name];assert sha(p)==src['sha256']
 a=np.asarray(Image.open(p).convert('RGB').crop(r['adjacent_stone_roi_xyxy']))/255
 l=linear(a);m=np.median(l,axis=(0,1));q=np.quantile(l@W,[.1,.5,.9])
 out.append({'photo':p.name,'source_sha256':sha(p),'license':src['license'],'author':src['author'],'source_page':src['source_page'],'side':r['side'],'split':r['split'],'roi_xyxy':r['adjacent_stone_roi_xyxy'],'samples':a.shape[0]*a.shape[1],'median_linear_rgb':m.tolist(),'relative_rgb_to_green':(m/m[1]).tolist(),'luma_p10_p50_p90':q.tolist()})
training=[r['relative_rgb_to_green'] for r in out if r['side']=='right'and r['split']=='train'];held=[r['relative_rgb_to_green'] for r in out if r['side']=='right'and r['split']=='held'];assert len(training)==2 and len(held)==1
# Neutralize half the weak warm training chroma towards a nominal neutral
# material; the shaded left visibly varies blue by pose, not intrinsic dye.
ratio=(np.median(training,axis=0)+1)/2
# Keep luminance anchored to the prior generic stone ramp, evaluated at
# the midpoint of its two stop colors (NOT calibrated absolute albedo).
prior=np.array([.38,.35,.29]);prior_mid=prior*(.6+1.28)/2
target=ratio*((prior_mid@W)/(ratio@W))
scan=json.load(open(M/'palace_stone_grain_source_cp58.json'))
for r in scan['files']:
 p=M/r['file'];assert sha(p)==r['sha256'];assert Image.open(p).size==(1024,1024)
diff=linear(np.asarray(Image.open(M/scan['files'][0]['file']).convert('RGB'))/255)
q=np.quantile(diff,[.1,.5,.9],axis=(0,1));gain=target/q[1]
# Source photo ranges include cast shadow and resolution variations; do not
# reproduce these as albedo. Restrained 22% map blend instead of sample matching.
blend=.22
p10=(1-blend)*target+blend*q[0]*gain;p90=(1-blend)*target+blend*q[2]*gain
O={'baseline_commit':'33992f28ee05593ede514dcc466a6e28788db42e','source_relative_regions':out,'right_training_relative_rgb_medians':np.median(training,axis=0).tolist(),'right_held_relative_rgb':held[0],'chosen_neutralized_relative_rgb':ratio.tolist(),'prior_nominal_base_rgb':prior.tolist(),'prior_ramp_midpoint_linear_rgb':prior_mid.tolist(),'prior_ramp_midpoint_luma':float(prior_mid@W),'scan_p10_p50_p90_linear_rgb':q.tolist(),'generic_target_linear_rgb':target.tolist(),'scan_linear_rgb_gain':gain.tolist(),'albedo_map_blend':blend,'mixed_scan_p10_p90_linear_rgb':[p10.tolist(),p90.tolist()],'generic_roughness_range':[.74,.89],'normal_strength':.18,'physical_tile_width_m':scan['physical_tile_width_m'],'source_manifest':'materials/palace_stone_grain_source_cp58.json','limits':'Three documentary poses from same day; source ROI color relative only, uncalibrated illumination and exposure. No absolute albedo estimate or specific stone identification. Held source is not a photo-matched render. Generic CC0 natural stone scan reduced in amplitude for comparatively smooth facade. No source image pixels in surface, no copied ornament, inscription, or artificial emission. Luminance anchored to prior nominal ramp midpoint; no exposure/illumination edits.'}
(D/'palace_stone_material_cp58.json').write_text(json.dumps(O,indent=2)+'\n')
print(json.dumps({k:O[k]for k in ('right_training_relative_rgb_medians','right_held_relative_rgb','generic_target_linear_rgb','prior_ramp_midpoint_luma','mixed_scan_p10_p90_linear_rgb')},indent=2))
