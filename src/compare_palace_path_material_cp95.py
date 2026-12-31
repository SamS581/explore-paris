"""CP95 raw-only matched visual scope metrics, not photo accuracy.
Uses exact frozen CP95 target pixels and CP92 unrelated material controls.
Relative chroma comparisons against single-photo source train/held; no
absolute luminance fit, no geometric or photometric correspondence claim.
"""
import pathlib,json,gzip,hashlib,argparse,numpy as np
from PIL import Image
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
P=argparse.ArgumentParser();P.add_argument('--camera',choices=('fixed','translated'),required=True);A=P.parse_args()
q=F/'palace_path_material_preflight_cp95.json.gz';assert sha(q)=='95aaa3da8c30dd6e2c1cc6c21fa847e3add694970040278f2c4c073864daafc6';J=json.load(gzip.open(q))
x=F/'palace_foreground_identity_cp92.json.gz';assert sha(x)=='6620ab33599a890e4ff739185da631ec82faf295468b895dfd7e1b780270912b';K=json.load(gzip.open(x))
base=F/f'left_palace_{A.camera}_candidate_day_raw_cp91.png';new=F/f'palace_path_{A.camera}_candidate_day_raw_cp95.png'
audit=F/f'palace_path_{A.camera}_candidate_audit_cp95.json';L=json.load(open(audit));assert L['source_CP95_preflight_sha256']==sha(q) and L['source_CP91_actual_raw_sha256']==sha(base)==J['source_raw_camera_hashes'][A.camera]['raw']
assert L['actual_target_before_after']=={'fixed':399,'translated':397}and L['actual_all_other_bindings_unchanged']==240
old=np.array(Image.open(base).convert('RGB'),float);candidate=np.array(Image.open(new).convert('RGB'),float);assert old.shape==candidate.shape==(360,640,3)
target=np.array([r['pixel_xy']for r in J['rows']if r['camera']==A.camera]);a=old[target[:,1],target[:,0]];b=candidate[target[:,1],target[:,0]]
crows=[r for r in K['rows']if r['camera']==A.camera and r['label']=='control'and r['actual_first'] and r['actual_first']['material']!='Mapped garden asphalt, scanned generic analogue'];pix=np.array([r['pixel_xy']for r in crows]);u=old[pix[:,1],pix[:,0]];v=candidate[pix[:,1],pix[:,0]]
def lin(x):x=x/255.;return np.where(x<=.04045,x/12.92,((x+.055)/1.055)**2.4)
def stat(x):
 y=lin(x);m=np.median(y,0);z=np.quantile(y.mean(1),[.1,.5,.9]);return {'median_srgb_255':np.median(x,0).tolist(),'relative_chroma_RG_BG':[float(m[0]/m[1]),float(m[2]/m[1])],'linear_display_relative_luma_p10_50_90':(z/z[1]).tolist()}
s0=stat(a);s1=stat(b);S=J['source_photo']['source_same_image_roi_stats'];t=np.median([[S[k]['R_G'],S[k]['B_G']]for k in ('road_train1','road_train2','road_train3')],0);h=np.array([S['road_held']['R_G'],S['road_held']['B_G']])
def e(s,z):return float(np.linalg.norm(np.array(s['relative_chroma_RG_BG'])-z))
d=abs(b-a);dv=abs(v-u)
O={'camera':A.camera,'base_raw_sha256':sha(base),'candidate_raw_sha256':sha(new),'actual_candidate_audit_sha256':sha(audit),'target_samples':len(target),'unrelated_material_control_samples':len(crows),'baseline':s0,'candidate':s1,'mean_abs_target_change_255':float(d.mean()),'target_pixel_max_channel_change_gt10_fraction':float((d.max(1)>10).mean()),'whole_frame_mean_abs_change_255':float(abs(candidate-old).mean()),'unrelated_control_mean_abs_change_255':float(dv.mean()),'unrelated_control_gt10_fraction':float((dv.max(1)>10).mean()),'source_sameimage_training_chroma':t.tolist(),'source_sameimage_held_chroma':h.tolist(),'baseline_training_relative_chroma_distance':e(s0,t),'candidate_training_relative_chroma_distance':e(s1,t),'baseline_sameimage_held_chroma_distance':e(s0,h),'candidate_sameimage_held_chroma_distance':e(s1,h),'limits':'Actual image comparison only, no aligned source-photo pixel measurement. Source relative chroma is lighting/WB dependent; actual variation is display-space contrast, not material roughness. Unrelated control rays may show small indirect illumination changes. Visual reviewer decides whether aggregate/path looks more credible; no automatic photorealism or selection claim.'}
(F/f'palace_path_{A.camera}_comparison_cp95.json').write_text(json.dumps(O,indent=2)+'\n')
print(json.dumps(O,indent=2))
