"""Relative documentary material appearance, not calibrated site reflectance.
Compare nearby same-facing visible stone faces in separate photo views.
Only aggregate linear RGB ratios; no source pixels transferred as textures.
"""
import pathlib,json,hashlib
import numpy as np
from PIL import Image
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
M={q['file']:q for q in json.load(open(F/'cascade_reference_sources_cp35.json'))}
# Plain-ish rectangular front-face regions avoiding sky/window/flagpole;
# medians robust to inscription tone and weathering, no artwork sampled as
# output texture. Coordinates are original 960x641 documentary previews.
boxes={1:((639,100,690,111),(629,118,704,138)),2:((568,88,616,99),(554,105,631,122)),3:((794,129,846,138),(779,145,861,165))}
lum=np.array([.2126,.7152,.0722])
def med(im,q):
 x,y,X,Y=q;p=im[y:Y,x:X];a=np.where(p<=.04045,p/12.92,((p+.055)/1.055)**2.4)
 return np.median(p,axis=(0,1)),np.median(a,axis=(0,1)),len(p.reshape(-1,3))
rows=[]
for i,(cap,base) in boxes.items():
 name=f'cascade_xiquinho_2017_0{i}_cp35_preview.jpg';path=R/'references'/name;assert hashlib.sha256(path.read_bytes()).hexdigest()==M[name]['sha256']
 im=np.array(Image.open(path).convert('RGB'),float)/255;assert im.shape==(641,960,3)
 cr,cl,cn=med(im,cap);br,bl,bn=med(im,base);r=cl/bl
 rows.append({'photo':name,'split':'held'if i==3 else 'train','source_sha256':M[name]['sha256'],'cap_roi_xyxy':list(cap),'lower_stone_roi_xyxy':list(base),'cap_samples':cn,'lower_samples':bn,'cap_median_srgb':cr.tolist(),'lower_stone_median_srgb':br.tolist(),'cap_over_lower_linear_rgb':r.tolist(),'cap_over_lower_linear_luma':float((cl@lum)/(bl@lum))})
train=np.median([q['cap_over_lower_linear_rgb']for q in rows if q['split']=='train'],axis=0)
held=rows[-1];heldratio=np.array(held['cap_over_lower_linear_rgb'])
base=np.array([.38,.35,.29]);candidate=base*train
heldpred=(np.array(held['lower_stone_median_srgb'])<=.04045)
h=np.array(held['lower_stone_median_srgb']);hl=np.where(h<=.04045,h/12.92,((h+.055)/1.055)**2.4)
pred=(hl*train)@lum/(hl@lum)
assert abs(pred-held['cap_over_lower_linear_luma'])<.06
out={'source':'Three documentarily separate CC BY 2.0 xiquinhosilva photographs (same day 2017) with same-front-facing cap and immediately below limestone sample regions. Source exact URLs, license, hashes in proof/cascade_reference_sources_cp35.json.','regions':rows,'training_relative_rgb_median':train.tolist(),'held_relative_rgb':heldratio.tolist(),'held_rgb_absolute_ratio_delta':abs(train-heldratio).tolist(),'held_linear_luma_predicted':float(pred),'held_linear_luma_observed':held['cap_over_lower_linear_luma'],'held_luma_delta':abs(float(pred)-held['cap_over_lower_linear_luma']),'existing_generic_palace_stone_albedo':base.tolist(),'candidate_generic_cap_albedo':candidate.tolist(),'candidate_properties':{'roughness':.89,'metallic':0.,'noise_scale':2.8,'bump_strength':.25,'bump_distance_m':.018},'scope':'Only existing CP40 top cap wall and raised rim objects, lower fascia and deck remain identical CP40 geometry/material/light. Reflectance ratio is inferred material analogue, not color-calibrated scan; source lighting, exposure and pose differ. No copied photographic textures/inscriptions.'}
(D/'right_roof_cap_material_cp43.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
