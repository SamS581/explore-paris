"""Documentary relative appearance of each separate tall glazing band.
Generic dielectric/dark backing analogue; no inferred absolute albedo,
photo texture or exact reflectance claim.
"""
import pathlib,json,hashlib
import numpy as np
from PIL import Image
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof';M={q['file']:q for q in json.load(open(F/'cascade_reference_sources_cp35.json'))};L=np.array([.2126,.7152,.0722])
B={1:{'right':[(655,158,677,212),(641,158,648,212)],'left':[(268,158,289,211),(294,158,306,211)]},2:{'right':[(586,140,604,190),(609,140,618,190)],'left':[(241,133,257,187),(263,133,272,187)]},3:{'right':[(815,181,836,229),(843,181,852,229)],'left':[(492,191,508,239),(514,191,522,239)]}}
def med(im,q):
 x,y,X,Y=q;p=im[y:Y,x:X];v=np.where(p<=.04045,p/12.92,((p+.055)/1.055)**2.4);return np.median(p,(0,1)),np.median(v,(0,1)),(Y-y)*(X-x)
rows=[]
for i,regions in B.items():
 n=f'cascade_xiquinho_2017_0{i}_cp35_preview.jpg';p=R/'references'/n;assert hashlib.sha256(p.read_bytes()).hexdigest()==M[n]['sha256'];im=np.array(Image.open(p).convert('RGB'),float)/255
 for side,(g,s) in regions.items():
  gs,gl,gn=med(im,g);ss,sl,sn=med(im,s)
  rows.append({'photo':n,'side':side,'split':'held'if i==3 else 'train','glazing_roi_xyxy':g,'adjacent_stone_roi_xyxy':s,'glass_pixels':gn,'stone_pixels':sn,'median_glass_srgb':gs.tolist(),'median_stone_srgb':ss.tolist(),'relative_linear_rgb':(gl/sl).tolist(),'relative_linear_luma':float((gl@L)/(sl@L))})
held=[]
for side in ('right','left'):
 a=np.median([q['relative_linear_luma']for q in rows if q['side']==side and q['split']=='train']);b=next(q['relative_linear_luma']for q in rows if q['side']==side and q['split']=='held');assert abs(a-b)<.06
 held.append({'side':side,'train_median_relative_luma':float(a),'held_relative_luma':float(b),'absolute_delta':float(abs(a-b))})
# Glass is not diffuse pale stone; a low diffuse dark interior absorber
# and nonmetal dielectric reflection physically plausible as the simple
# existing closed building has no modeled transparent interior. Do not
# directly convert baked observed ratio into absolute albedo.
out={'source':'Three checksum-matched documentary photos, separate positions same capture day, side-specific nearby stone/central tall glass medians in linear RGB. Reflection, lighting and orientation differ, not calibrated reflectance; no texture/inscription copied.','regions':rows,'held_relative_validation':held,'current_generic_window':{'base_color':[.047,.071,.080],'metallic':.18,'roughness':.31},'proposed_generic_dark_dielectric':{'base_color':[.012,.023,.038],'metallic':0.,'roughness':.22,'ior':1.47,'specular_ior_level':.5,'transmission':0.},'material_basis':'A closed opaque dark-interior absorber with roughly normal dielectric Fresnel response and mild reflective roughness (surface analogue). Transmission intentionally zero as interior unmodeled; no false transparent holes. One physical material for both left/right, source relative appearance differences are lighting/view-dependent, no forced separate albedo.','actual_roi_predeclared':{'right_palace_roof':{'right':{'glass':[330,159,344,199],'stone':[312,159,324,199]}},'palace_glazing_center':{'left':{'glass':[212,164,218,187],'stone':[203,164,209,187]},'right':{'glass':[441,151,447,183],'stone':[433,151,439,183]}}},'scope':'Only cp42_right_glass and cp42_left_glass material binding; exact aperture/frame/roof/terrain geometry and native lighting unchanged. Diagnostic actual luma ratios are not matched photographic pixel errors.'}
(D/'palace_glazing_material_cp44.json').write_text(json.dumps(out,indent=2)+'\n');print(held)
