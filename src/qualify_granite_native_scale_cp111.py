"""CP111 native source diffuse tile-scale qualification only.
No asset correction, no exact mineral/reflectance, no material selection."""
import pathlib,json,hashlib
from PIL import Image
import numpy as np
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof';M=R/'materials'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
s=F/'upper_parvis_granite_analogue_manifest_cp111.json';assert sha(s)=='328f8ced71f5e84e7b36a532d0f344ee4be607ff0c65c05cc5b1c59479e17336'
a=json.load(open(s));assert a['provider_dimensions_mm']==[2000,2000] and a['initial_diffuse_only']
p=M/'granite_tile_04_diff_1k_cp111.jpg';assert sha(p)=='b9398f9d9a2b0aa66cb869bbcff4582a686f90aaefb1b03dea872db15369de61'
im=np.asarray(Image.open(p).convert('RGB'),float)/255.;assert im.shape==(1024,1024,3);lum=im@np.array([.2126,.7152,.0722])
# Actual visible grid approximate source centers from source preview before
# numerical refinement, not model fit. Strict local ±5px search, unchanged2m.
centers={'x':[98,303,507,712,917],'y':[204,409,614,819]}
out={}
for axis in ('x','y'):
 prof=np.median(lum,axis=0 if axis=='x'else 1);positions=[];widths=[];contrast=[]
 for k in centers[axis]:
  i=k-5+int(np.argmin(prof[k-5:k+6]));positions.append(i)
  bg=float(np.median(np.r_[prof[i-15:i-9],prof[i+9:i+15]]));low=float(prof[i]);thr=(bg+low)/2
  l=i;r=i
  while l>i-8 and prof[l-1]<=thr:l-=1
  while r<i+8 and prof[r+1]<=thr:r+=1
  widths.append((r-l+1)*2/1024);contrast.append(1-low/max(bg,1e-9))
 gap=np.diff(positions)*2/1024
 out[axis]={'frozen_approx_joint_centers_px':centers[axis],'actual_profile_min_joint_centers_px':positions,'spacing_m':gap.tolist(),'median_spacing_m':float(np.median(gap)),'joint_half_contrast_width_m':widths,'joint_relative_luminance_contrast':contrast}
gate=all(.30<=q['median_spacing_m']<=.65 and max(q['spacing_m'])-min(q['spacing_m'])<.03 and max(q['joint_half_contrast_width_m'])<=.020 for q in out.values())
O={'source_manifest_sha256':sha(s),'actual_diffuse_sha256':sha(p),'provider_native_repeat_m':2.,'native_joint_profiles':out,'native_scale_and_fine_joint_gate':bool(gate),'visual_finish_context':'Actual 1K diffuse shows regular cut square neutral brown-gray Natural stone grain, continuous thin joints; independent official provider daylight walkway reference shows low-relief pale-gray slabs. This is closer source slab scale/finish than rough-hewn pavers, but diffuse darker than Paris pale documentary and actual mineral unknown; unaltered optical visual comparison mandatory, no correction tint. Actual normal/rough not yet acquired.','limits':'Actual native diffuse source only, not exact Paris stone or scene visual gain, no scene mutation. No native tile-size rescale.'}
(F/'upper_parvis_granite_native_scale_cp111.json').write_text(json.dumps(O,indent=2)+'\n');print(json.dumps(O,indent=2))
