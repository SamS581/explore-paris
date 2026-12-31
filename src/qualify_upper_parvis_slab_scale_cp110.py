"""CP110 source-only physical cut slab finish and approximate scale.
No source pixel embedding, no precise mineral composition or surveyed joint
location. Two documentary views and nominal two-epoch source module size."""
import pathlib,json,hashlib
from PIL import Image
import numpy as np
from scipy.ndimage import map_coordinates
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof';REF=R/'references'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
src={'west_pavilion_eutouring_2016_cp101.jpg':'1acbf51dfe6a28bfa35e0728ce8a02c8c044c4a75a687c4a961d57bf9eda00c8','upper_parvis_vellut_2017_960.jpg':'9327eb0bfb904b78ebbec10bd322db847863b0da5584e0fd15bcfa7882e069a2','visible_palace_ground_context_ortho_2016-2020_cp106.jpg':'f497a32edb32caae480658eaa2db3dba022e7bdf85f7c036be79f5f0ba5c3b28','visible_palace_ground_context_ortho_2021-2023_cp106.jpg':'a4015081f2e11220c0d96c57058e4a481f481f2003060a6decaeb595a72fa52f'}
for n,h in src.items():assert sha(REF/n)==h
# Five unoccluded repeated NW field motifs, frozen actual source image
# coarse centers before fit. Source GSD requested0.2m, nominal not surveyed.
centers=[(250,78),(270,95),(250,115),(231,134),(269,133)]
rad=np.arange(5.,13.01,.25);t=np.linspace(-.65,.65,15)
def radial(im,c,deg):
 th=np.deg2rad(deg);R0=np.array([[np.cos(th),-np.sin(th)],[np.sin(th),np.cos(th)]])
 q=np.stack([np.tile(rad[:,None],(1,len(t))),rad[:,None]*t],axis=2);s=np.stack([q,q[:,:,[1,0]]*[-1,1],-q,q[:,:,[1,0]]*[1,-1]])
 x=s@R0.T+np.array(c);return np.median(map_coordinates(im,[x[...,1],x[...,0]],order=1,mode='nearest'),axis=2)
fits={}
for e in ('2016-2020','2021-2023'):
 im=np.asarray(Image.open(REF/f'visible_palace_ground_context_ortho_{e}_cp106.jpg').convert('RGB'),float)/255.
 im=im@np.array([.2126,.7152,.0722]);fs=[]
 for c in centers:
  best=None
  for dx in (-1,0,1):
   for dy in (-1,0,1):
    for a in (43,44,45,46,47):
     p=(c[0]+dx,c[1]+dy);side=radial(im,p,a);v=np.median(side,axis=0);g=np.diff(side,axis=1);gm=np.median(g,axis=0);coh=np.mean(g>0,axis=0)
     # Outer dark->light transition in source square, bounded radial range.
     r=rad[:-1]+.125;ok=(r>=6.5)&(r<=11.5)
     ii=np.flatnonzero(ok);j=ii[int(np.argmax((gm*coh)[ii]))];score=float(gm[j]*coh[j])
     if best is None or score>best['outer_transition_score']:
      best={'center_px':list(p),'angle_deg':a,'half_side_px':float(r[j]),'side_nominal_m':float(r[j]*.4),'outer_transition_score':score,'four_side_positive_fraction':float(coh[j])}
  fs.append(best)
 fits[e]=fs
widths={e:np.array([x['side_nominal_m']for x in ff])for e,ff in fits.items()}
diff=abs(widths['2016-2020']-widths['2021-2023'])
qual=np.array([all(fits[e][i]['outer_transition_score']>.008 and fits[e][i]['four_side_positive_fraction']>=.75 for e in fits) and diff[i]<=.6 for i in range(len(centers))])
source_gate=qual.sum()>=4
module=float(np.median(np.r_[widths['2016-2020'][qual],widths['2021-2023'][qual]]))if qual.any()else None
# Source 2016 photo manual independent square outer-edge corners read from
# original 960×720 image. Homography normalized unit square, source scale
# only from epoch motif sizes above, no photo or perspective pixels reused.
img=np.array([[351.,630.],[540.,630.],[554.,660.],[292.,660.]])
unit=np.array([[0,0],[1,0],[1,1],[0,1]],float)
A=[];b=[]
for (x,y),(u,v) in zip(img,unit):
 A.extend([[x,y,1,0,0,0,-u*x,-u*y],[0,0,0,x,y,1,-v*x,-v*y]]);b.extend([u,v])
h=np.r_[np.linalg.solve(np.array(A),np.array(b)),1.].reshape(3,3)
def project(q):
 s=np.c_[np.asarray(q),np.ones(len(q))]@h.T;return s[:,:2]/s[:,2,None]
# Visible narrow joints across adjacent same-plane pale corridor at y665;
# approximate digitization ±2px, not a new precise survey.
joints=np.array([[348,665],[383,665],[420,665],[453,665],[487,665],[521,665]],float)
w=np.linalg.norm(np.diff(project(joints),axis=0),axis=1)
photo16=(w*module).tolist()if module is not None else []
# Independent 2017 direct lookout source photo shows pale stone slabs with
# fine joints against broad dark stripe. Approximate same-row cross-band
# width vs pale joints, no exact motif association to earlier source.
# Use y1205 pale slab seams, stripe width at y1175 with local perspective
# scaling via corresponding adjacent same-row tile seams. Documentary ratio
# only; multiply CP107 observed .45–.50m broad band as representative context.
photo17={'pale_joint_row_y':1205,'pale_joint_x':[719,829,932],'dark_strip_row_y':1175,'dark_strip_edges_x':[638,777]}
ratio=float(np.median(np.diff(photo17['pale_joint_x']))/(photo17['dark_strip_edges_x'][1]-photo17['dark_strip_edges_x'][0]))
approx17=[ratio*.45,ratio*.50]
scale16=float(np.median(photo16))if photo16 else None
# Source material class: both independent photos actual visible broad
# low-relief pale cut slabs, cracks and narrow joints, not deep uneven
# cobblestone or actual mineral designation. Independent 2017 band ratio
# is contextual approximate scale; require agreement as prior, not survey.
gate=bool(source_gate and .25<=scale16<=.8 and .60<=ratio<=1.5 and abs(scale16-np.mean(approx17))<=.20 and max(photo16)-min(photo16)<=.20)
O={'source_refs_sha256':src,'source_ortho_frozen_center_hypotheses':centers,'epoch_module_fits':fits,'cross_epoch_side_differences_m':diff.tolist(),'qualified_module_slots':qual.tolist(),'source_nominal_motif_side_m':module,'documentary_2016_outer_square_px':img.tolist(),'documentary_2016_same_depth_joint_estimates_px':joints.tolist(),'documentary_2016_representative_slab_width_m':photo16,'documentary_2016_median_slab_width_m':scale16,'documentary_2017_relative_scale':photo17,'documentary_2017_slab_to_broad_stripe_ratio':ratio,'documentary_2017_contextual_width_m':approx17,'predeclared_representative_scale_gate':gate,'asset_prior':'Existing pavement_01 CC0 Rob Tuytel 1.5m physically scaled rough-hewn small tiles with deep joints. Candidate floor_tiles_04 CC0 Rob Tuytel 4m repeat smoother pale stone visually closer, provider calls marble but no actual Paris mineral claim. Native actual material/UV inspection and candidate asset physical per-tile repeat must qualify separately before any scene change.','limits':'Manual documentary approximate controls and nominal source GSD only, not independent survey. 2017 is a separate same-site relative scale/finish photo, exact broad stripe identity not established; .45-.50m stripe source is representative contextual prior, not actual measured photo scale. No photometric reflectance, no exact motifs, no photo pixels or artwork embedded. Source gate solely representative slab dimensions and finish.'}
(F/'upper_parvis_slab_source_scale_cp110.json').write_text(json.dumps(O,indent=2)+'\n')
print(json.dumps({k:v for k,v in O.items()if k!='epoch_module_fits'},indent=2))
