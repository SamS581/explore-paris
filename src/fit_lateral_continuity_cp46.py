"""Source-held lateral sloping retaining facade study, no Blender.
Mapped plan and direct wall returns + independent adjacent grades only;
not all observed regions qualify, no unsupported blanket wall.
"""
import json,pathlib,gzip
import numpy as np
from scipy.optimize import least_squares
import terrace_cp2 as T
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
L=np.load(D/'lidar_trocadero_crop_cp5_05m_open.npz');P=L['local_xyz_m'];cl=L['classification'];s,c=((P[:,:2]-T.A)@np.array([T.U,T.V]).T).T;z=P[:,2]
# Source exact PVP mapped front pair positive; negative has one rear
# alignment, actual CP7 measured front plane independently corroborates.
out=[];H=(np.floor(s/.5).astype(int)*13+np.floor((c+60)/.5).astype(int)*19)%5==0
for side,lo,hi,step in [('positive',21.1,43.35,1.5),('negative',-45.1,-25.65,1.)]:
 d=c-lo if side=='positive'else hi-c
 up=(c>=lo)&(c<=hi)&(s>=18.8)&(s<=19.8)&(cl==2)
 down=(c>=lo)&(c<=hi)&(s>=20.85)&(s<=21.8)&(cl==2)
 fun=lambda p,x:np.minimum(p[0]+p[1]*x,p[2])
 p=least_squares(lambda p:fun(p,d[up&~H])-z[up&~H],[14,.34,19.95],bounds=([12,.1,18],[16,.7,21]),loss='soft_l1',f_scale=.13).x
 eu=abs(fun(p,d[up&H])-z[up&H]);assert np.quantile(eu,.9)<.04
 X=[];Y=[];N=[]
 for a in np.arange(lo,hi,step):
  m=down&~H&(c>=a)&(c<min(a+step,hi))
  if m.sum()>=3:X.append(float(np.median(c[m])));Y.append(float(np.median(z[m])));N.append(int(m.sum()))
 high=fun(p,d);low=np.interp(c,X,Y);el=abs(low[down&H]-z[down&H]);assert np.quantile(el,.9)<.14
 line=(20.58-.07*d/(hi-lo))if side=='positive'else(20.612-.00574*c+.02027*(z-16))
 M=(c>=lo)&(c<=hi)&(abs(s-line)<.45)&(z>low+.20)&(z<high+.1)&(cl==1)
 A=np.column_stack([np.ones(len(c)),c-(lo+hi)/2,z-16]);H2=(np.floor((c+60)/.5).astype(int)*13+np.floor(z/.5).astype(int)*19)%5==0;tr=np.flatnonzero(M&~H2);he=np.flatnonzero(M&H2)
 rng=np.random.default_rng(420);best=None
 for i in range(1000):
  ix=rng.choice(tr,3,False);co=np.linalg.lstsq(A[ix],s[ix],rcond=None)[0]
  if abs(co[1])>.08 or abs(co[2])>.15:continue
  e=abs(A[tr]@co-s[tr]);n=(e<.15).sum()
  if best is None or n>best[0]:best=(n,co)
 _,co=best
 for i in range(3):
  m=abs(A[tr]@co-s[tr])<.15;co=np.linalg.lstsq(A[tr[m]],s[tr[m]],rcond=None)[0]
 et=abs(A[tr]@co-s[tr]);eh=abs(A[he]@co-s[he]);assert (eh<.15).mean()>.8
 sections=[]
 for a in np.arange(lo,hi,2):
  b=min(hi,a+2);aa=tr[(et<.15)&(c[tr]>=a)&(c[tr]<b)];bb=he[(eh<.15)&(c[he]>=a)&(c[he]<b)]
  mm=(c>=a)&(c<b);nom=float(np.median((high-low)[mm]));zspan=float(np.ptp(z[aa]))if len(aa) else 0
  good=len(aa)>=2 and len(bb)>=1 and zspan>=max(.35,.25*nom)
  sections.append({'cross_interval_m':[float(a),float(b)],'direct_train_in':len(aa),'direct_held_in':len(bb),'vertical_train_extent_m':zspan,'local_grade_drop_m':nom,'qualified':bool(good)})
 # No narrow isolated slots; only contiguous >=4m spans.
 spans=[];start=None
 for r in sections:
  a,b=r['cross_interval_m']
  if r['qualified']and start is None:start=a
  if not r['qualified']and start is not None:
   if a-start>=4:spans.append([start,a])
   start=None
 if start is not None and hi-start>=4:spans.append([start,hi])
 out.append({'side':side,'source_plan_ids':[4339939,4441517]if side=='positive'else[4710223],'source_front_basis':'PVP positive front wall line directly corroborated'if side=='positive'else'PVP mapped rear line is offset from actual surface; independent CP7 direct front plane serves candidate ROI only, newly fitted actual face used','upper_grade_model':'minimum(stair slope, high plateau)','upper_grade_coefficients':p.tolist(),'upper_train':int((up&~H).sum()),'upper_held':int((up&H).sum()),'upper_held_p90_m':float(np.quantile(eu,.9)),'lower_grade_knots_cross_z':list(zip(X,Y,N)),'lower_train':int((down&~H).sum()),'lower_held':int((down&H).sum()),'lower_held_p90_m':float(np.quantile(el,.9)),'face_plane_station_at_c_center_z16':co.tolist(),'face_center_cross_m':(lo+hi)/2,'face_train_candidates':len(tr),'face_train_inliers':int((et<.15).sum()),'face_held_candidates':len(he),'face_held_inliers':int((eh<.15).sum()),'face_all_held_p90_m':float(np.quantile(eh,.9)),'face_qualified_held_p90_m':float(np.quantile(eh[eh<.15],.9)),'source_sections':sections,'qualified_contiguous_spans_cross_m':spans,'length_qualified_m':sum(b-a for a,b in spans)})
j={'source':'CP5 actual classified/all-return IGN LiDAR HD Open Licence 2.0, CP21 PVP official wall lines ODbL. Independent source photo views show continuous sloped stair-side masonry walls.','source_spatial_holdout':'Frozen 0.5m XY blocks for upper/lower ground; separate 0.5m cross/height blocks for front surface. Same acquisition, not geodetic accuracy. Robust face inliers and unfiltered residual both reported.','sides':out,'limits':'Source study only; actual dark-pixel first-object diagnostic pending. No scene addition, no assumed exact parapet thickness or cap, no fill across failed sectors. A modeled face would be bounded by measured upper/lower adjacent grade and direct front support.'}
(F/'lateral_continuity_fit_cp46.json').write_text(json.dumps(j,indent=2)+'\n');print([(q['side'],q['upper_held_p90_m'],q['lower_held_p90_m'],q['face_train_inliers'],q['face_held_inliers'],q['qualified_contiguous_spans_cross_m'])for q in out])
