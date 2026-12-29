"""Central repeated pier evidence. Fit source geometry; verify independent
image pitch only, not a full camera calibration. No photo texture/artwork."""
import json,pathlib,hashlib
import numpy as np
from scipy.cluster.vq import kmeans2
from scipy.optimize import least_squares
import terrace_cp2 as t
ROOT=pathlib.Path(__file__).resolve().parents[1]
D=np.load(ROOT/'data/lidar_trocadero_crop_cp5_05m_open.npz');P=D['local_xyz_m'].astype(float);cl=D['classification'];s,c=((P[:,:2]-np.array(t.A))@np.array([t.U,t.V]).T).T;z=P[:,2]
m=(c>=-25.5)&(c<=20.6)&(s>=6)&(s<=10)&(z>=14)&(z<=24.5)&np.isin(cl,[1,2,6,65,67]);S,C,Z=s[m],c[m],z[m]
w=np.array(json.loads((ROOT/'proof/vertical_wall_fit_cp6.json').read_text())['consensus_plane_station_coefficients'])
r=np.abs(np.column_stack([np.ones(len(S)),C,Z-20])@w-S);I=np.random.default_rng(2906).permutation(len(S));held,train=I[:len(I)//5],I[len(I)//5:];T=train[r[train]<.15];H=held[r[held]<.15]
# Ten-separated vertical clusters, distinct from the intervening observed recess.
centers,_=kmeans2(C[T][Z[T]>17].reshape(-1,1),np.arange(-24,20,4.72).reshape(-1,1),minit='matrix',iter=60);centers=np.sort(centers.ravel())
assert len(centers)==10 and min(np.diff(centers))>4.3
def xyz(st,q,h):return (*t.xy(st,q),h)
def front(q,h):return w[0]+w[1]*q+w[2]*(h-20)
v=[];faces=[];piers=[];reserved_bounds=0;reserved_relaxed=0
# Distinct base source samples (excluded from initial plane fitting). Photo
# confirms piers touch lower paving; only extend to observed source when
# multiple returns at the pier face agree and at least one is reserved.
base_mask=(c>=-25.5)&(c<=20.6)&(z>=13.1)&(z<14)&(np.abs(w[0]+w[1]*c+w[2]*(z-20)-s)<.15)&np.isin(cl,[1,2,6,65,67])

def quad(ps):
 i=len(v);v.extend(ps);faces.append([i,i+1,i+2,i+3])
for c0 in centers:
 a=T[abs(C[T]-c0)<1.5];b=H[abs(C[H]-c0)<1.5]
 lo,hi=float(C[a].min()),float(C[a].max());zlo,zhi=float(Z[a].min()),float(Z[a].max())
 assert len(a)>=15 and len(b)>=1 and zhi-zlo>8 and 1.2<hi-lo<2.1
 # Face plane spans only observed training extrema; no vertical extension to
 # uncertain cap/base, although separate returns establish lower ground.
 B=np.flatnonzero(base_mask&(c>=lo)&(c<=hi))
 baseinfo={'observations':len(B),'selected':False};draw_zlo=zlo
 if len(B)>=3:
  perm=np.random.default_rng(round(c0*100+3000)).permutation(B);bh,bt=perm[:1],perm[1:]
  bz=float(np.median(z[bt]));berr=float(np.abs(z[bh]-bz)[0])
  if berr<.28:
   draw_zlo=bz;baseinfo.update(selected=True,training_points=len(bt),reserved_points=len(bh),base_m=bz,held_abs_z_m=berr)
 quad([xyz(front(q,h),q,h)for q,h in [(lo,draw_zlo),(hi,draw_zlo),(hi,zhi),(lo,zhi)]])
 sides=[]
 for edge in [lo,hi]:
  k=train[(abs(C[train]-edge)<.4)&(S[train]<8.5)&(S[train]>7.45)]
  kh=held[(abs(C[held]-edge)<.4)&(S[held]<8.5)&(S[held]>7.45)]
  # Source-observed edge depth and vertical bounds. Qualified side is a
  # physically bounded completion, not every part directly scanned.
  side={'edge_cross_m':edge,'source_points':len(k),'reserved_points':len(kh),'accepted':False}
  if len(k)>=5 and np.ptp(Z[k])>4 and len(kh)>=1:
   rear=float(S[k].min());zl=max(zlo,float(Z[k].min()));zh=min(zhi,float(Z[k].max()))
   if zh-zl>4 and front(edge,(zl+zh)/2)-rear>.25:
    quad([xyz(st,edge,h)for st,h in [(rear,zl),(front(edge,zl),zl),(front(edge,zh),zh),(rear,zh)]])
    side.update(accepted=True,rear_station_m=rear,z_range_m=[zl,zh])
  sides.append(side)
 outside=np.maximum.reduce([lo-C[b],C[b]-hi,zlo-Z[b],Z[b]-zhi,np.zeros(len(b))]);reserved_bounds+=int((outside<1e-9).sum());reserved_relaxed+=int((outside<.85).sum())
 piers.append({'center_cross_m':float(c0),'front_width_m':hi-lo,'front_cross_bounds':[lo,hi],'front_height_bounds_m':[zlo,zhi],'drawn_height_bounds_m':[draw_zlo,zhi],'base_extension':baseinfo,'training_face_points':len(a),'reserved_face_points':len(b),'reserved_outside_extent_m':list(map(float,outside)),'side_surfaces':sides})
# Independent CC BY 2.0 photograph, manual center of pier at upper façade edge.
# The crop is used for manual measurements only, not published or applied.
# Original 3000x2003, crop box x1750..2375 y700..920, display 2x.
photo=ROOT/'references/xiquinhosilva_56404_cc_by2.jpg'
u=np.array([114,233,351,467,587,705,824,943,1064,1199],dtype=float)
tr=np.array([0,2,4,5,7,9]);ho=np.array([1,3,6,8]);project=lambda a:(a[0]*centers+a[1])/(1+a[2]*centers)
a=least_squares(lambda a:project(a)[tr]-u[tr],[25,735,0]).x
err=np.abs(project(a)-u)
assert np.median(err[ho])<8
proof={'source_lidar':'IGN LiDAR HD, Licence Ouverte 2.0, March 2023, 0.5m bounded crop; same-flight independent point split from previous plane fit','source_photo':{'page':'https://commons.wikimedia.org/wiki/File:56404-Paris_-_37214785651.jpg','author':'xiquinhosilva','license':'CC BY 2.0','sha256':hashlib.sha256(photo.read_bytes()).hexdigest(),'crop_display_mapping':'original pixel crop (1750,700)-(2375,920), displayed at 2x for manual center annotations only','whole_photo_pose_claim':False,'photo_texture_used':False,'protected_reliefs_omitted':True,'explicitly_visible': 'ten structural piers, nine glazed bays, plain stone bands; no relief or sculpture reproduced','training_center_ids':tr.tolist(),'reserved_center_ids':ho.tolist(),'marked_x_display_px':u.tolist(),'predicted_x_display_px':project(a).tolist(),'training_median_px':float(np.median(err[tr])),'reserved_median_px':float(np.median(err[ho]))},'pier_centers_cross_m':centers.tolist(),'median_pier_spacing_m':float(np.median(np.diff(centers))),'piers':piers,'reserved_total_face_points':len(H),'reserved_within_exact_training_extent':reserved_bounds,'reserved_within_0_85m_training_extent':reserved_relaxed,'faces':len(faces),'limits':'Per-pier face extents derived only from training extrema; reserved point containment is not source survey accuracy. Edges admitted only when separate side evidence meets count/extent/holdout gates. Horizontal photo pitch tests 1D projection, not calibrated camera/world pose. Pier base extension only with separate actual near-plane base source evidence, photograph corroboration, and a reserved source check; no crest extension.'}
np.savez_compressed(ROOT/'data/measured_piers_cp6.npz',vertices=np.array(v,dtype=np.float32),faces=np.array(faces,dtype=np.int32))
(ROOT/'proof/pier_fit_cp6.json').write_text(json.dumps(proof,indent=2)+'\n')
print('pier spacing median',proof['median_pier_spacing_m'],'10 fronts +',len(faces)-10,'source-bounded side surfaces; held face within exact bounds',reserved_bounds,'of',len(H),'within .85m',reserved_relaxed,'photo reserved median px',np.median(err[ho]))
