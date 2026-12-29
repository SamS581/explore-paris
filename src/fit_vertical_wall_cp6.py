"""All-return source plane analysis of actual central Trocadéro retaining face.
Unclassified returns admitted only with independent planar consensus and photo context.
Do not fill face gaps between unobserved points.
"""
import pathlib,json,math,statistics
import numpy as np
from scipy.spatial import Delaunay
import terrace_cp2 as t
ROOT=pathlib.Path(__file__).resolve().parents[1];D=np.load(ROOT/'data/lidar_trocadero_crop_cp5_05m_open.npz');P=D['local_xyz_m'].astype(float);C=D['classification'];q=(P[:,:2]-np.array(t.A))@np.array([t.U,t.V]).T;s,c=q.T;z=P[:,2]
# Bounded ROI around mapped central retaining wall 1501601915; expanded
# along normal to detect actual plane rather than force inaccurate map center.
m=(c>=-25.5)&(c<=20.6)&(s>=6)&(s<=10)&(z>=14)&(z<=24.5)&np.isin(C,[1,2,6,65,67])
s0,c0,z0,C0=s[m],c[m],z[m],C[m]
X=np.column_stack([np.ones(m.sum()),c0,z0-20]);Y=s0;rng=np.random.default_rng(2906);I=rng.permutation(len(Y));held=I[:len(Y)//5];train=I[len(Y)//5:]
best=None
for i in range(2000):
 ix=rng.choice(train,3,replace=False)
 if np.linalg.matrix_rank(X[ix])<3:continue
 w=np.linalg.lstsq(X[ix],Y[ix],rcond=None)[0]
 if abs(w[1])>.12 or abs(w[2])>.25:continue
 r=np.abs(X[train]@w-Y[train]);n=(r<.15).sum();score=(int(n),-float(np.median(r[r<.15])))if n else (-1,0)
 if best is None or score>best[0]:best=(score,w)
w=best[1]
for j in range(4):
 r=np.abs(X[train]@w-Y[train]);ix=train[r<.15];w=np.linalg.lstsq(X[ix],Y[ix],rcond=None)[0]
def stats(I):
 r=np.abs(X[I]@w-Y[I]);mk=r<.15
 return {'candidates':len(I),'inliers':int(mk.sum()),'inlier_median_abs_station_m':float(np.median(r[mk])),'inlier_p90_abs_station_m':float(np.quantile(r[mk],.9)),'support_cross_m':[float(c0[I[mk]].min()),float(c0[I[mk]].max())],'support_z_m':[float(z0[I[mk]].min()),float(z0[I[mk]].max())]}
tr,ho=stats(train),stats(held)
assert tr['inliers']>=150 and ho['inliers']>=20 and ho['inlier_median_abs_station_m']<.08
# Measured crest, base and cap observations in separate source bands; do not
# infer hidden walls below or above actual face support. Preserve sector detail.
sectors=[]
for a in np.arange(-25,20,2.5):
 b=a+2.5;cm=(c>=a)&(c<=b);high=cm&(s>=2)&(s<=5)&(C==2);low=cm&(s>=10)&(s<=14)&(C==2)
 allface=cm&(np.abs(s-(w[0]+w[1]*c+w[2]*(z-20)))<.25)&np.isin(C,[1,2,6,65,67]);cap=allface&(z>=24.8)&(z<=26.4);face=allface&(z>=14)&(z<=24.5)
 rec={'cross_m':[float(a),float(b)],'upper_ground_source_count':int(high.sum()),'lower_ground_source_count':int(low.sum()),'upper_ground_median_rel_m':float(np.median(z[high]))if high.any()else None,'lower_ground_median_rel_m':float(np.median(z[low]))if low.any()else None,'cap_source_count':int(cap.sum()),'cap_source_median_rel_m':float(np.median(z[cap]))if cap.any()else None,'wall_face_source_count':int(face.sum()),'wall_face_z_range_m':[float(z[face].min()),float(z[face].max())]if face.any()else None}
 sectors.append(rec)
# Source-supported TIN on actual measured inlier positions, not continuous slab.
# Fit plane on only train; build candidate only train inliers, not refit on held.
r=np.abs(X[train]@w-Y[train]);ii=train[r<.15];uv=np.column_stack([c0[ii],z0[ii]]);_,ix=np.unique(np.round(uv/.08).astype(int),axis=0,return_index=True);uv=uv[ix];ii=ii[ix]
tri=Delaunay(uv).simplices;q2=uv[tri];e=np.linalg.norm(np.roll(q2,-1,axis=1)-q2,axis=2);d0=q2[:,1]-q2[:,0];d1=q2[:,2]-q2[:,0];area=.5*np.abs(d0[:,0]*d1[:,1]-d0[:,1]*d1[:,0]);valid=(e.max(1)<=2.25)&(area>.003)
world=np.array([(*t.xy(w[0]+w[1]*a+w[2]*(b-20),a),b)for a,b in uv],dtype=np.float32)
out=ROOT/'data'/'measured_central_wall_cp6.npz';np.savez_compressed(out,vertices=world,faces=tri[valid].astype(np.int32))
result={'source':'IGN LiDAR HD 0.5m bounded classified/all-return crop, Licence Ouverte 2.0; OSM mapped wall line only defines ROI (ODbL).','roi':'cross -25.5..20.6m, station 6..10m, rel Z14..24.5m','consensus_plane_station_coefficients':w.tolist(),'station_basis':'s=a+b*cross+d*(z-20)','support_class_histogram':{str(int(k)):int(v)for k,v in zip(*np.unique(C0,return_counts=True))},'train':tr,'reserved':ho,'source_crest_base_cap_sectors':sectors,'mesh_triangles':int(valid.sum()),'mesh_vertices':len(world),'mesh_supported_vertical_area_m2':float(area[valid].sum()),'limits':'Unclassified returns are not automatically wall; dominant near-vertical plane consensus from independent 20% reserved points, static photograph corroboration still required. Mesh only supported triangle patches, no unsupported wall completion or photo texture.'}
(ROOT/'proof'/'vertical_wall_fit_cp6.json').write_text(json.dumps(result,indent=2)+'\n')
print('actual dominant wall plane',w,'training',tr,'held',ho)
print('mesh',len(world),int(valid.sum()),'supported m2',result['mesh_supported_vertical_area_m2'])
for q in sectors:print(q['cross_m'],q['wall_face_source_count'],q['wall_face_z_range_m'],q['upper_ground_median_rel_m'],q['lower_ground_median_rel_m'],q['cap_source_median_rel_m'])
