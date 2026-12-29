"""Fit only separately supported source surfaces, keeping holes rather than invented solid mass."""
import json,pathlib
import numpy as np
from scipy.spatial import Delaunay
import terrace_cp2 as t
ROOT=pathlib.Path(__file__).resolve().parents[1]
d=np.load(ROOT/'data/lidar_trocadero_crop_cp5_05m_open.npz');p=d['local_xyz_m'].astype(float);cl=d['classification'];s,c=((p[:,:2]-t.A)@np.array([t.U,t.V]).T).T;z=p[:,2]
base=(c>-25.5)&(c<20.6)&np.isin(cl,[1,2,6,65,67])
main=np.array(json.loads((ROOT/'proof/vertical_wall_fit_cp6.json').read_text())['consensus_plane_station_coefficients'])
# Disjoint vertical candidates. No class or photographic assignment to glass/stone.
roi=base&(s>4)&(s<10.5)&(z>14)&(z<24.5)
S,C,Z=s[roi],c[roi],z[roi]
X=np.column_stack([np.ones(len(S)),C,Z-20]);Y=S
rng=np.random.default_rng(19822);idx=rng.permutation(len(Y));held,train=idx[:len(idx)//5],idx[len(idx)//5:]
def fit(X,Y,train,held,maxcross,maxheight,seed):
 r=np.random.default_rng(seed);best=None
 for j in range(1800):
  ii=r.choice(train,3,replace=False)
  if np.linalg.matrix_rank(X[ii])<3:continue
  w=np.linalg.lstsq(X[ii],Y[ii],rcond=None)[0]
  if abs(w[1])>maxcross or abs(w[2])>maxheight:continue
  error=np.abs(X[train]@w-Y[train]);n=int((error<.15).sum())
  if best is None or n>best[0]:best=(n,w)
 w=best[1]
 for j in range(5):
  error=np.abs(X[train]@w-Y[train]);ii=train[error<.15];w=np.linalg.lstsq(X[ii],Y[ii],rcond=None)[0]
 def stats(I):
  error=np.abs(X[I]@w-Y[I]);ok=error<.15
  return {'candidates':len(I),'inliers':int(ok.sum()),'median_m':float(np.median(error[ok])),'p90_m':float(np.quantile(error[ok],.9))}
 tr,ho=stats(train),stats(held);ii=train[np.abs(X[train]@w-Y[train])<.15]
 return w,ii,tr,ho
def mesh(uv,xyz,maxedge):
 _,i=np.unique(np.round(uv/.06).astype(int),axis=0,return_index=True);uv=uv[i];xyz=xyz[i]
 tri=Delaunay(uv).simplices;pts=uv[tri];edge=np.linalg.norm(np.roll(pts,-1,axis=1)-pts,axis=2)
 a,b=pts[:,1]-pts[:,0],pts[:,2]-pts[:,0];area=.5*np.abs(a[:,0]*b[:,1]-a[:,1]*b[:,0]);ok=(edge.max(1)<maxedge)&(area>.001)
 return xyz.astype(np.float32),tri[ok].astype(np.int32),float(area[ok].sum())
result={};arrays={}
train=train[np.abs(X[train]@main-Y[train])>.25];held=held[np.abs(X[held]@main-Y[held])>.25]
w,ii,tr,ho=fit(X,Y,train,held,.03,.10,1928)
uv=np.column_stack([C[ii],Z[ii]]);xyz=np.array([(*t.xy(a,b),h)for a,b,h in zip(X[ii]@w,C[ii],Z[ii])])
v,f,area=mesh(uv,xyz,1.65);result['recess_plane']={'coefficient_s_cross_z_minus20':w.tolist(),'train':tr,'reserved':ho,'triangle_count':len(f),'supported_area_m2':area,'material':'unknown; no glazing attribution or unsupported face inferred'}
assert ho['inliers']>=20 and ho['median_m']<.08
arrays.update(recess_vertices=v,recess_faces=f)
# Actual parapet cap, a distinct horizontal source plane. Width never exceeds observed train data.
roi=base&(s>5.5)&(s<9.6)&(z>25.5)&(z<26.25)
S,C,Z=s[roi],c[roi],z[roi];X=np.column_stack([np.ones(len(S)),C,S-7.5]);Y=Z
idx=rng.permutation(len(Y));held,train=idx[:len(idx)//5],idx[len(idx)//5:]
w,ii,tr,ho=fit(X,Y,train,held,.03,.25,1929)
uv=np.column_stack([C[ii],S[ii]]);xyz=np.array([(*t.xy(a,b),h)for a,b,h in zip(S[ii],C[ii],X[ii]@w)])
v,f,area=mesh(uv,xyz,.9)
result['cap_plane']={'coefficient_z_cross_s_minus7_5':w.tolist(),'train':tr,'reserved':ho,'triangle_count':len(f),'supported_area_m2':area,'station_range':list(map(float,[S[ii].min(),S[ii].max()]))}
assert ho['inliers']>=100 and ho['median_m']<.08
arrays.update(cap_vertices=v,cap_faces=f)
# Lower ledge is visible in real returns: only measured support, not an inferred full wall.
roi=base&(s>6.55)&(s<7.85)&(z>16.2)&(z<16.9)
S,C,Z=s[roi],c[roi],z[roi];X=np.column_stack([np.ones(len(S)),C,S-7.2]);Y=Z
idx=rng.permutation(len(Y));held,train=idx[:len(idx)//5],idx[len(idx)//5:]
w,ii,tr,ho=fit(X,Y,train,held,.05,.6,1930)
uv=np.column_stack([C[ii],S[ii]]);xyz=np.array([(*t.xy(a,b),h)for a,b,h in zip(S[ii],C[ii],X[ii]@w)])
v,f,area=mesh(uv,xyz,1.25)
result['lower_ledge']={'coefficient_z_cross_s_minus7_2':w.tolist(),'train':tr,'reserved':ho,'triangle_count':len(f),'supported_area_m2':area,'station_range':list(map(float,[S[ii].min(),S[ii].max()])),'limits':'source depth stripe, not confirmed architectural feature identity'}
assert ho['inliers']>=10 and ho['median_m']<.08
arrays.update(ledge_vertices=v,ledge_faces=f)
result['limitations']='The separate source consensus shows real depth layers and cap, but does not independently establish an uninterrupted wall or window identity. No unobserved triangles or photo pixels created. Point holdouts are spatial mixing from same flight, not independent survey.'
np.savez_compressed(ROOT/'data/measured_wall_secondary_cp6.npz',**arrays)
(ROOT/'proof/wall_secondary_fit_cp6.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
