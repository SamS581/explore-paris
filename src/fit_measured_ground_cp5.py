"""Classified LiDAR terrain TIN, held-out point evaluation and physical edge gate.
Uses actual IGN ground-class points only, not photographic or inferred textures.
"""
import pathlib,json,hashlib,math,statistics,os
import numpy as np
from scipy.spatial import Delaunay
import terrace_cp2 as TC
ROOT=pathlib.Path(__file__).resolve().parents[1]
SFX='_05m' if os.environ.get('PARIS_GROUND_RES')=='0.5' else '';F=ROOT/'data'/f'lidar_trocadero_crop_cp5{SFX}_open.npz';D=np.load(F);A=D['local_xyz_m'].astype(np.float64);G=A[D['classification']==2]
meta=json.load(open(ROOT/'data'/f'lidar_trocadero_crop_cp5{SFX}_meta.json'));assert hashlib.sha256(F.read_bytes()).hexdigest()==meta['archive_sha256']
rng=np.random.default_rng(2905);ix=rng.permutation(len(G));n=int(len(G)*.2);held=G[ix[:n]];raw=G[ix[n:]]
# Aggregate very close returns robustly (the finest chosen 0.33m voxel). No smoothing across multiple levels.
def aggregate(points,step=.33):
 q=np.floor(points[:,:2]/step).astype(np.int64);keys=np.lexsort((q[:,1],q[:,0]));pts=points[keys];q=q[keys];breaks=np.r_[0,1+np.where(np.any(q[1:]!=q[:-1],axis=1))[0],len(q)]
 # If a column contains visibly different elevations, choose the robust local median only
 # for the ground surface definition, while source classified returns stay in original archive.
 return np.array([np.median(pts[a:b],axis=0)for a,b in zip(breaks,breaks[1:])])
V=aggregate(raw,.25 if SFX else .33);tri=Delaunay(V[:,:2]);faces=tri.simplices;v=V[faces];edges=np.roll(v,-1,axis=1)-v;length=np.linalg.norm(edges[:,:,:2],axis=2);maxedge=length.max(1);dz=np.ptp(v[:,:,2],axis=1);nvec=np.cross(v[:,1]-v[:,0],v[:,2]-v[:,0]);slope=np.linalg.norm(nvec[:,:2],axis=1)/np.maximum(1e-12,np.abs(nvec[:,2]));areas=.5*np.abs(nvec[:,2])
# Keep independently supported planar surfaces, but no stretched bridging faces between levels.
valid=(maxedge<=2.0)&(dz<=1.20)&(slope<=2.0)&(areas>1e-6)&~((maxedge>.9)&(dz>.8))
def sample(xy):
 xy=np.asarray(xy);fi=tri.find_simplex(xy);safe=np.maximum(fi,0);delta=xy-tri.transform[safe,2];b=np.einsum('nij,nj->ni',tri.transform[safe,:2],delta);w=np.column_stack([b,1-b.sum(1)]);z=(V[faces[safe],2]*w).sum(1);ok=(fi>=0)&valid[safe];return z,ok,slope[safe]
# Prior CP2 terrain field: exact source algorithm, not a rendered photo.
T=json.load(open(ROOT/'data'/'terrain_ign_open.json'));DET=json.load(open(ROOT/'data'/'terrain_detail_ign_open.json'));datum=T['anchors']['tower']['elevation_m']
def grid(p,Q):
 x,y=p;d=Q['step_m'];nx,ny=Q['nx'],Q['ny'];a=(x-Q['x0'])/d;b=(y-Q['y0'])/d
 if not(0<=a<=nx-1 and 0<=b<=ny-1):return None
 i,j=min(nx-2,int(a)),min(ny-2,int(b));u,v=a-i,b-j;Z=Q['z_m'];return ((1-u)*(1-v)*Z[j*nx+i]+u*(1-v)*Z[j*nx+i+1]+(1-u)*v*Z[(j+1)*nx+i]+u*v*Z[(j+1)*nx+i+1])-datum
def prior(p):
 z=grid(p,T)
 if z is None:z=0
 z=TC.ground_detail(p,z);q=grid(p,DET)
 if q is not None:
  d=DET['step_m'];x=(p[0]-DET['x0'])/d;y=(p[1]-DET['y0'])/d;w=min(1,min(x,y,DET['nx']-1-x,DET['ny']-1-y)/2);z=z*(1-w)+q*w
 return z
def metric(r):return {'count':int(len(r)),'median_abs_m':float(np.median(np.abs(r))),'mean_abs_m':float(np.mean(np.abs(r))),'p90_abs_m':float(np.quantile(np.abs(r),.9)),'p95_abs_m':float(np.quantile(np.abs(r),.95))}
zh,ok,sl=sample(held[:,:2]);base=np.array([prior(p)for p in held[:,:2]])
m0=metric(base[ok]-held[ok,2]);m1=metric(zh[ok]-held[ok,2])
# Use only the training TIN for evaluation and physical scene candidate, not refit against held points.
Fout=faces[valid].astype(np.int32);out=ROOT/'data'/f'lidar_ground_mesh_cp5{SFX}.npz';np.savez_compressed(out,vertices=V.astype(np.float32),faces=Fout)
# Measured surface at connector treads; these samples are independent from IGN
# 5m stair fits but airborne LiDAR cannot uniquely identify each individual riser.
routes=[];targets=[];model=[]
for st in TC.STAIRS:
 for i in range(st['modeled_step_count']):
  a,b,z=TC.tread_at(st,i);targets.append(tuple((x+y)/2 for x,y in zip(a,b)));model.append(z);routes.append(st['source'])
z,mask,sl=sample(targets);diff=np.array(model)-z;flight=[]
for name in sorted(set(routes)):
 rr=np.array(routes)==name;mk=rr&mask
 if not any(mk):continue
 flight.append({'source':name,'modeled_treads':int(rr.sum()),'measured_supported_centers':int(mk.sum()),'median_abs_m':float(np.median(np.abs(diff[mk]))),'max_abs_m':float(np.max(np.abs(diff[mk])))})
r={'source_crop_sha256':meta['archive_sha256'],'source_ground_points':len(G),'held_ground_points':len(held),'trained_raw_points':len(raw),'registered_training_vertices':len(V),'triangles_all':len(faces),'triangles_valid':len(Fout),'valid_projected_area_m2':float(areas[valid].sum()),'rejected_projected_area_m2':float(areas[~valid].sum()),'supported_held_count':int(ok.sum()),'supported_held_fraction':float(ok.mean()),'prior_rge_field_same_support':m0,'new_measured_tin_same_support':m1,'rules':'reject long edges >2m, height span >1.2m, slope>2, degenerate triangles, and long/abrupt spans >.9m horizontal and .8m height','stair_comparison':flight,'mesh_file':out.name,'mesh_sha256':hashlib.sha256(out.read_bytes()).hexdigest(),'limits':'20% source points held out from local TIN, not independent survey or photograph. Steep valid triangles may be physical slopes, not walkable. Airborne ground classification can omit wall/underside detail. Rejected holes remain explicit; no full-route replacement.'}
(ROOT/'proof'/f'lidar_ground_fit_cp5{SFX}.json').write_text(json.dumps(r,indent=2)+'\n')
print('actual source ground train/held',len(V),len(held),'valid triangles',len(Fout),'supported',int(ok.sum()),round(ok.mean(),4),'area',round(r['valid_projected_area_m2'],2))
print('prior',m0,'new',m1)
print('modeled stairs vs actual lidar',[(a['source'],a['measured_supported_centers'],round(a['median_abs_m'],3))for a in flight])
assert ok.mean()>.75 and m1['median_abs_m']<m0['median_abs_m']*.5
