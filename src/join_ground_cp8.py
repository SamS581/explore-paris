"""Join two bounded same-flight source crops without reintroducing held old
points via overlap. Strict class-2 TIN and independent held points; temporary
upper enclosure excluded by class and explicit semantic region."""
import pathlib,json,hashlib
from scipy.spatial import cKDTree,Delaunay
import numpy as np
import terrace_cp2 as t
ROOT=pathlib.Path(__file__).resolve().parents[1]
A=np.load(ROOT/'data/lidar_trocadero_crop_cp5_05m_open.npz');B=np.load(ROOT/'data/lidar_fountain_crop_cp8_05m_open.npz')
old=A['local_xyz_m'][A['classification']==2].astype(float);new0=B['local_xyz_m'][B['classification']==2].astype(float)
# The same-flight elevated temporary-looking roof is well documented. A
# narrow, nearly level class-2 strip around rel6.5m lies under its footprint;
# main pool actual end floor only rel3.1/2.9m. Treat as suspected temporary
# stage, not permanent ground. Conservative bounded removal only.
st,cross=((new0[:,:2]-np.array(t.A))@np.array([t.U,t.V]).T).T
suspect=(st>=97)&(st<=183.7)&(cross>=-18.7)&(cross<=13.95)&(new0[:,2]>6)&(new0[:,2]<7.1)
new=new0[~suspect]

# Original source classes, same flight. Do not add *any* exact old-source
# coordinates (train or reserved), including matching old reserved points.
dist,idx=cKDTree(old).query(new,workers=1);new_unique=new[dist>.005]
rng=np.random.default_rng(2905);I=rng.permutation(len(old));n=int(len(old)*.2);oldhold=old[I[:n]];oldtrain=old[I[n:]]
rng=np.random.default_rng(8029);I=rng.permutation(len(new_unique));n=int(len(new_unique)*.2);newhold=new_unique[I[:n]];newtrain=new_unique[I[n:]]
assert cKDTree(oldhold).query(newtrain,workers=1)[0].min()>.005
raw=np.vstack([oldtrain,newtrain]);q=np.floor(raw[:,:2]/.25).astype(np.int64);keys=np.lexsort((q[:,1],q[:,0]));P=raw[keys];q=q[keys];breaks=np.r_[0,1+np.where(np.any(q[1:]!=q[:-1],axis=1))[0],len(q)]
V=np.array([np.median(P[a:b],axis=0)for a,b in zip(breaks,breaks[1:])]);tri=Delaunay(V[:,:2]);F=tri.simplices;v=V[F];edges=np.roll(v,-1,axis=1)-v;length=np.linalg.norm(edges[:,:,:2],axis=2);maxedge=length.max(1);dz=np.ptp(v[:,:,2],axis=1);nvec=np.cross(v[:,1]-v[:,0],v[:,2]-v[:,0]);slope=np.linalg.norm(nvec[:,:2],axis=1)/np.maximum(1e-12,np.abs(nvec[:,2]));area=.5*np.abs(nvec[:,2])
valid=(maxedge<=2)&(dz<=1.2)&(slope<=2)&(area>1e-6)&~((maxedge>.9)&(dz>.8))
def evaluate(P):
 fi=tri.find_simplex(P[:,:2]);safe=np.maximum(fi,0);delta=P[:,:2]-tri.transform[safe,2];a=np.einsum('nij,nj->ni',tri.transform[safe,:2],delta);w=np.column_stack([a,1-a.sum(1)]);zz=(V[F[safe],2]*w).sum(1);ok=(fi>=0)&valid[safe]
 e=abs(zz[ok]-P[ok,2]);return {'held_count':len(P),'supported_count':int(ok.sum()),'support_fraction':float(ok.mean()),'median_error_m':float(np.median(e)),'p95_error_m':float(np.quantile(e,.95))}
oldstat=evaluate(oldhold);newstat=evaluate(newhold)
assert oldstat['support_fraction']>.96 and newstat['support_fraction']>.90 and oldstat['median_error_m']<.025 and newstat['median_error_m']<.05
path=ROOT/'data/lidar_joined_ground_cp8.npz';np.savez_compressed(path,vertices=V.astype(np.float32),faces=F[valid].astype(np.int32))
# Measured crop bounding rectangles independently preserved; union only,
# no blanket rectangle cutting distant unrelated terrain.
bounds=[]
for d in [A,B]:
 p=d['local_xyz_m'];bounds.append([float(p[:,0].min()-.02),float(p[:,1].min()-.02),float(p[:,0].max()+.02),float(p[:,1].max()+.02)])
result={'old_class2_points':len(old),'new_class2_points':len(new0),'suspected_temporary_stage_class2_excluded':int(suspect.sum()),'stage_exclusion_roi':'station97..183.7,cross-18.7..13.95,rel z6..7.1; likely temporary stage, not verified identity','removed_new_matching_old':int((dist<=.005).sum()),'unique_new_points':len(new_unique),'old_held_original_split':oldstat,'new_unique_held':newstat,'train_vertices':len(V),'retained_triangles':int(valid.sum()),'retained_projected_area_m2':float(area[valid].sum()),'rejected_projected_area_m2':float(area[~valid].sum()),'crop_rectangles_scene_xy_m':bounds,'archive_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'limits':'Same-flight holdouts, not independent survey. No class6 roof, no bridge across absent terrain. Main basin temporary roof obscures actual floor; no ground inserted beneath it from this source.'}
(ROOT/'proof/joined_ground_fit_cp8.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
