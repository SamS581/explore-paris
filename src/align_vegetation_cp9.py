"""Join municipal tree inventory with independently sampled measured canopy
occupancy. Seasonal leaf-scale geometry remains original visual inference."""
import pathlib,json,gzip,math
import numpy as np
from scipy.spatial import cKDTree
from acquire_terrain import to_xy
ROOT=pathlib.Path(__file__).resolve().parents[1]
M=json.load(gzip.open(ROOT/'data/paris_tree_inventory_cp5_odbl.json.gz','rt'))
A=np.load(ROOT/'data/lidar_trocadero_crop_cp5_05m_open.npz');B=np.load(ROOT/'data/lidar_fountain_crop_cp8_05m_open.npz')
G=np.load(ROOT/'data/lidar_joined_ground_cp8.npz')['vertices']
V0=A['local_xyz_m'][A['classification']==5];V1=B['local_xyz_m'][B['classification']==5]
d,_=cKDTree(V0).query(V1,workers=1);V=np.vstack([V0,V1[d>.005]]).astype(float)
R=json.load(open(ROOT/'proof/joined_ground_fit_cp8.json'))['crop_rectangles_scene_xy_m']
def in_crop(p,pad=0):return any(r[0]-pad<=p[0]<=r[2]+pad and r[1]-pad<=p[1]<=r[3]+pad for r in R)
trees=[]
for r in M['records']:
 h=r.get('hauteurenm')or 0;cc=r.get('circonferenceencm')or 0;p=r.get('geo_point_2d')
 if not p or h<=0 or cc<=0:continue
 x,y=to_xy(p['lon'],p['lat'])
 if not in_crop((x,y),10):continue
 trees.append({'idbase':r['idbase'],'xy_m':[x,y],'genus':r['genre'],'species':r['espece'],'inventory_height_m':h,'inventory_trunk_circumference_cm':cc,'within_crop':in_crop((x,y))})
tp=np.array([r['xy_m']for r in trees]);d,i=cKDTree(tp).query(V[:,:2]);ground=cKDTree(G[:,:2]);assigned=np.zeros(len(V),dtype=bool)
def voxels(Q,step=.75):
 if not len(Q):return []
 keys=np.floor(Q/step).astype(int);order=np.lexsort((keys[:,2],keys[:,1],keys[:,0]));keys=keys[order];Q=Q[order];breaks=np.r_[0,1+np.where(np.any(keys[1:]!=keys[:-1],axis=1))[0],len(keys)]
 return [{'center':np.median(Q[a:b],axis=0).tolist(),'support':int(b-a)}for a,b in zip(breaks,breaks[1:])]
result=[];held_total=0;held_supported=0
for j,r in enumerate(trees):
 x,y=r['xy_m'];height=r['inventory_height_m'];d0,ix=ground.query([x,y],k=8);z=float(np.median(G[ix,2]));r['ground_z_from_nearest_classified_points_m']=z;r['ground_nearest_distance_m']=float(d0[0]);limit=min(8,max(2,height*.47));mask=(i==j)&(d<=limit)&(V[:,2]>z+1.0)
 q=V[mask];r['assigned_high_vegetation_points']=len(q);r['canopy_qualified']=False;r['source_occupancy_voxels']=[]
 if len(q)>=25:
  rng=np.random.default_rng(int(r['idbase']));a=rng.permutation(len(q));nh=max(1,len(q)//5);hold,train=q[a[:nh]],q[a[nh:]]
  lo,hi=np.quantile(train,[.05,.95],axis=0);top=float(np.quantile(train[:,2],.98)-z);rad=np.maximum((hi[:2]-lo[:2])*.5,.35);offset=.5*(lo[:2]+hi[:2])-np.array([x,y])
  vv=voxels(train);centers=np.array([v['center']for v in vv]);err=cKDTree(centers).query(hold,workers=1)[0];support=float(np.mean(err<1.05))
  qualified=(.40*height<=top<=1.7*height and float(d0[0])<2 and float(np.linalg.norm(offset))<limit and support>.6)
  r.update(canopy_measured_05_95_bbox_m=[lo.tolist(),hi.tolist()],canopy_top_above_near_ground_m=top,measured_horizontal_radii_m=rad.tolist(),crown_offset_xy_m=offset.tolist(),canopy_qualified=qualified,source_train_points=len(train),source_reserved_points=len(hold),reserved_near_source_occupancy=support,source_occupancy_voxels=vv if qualified else [])
  if qualified and r['within_crop']:held_total+=len(hold);held_supported+=int((err<1.05).sum())
 if r['within_crop']:
  result.append(r)
  if r['canopy_qualified']:assigned|=mask
U=V[~assigned];vox=voxels(U,.75)
out={'sources':'City tree inventory ODbL; IGN LiDAR HD March 2023 class5 Licence Ouverte2.0; old/new overlap deduplicated','crop_rectangles_xy_m':R,'source_high_veg_points':len(V),'within_crop_tree_count':len(result),'qualified_measured_canopies':sum(r['canopy_qualified']for r in result),'qualified_reserved_points':held_total,'qualified_reserved_within_1_05m_occupancy':held_supported,'trees':result,'unassigned_high_veg_points':len(U),'unassigned_source_voxel_count':len(vox),'unassigned_source_voxels':vox,'limits':'Nearest municipal assignment provisional across source epoch. Train point occupancy and reserved nearest-neighbor corroboration preserve measured overall envelope, not actual per-leaf color/shape or concealed branch identity. Leaf scale and seasonal fullness visual inference; no exact tree reconstruction claim.'}
(ROOT/'data'/'measured_vegetation_cp9.json.gz').write_bytes(gzip.compress(json.dumps(out,separators=(',',':')).encode(),mtime=0))
proof={k:v for k,v in out.items()if k not in ('trees','unassigned_source_voxels')};proof['tree_summary']=[{k:v for k,v in r.items()if k!='source_occupancy_voxels'}for r in result]
(ROOT/'proof/vegetation_fit_cp9.json').write_text(json.dumps(proof,indent=2)+'\n')
print('municipal',len(result),'qualified',out['qualified_measured_canopies'],'held',held_supported,'/',held_total,'unassigned',len(vox))
