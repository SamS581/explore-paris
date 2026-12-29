"""Adaptive same-level gap triangulation from original training points.
Conservative geometry and independent prior IGN evaluation; reject basin,
mapped retaining walls, source crop exterior, and temporary obstruction.
Test simulated spatially missing ground blocks, not just random points."""
import pathlib,json,math
import numpy as np
from scipy.spatial import cKDTree,Delaunay
from shapely.geometry import Polygon,box,LineString,Point
from shapely.ops import unary_union
import shapely
import terrace_cp2 as t
ROOT=pathlib.Path(__file__).resolve().parents[1]
A=np.load(ROOT/'data/lidar_trocadero_crop_cp5_05m_open.npz');B=np.load(ROOT/'data/lidar_fountain_crop_cp8_05m_open.npz')
old=A['local_xyz_m'][A['classification']==2].astype(float);new0=B['local_xyz_m'][B['classification']==2].astype(float)
st,cross=((new0[:,:2]-np.array(t.A))@np.array([t.U,t.V]).T).T
suspect=(st>=97)&(st<=183.7)&(cross>=-18.7)&(cross<=13.95)&(new0[:,2]>6)&(new0[:,2]<7.1);new=new0[~suspect]
d,_=cKDTree(old).query(new,workers=1);new=new[d>.005]
rng=np.random.default_rng(2905);I=rng.permutation(len(old));n=int(len(old)*.2);oldhold,oldtrain=old[I[:n]],old[I[n:]]
rng=np.random.default_rng(8029);I=rng.permutation(len(new));n=int(len(new)*.2);newhold,newtrain=new[I[:n]],new[I[n:]]
raw=np.vstack([oldtrain,newtrain]);q=np.floor(raw[:,:2]/.25).astype(np.int64);keys=np.lexsort((q[:,1],q[:,0]));P=raw[keys];q=q[keys];breaks=np.r_[0,1+np.where(np.any(q[1:]!=q[:-1],axis=1))[0],len(q)]
V=np.array([np.median(P[a:b],axis=0)for a,b in zip(breaks,breaks[1:])]);orig=np.load(ROOT/'data/lidar_joined_ground_cp8.npz')
assert np.array_equal(V.astype(np.float32),orig['vertices'])
# Fixed earlier official terrain grids, independent of held LiDAR samples.
T=json.load(open(ROOT/'data/terrain_ign_open.json'));DET=json.load(open(ROOT/'data/terrain_detail_ign_open.json'));datum=T['anchors']['tower']['elevation_m']
def grid(p,Q):
 x,y=p;d=Q['step_m'];nx,ny=Q['nx'],Q['ny'];a=(x-Q['x0'])/d;b=(y-Q['y0'])/d
 if not(0<=a<=nx-1 and 0<=b<=ny-1):return None
 i,j=min(nx-2,int(a)),min(ny-2,int(b));u,v=a-i,b-j;Z=Q['z_m'];return ((1-u)*(1-v)*Z[j*nx+i]+u*(1-v)*Z[j*nx+i+1]+(1-u)*v*Z[(j+1)*nx+i]+u*v*Z[(j+1)*nx+i+1])-datum
def prior(p):
 q=grid(p,T);q=t.ground_detail(p,q);d=grid(p,DET)
 if d is None:return q
 n,m=DET['nx'],DET['ny'];k=DET['step_m'];a=(p[0]-DET['x0'])/k;b=(p[1]-DET['y0'])/k;w=min(1,min(a,b,n-1-a,m-1-b)/2)
 return q*(1-w)+d*w
J=json.load(open(ROOT/'proof/joined_ground_fit_cp8.json'));crop=unary_union([box(*q)for q in J['crop_rectangles_scene_xy_m']])
# Exclude water, mapped retaining walls and likely temporary roof footprint;
# plus previous explicit inferred side fallback (no overlapping surfaces).
walls=[LineString(q['points_m']).buffer(.8)for q in t.DATA['walls']if q['kind']=='retaining_wall']
basins=[Polygon(q['ring_m']).buffer(.3)for q in t.BASIN_PLANES]
roof=Polygon([t.xy(s,c)for s,c in [(96.5,-19),(184.,-19),(184.,14.3),(96.5,14.3)]])
fallback=np.load(ROOT/'data/fountain_side_fallback_cp8.npz');FV=fallback['vertices'];FF=fallback['faces'];fb=unary_union([Polygon(FV[f,:2])for f in FF])
exclusion=unary_union(walls+basins+[roof,fb])
def build(V):
 tri=Delaunay(V[:,:2]);F=tri.simplices;Q=V[F];e=np.linalg.norm((np.roll(Q,-1,axis=1)-Q)[:,:,:2],axis=2);large=e.max(1);dz=np.ptp(Q[:,:,2],axis=1);n=np.cross(Q[:,1]-Q[:,0],Q[:,2]-Q[:,0]);slope=np.linalg.norm(n[:,:2],axis=1)/np.maximum(1e-12,abs(n[:,2]));area=.5*abs(n[:,2]);strict=(large<=2)&(dz<=1.2)&(slope<=2)&(area>1e-6)&~((large>.9)&(dz>.8))
 pre=(~strict)&(large<=6)&(dz<=.8)&(slope<=.4)&(area>.001)
 candidate=np.zeros(len(F),dtype=bool);rejected={'outside_crop_or_barrier':0,'prior_disagreement':0}
 for i in np.flatnonzero(pre):
  q=Q[i];poly=Polygon(q[:,:2])
  if not crop.covers(poly)or exclusion.intersects(poly):rejected['outside_crop_or_barrier']+=1;continue
  # Compare all three real training vertices, midpoint edge samples and
  # center with independent prior terrain, not only endpoint agreement.
  samples=np.vstack([q,(q+np.roll(q,-1,axis=0))/2,np.mean(q,axis=0)])
  err=np.array([abs(prior(p[:2])-p[2])for p in samples])
  if np.max(err)>.65 or np.median(err)>.4:rejected['prior_disagreement']+=1;continue
  candidate[i]=True
 return tri,F,strict,candidate,area,rejected
def evaluate(V,tri,F,strict,extra,P):
 idx=tri.find_simplex(P[:,:2]);safe=np.maximum(idx,0);d=P[:,:2]-tri.transform[safe,2];a=np.einsum('nij,nj->ni',tri.transform[safe,:2],d);w=np.column_stack([a,1-a.sum(1)]);z=(V[F[safe],2]*w).sum(1)
 result={}
 for name,mask in [('strict',(idx>=0)&strict[safe]),('extra_only',(idx>=0)&extra[safe]),('union',(idx>=0)&(strict|extra)[safe])]:
  e=abs(z[mask]-P[mask,2]);result[name]={'count':int(mask.sum()),'fraction':float(mask.mean()),'median_m':float(np.median(e))if len(e)else None,'p95_m':float(np.quantile(e,.95))if len(e)else None,'max_m':float(e.max())if len(e)else None}
 return result
tri,F,strict,extra,area,reject=build(V)
assert {tuple(q)for q in np.sort(F[strict],axis=1)}=={tuple(q)for q in np.sort(orig['faces'],axis=1)}
oldstat=evaluate(V,tri,F,strict,extra,oldhold);newstat=evaluate(V,tri,F,strict,extra,newhold)
# Spatial block tests: predeclared seed and radii 1.1,1.7,2.3 m; centers
# drawn from actual source vertices, no selection by outcome. Reject
# forbidden region and ensure separation, then remove all vertices in discs.
rng=np.random.default_rng(9029);centers=[];radii=[];removed=np.zeros(len(V),dtype=bool)
for ii in rng.permutation(len(V)):
 p=V[ii,:2];radius=[1.1,1.7,2.3][len(centers)%3]
 if not crop.contains(Point(*p).buffer(radius+2))or exclusion.intersects(Point(*p).buffer(radius+.2)):continue
 if any(np.linalg.norm(p-c)<8.0 for c in centers):continue
 d=np.linalg.norm(V[:,:2]-p,axis=1);mask=d<=radius
 if mask.sum()<10:continue
 centers.append(p.copy());radii.append(radius);removed|=mask
 if len(centers)==30:break
assert len(centers)==30
SV=V[~removed];SP=V[removed];stri,sF,ss,se,sa,sreject=build(SV)
spatial=evaluate(SV,stri,sF,ss,se,SP)
# Hard visual-relevant gate: only accept extension if spatial gap holdouts
# within newly accepted triangles show small error and old random holds safe.
assert spatial['extra_only']['count']>50 and spatial['extra_only']['median_m']<.15 and spatial['extra_only']['p95_m']<.5,spatial
for stat in [oldstat,newstat]:
 if stat['extra_only']['count']>5: assert stat['extra_only']['median_m']<.15 and stat['extra_only']['p95_m']<.5,stat
np.savez_compressed(ROOT/'data/adaptive_ground_gap_faces_cp9.npz',faces=F[extra].astype(np.int32))
result={'extra_candidate_triangles':int(extra.sum()),'extra_area_m2':float(area[extra].sum()),'rejected_prequalified':reject,'strict_base_faces_identical':True,'old_random_holdouts':oldstat,'new_random_holdouts':newstat,'spatial_block_holdouts':{'centers_xy_m':[list(map(float,p))for p in centers],'radii_m':radii,'removed_training_vertices':int(removed.sum()),'evaluation':spatial},'limits':'Extra triangulation from actual training vertices only; edge<=6m, span<=0.8m, slope<=0.4, every prior sample <=0.65m difference and median<=0.4. Exact crop containment, water/wall/temporary obstruction/side fallback exclusion. Does not reconstruct unsupported vertical cliffs or hidden under-roof ground. Spatial blocks are same-source synthetic occlusion validation, not independent survey.'}
(ROOT/'proof/adaptive_ground_gap_fit_cp9.json').write_text(json.dumps(result,indent=2)+'\n')
print('extra',result['extra_candidate_triangles'],result['extra_area_m2'],'rejected',reject,'old',oldstat['extra_only'],'new',newstat['extra_only'],'block',spatial)
