"""Narrow prior IGN RGE side-grade continuation in temporary-roof-shadowed
strips, exact clipped against actual joined LiDAR surface support. Never
reconstruct the missing center pool floor or claim fallback measured."""
import json,pathlib
import numpy as np
from scipy.spatial import cKDTree
from shapely.geometry import Polygon,Point,GeometryCollection,MultiPoint
from shapely.ops import unary_union,triangulate
import shapely
import terrace_cp2 as t
ROOT=pathlib.Path(__file__).resolve().parents[1]
T=json.load(open(ROOT/'data/terrain_ign_open.json'));DET=json.load(open(ROOT/'data/terrain_detail_ign_open.json'));datum=T['anchors']['tower']['elevation_m']
def grid(p,Q):
 x,y=p;d=Q['step_m'];nx,ny=Q['nx'],Q['ny'];a=(x-Q['x0'])/d;b=(y-Q['y0'])/d
 if not(0<=a<=nx-1 and 0<=b<=ny-1):return None
 i,j=min(nx-2,int(a)),min(ny-2,int(b));u,v=a-i,b-j;Z=Q['z_m'];return ((1-u)*(1-v)*Z[j*nx+i]+u*(1-v)*Z[j*nx+i+1]+(1-u)*v*Z[(j+1)*nx+i]+u*v*Z[(j+1)*nx+i+1])-datum
def pred(p):
 q=grid(p,T);q=t.ground_detail(p,q);d=grid(p,DET)
 if d is None:return q
 n,m=DET['nx'],DET['ny'];k=DET['step_m'];a=(p[0]-DET['x0'])/k;b=(p[1]-DET['y0'])/k;w=min(1,min(a,b,n-1-a,m-1-b)/2)
 return q*(1-w)+d*w
D=np.load(ROOT/'data/lidar_fountain_crop_cp8_05m_open.npz');P=D['local_xyz_m'].astype(float);cl=D['classification'];s,c=((P[:,:2]-t.A)@np.array([t.U,t.V]).T).T;z=P[:,2]
validation={}
for name,mask in [('left_outer',(s>100)&(s<176)&(c>-24)&(c<-19)),('right_outer',(s>100)&(s<176)&(c>14)&(c<21))]:
 I=np.flatnonzero(mask&(cl==2));e=np.array([pred(p)for p in P[I,:2]])-z[I]
 validation[name]={'source_points':len(e),'median_abs_prior_m':float(np.median(abs(e))),'p95_abs_prior_m':float(np.quantile(abs(e),.95)),'median_signed_prior_m':float(np.median(e))}
 assert validation[name]['median_abs_prior_m']<.5 and validation[name]['p95_abs_prior_m']<1.
M=np.load(ROOT/'data/lidar_joined_ground_cp8.npz');V=M['vertices'].astype(float);F=M['faces'];S=(V[:,:2]-t.A)@np.array([t.U,t.V]).T;tree=cKDTree(V[:,:2]);fcoords=S[F]
water=json.load(open(ROOT/'data/main_water_shape_cp8.json'));ring=Polygon(water['ring_xy_m']);left=water['station_cross_left_right'][1][1];right=water['station_cross_left_right'][1][2];wz=water['inferred_water_surface_rel_m']
vertices=[];faces=[];rows=[]
for name,q0,q1 in [('left',-20.5,left),('right',right,15.8)]:
 R=Polygon([t.xy(97.,q0),t.xy(180.,q0),t.xy(180.,q1),t.xy(97.,q1)]).difference(ring)
 mask=(fcoords[:,:,0].max(1)>=96.5)&(fcoords[:,:,0].min(1)<=180.5)&(fcoords[:,:,1].max(1)>=q0-.5)&(fcoords[:,:,1].min(1)<=q1+.5)
 clipped=[]
 for face in F[mask]:
  p=Polygon(V[face,:2]);p=p.intersection(R)
  if p.area>1e-8:clipped.append(p)
 existing=unary_union(clipped);hole=R.difference(existing)
 # Exact actual-support subtraction, then interior tessellation only in prior
 # source gap. Preserve all currently measured triangle coverage.
 gridpts=[]
 for st in np.arange(97.25,180,.65):
  for cr in np.arange(q0+.25,q1,.65):
   p=Point(t.xy(st,cr))
   if hole.contains(p):gridpts.append(p)
 ts=triangulate(GeometryCollection([hole,MultiPoint(gridpts)]))
 area=0.;count=0
 for tri in ts:
  if not hole.covers(tri) or tri.area<.005:continue
  xy=np.array(tri.exterior.coords)[:3];d,i=tree.query(xy,workers=1)
  zz=[]
  for p,dist,ii in zip(xy,d,i):
   fallback=pred(p);blend=max(0.,1-dist/.8)
   actual=V[ii,2];qz=fallback+(actual-fallback)*blend
   # Keep physically dry edge from dipping below inferred water surface.
   # Not raised where measured triangle meets; no new unobserved water.
   if dist>.3:qz=max(qz,wz+.09)
   zz.append(qz)
  if np.ptp(zz)>1.2 or max(np.linalg.norm(np.roll(xy,-1,axis=0)-xy,axis=1))>1.7:continue
  i0=len(vertices);vertices.extend(np.column_stack([xy,zz]));faces.append([i0,i0+1,i0+2]);area+=tri.area;count+=1
 rows.append({'strip':name,'crop_area_m2':float(R.area),'actual_source_overlap_area_m2':float(existing.area),'missing_area_m2':float(hole.area),'accepted_fallback_area_m2':area,'accepted_triangles':count})
np.savez_compressed(ROOT/'data/fountain_side_fallback_cp8.npz',vertices=np.asarray(vertices,dtype=np.float32),faces=np.asarray(faces,dtype=np.int32))
result={'prior_source_validation_outer_strips':validation,'fallback_strips':rows,'limits':'Only prior IGN elevation grid interpolation within narrow former temporary obstruction side strips, subtracting actual LiDAR triangle support exactly and blending within 0.8m of actual training vertices. Inferred water-level clearance applied only away from measured edge. This is not measured grade, and unqualified/seam holes remain. No center floor or temporary roof.'}
(ROOT/'proof/fountain_side_fallback_cp8.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
