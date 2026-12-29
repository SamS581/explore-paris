"""One mapped side basin footprint with actual source floor. Fill only
existing TIN gaps where local floor observations support interpolation.
No water level inferred or arbitrary full basin fill."""
import json,pathlib,numpy as np
from scipy.spatial import cKDTree
from shapely import contains_xy
from shapely.geometry import Polygon
from shapely.ops import unary_union,triangulate
import terrace_cp2 as T
ROOT=pathlib.Path(__file__).resolve().parents[1];D=ROOT/'data';F=ROOT/'proof'
basin=next(r for r in T.BASIN_PLANES if r['source']=='way/79738438');outline=Polygon(basin['ring_m']);inner=outline.buffer(-.30)
A=np.load(D/'lidar_trocadero_crop_cp5_05m_open.npz');P=A['local_xyz_m'][A['classification']==2].astype(float)
q=P[contains_xy(inner,P[:,0],P[:,1])];sc=(q[:,:2]-T.A)@np.array([T.U,T.V]).T
# Fixed whole spatial blocks 1.5m, no hand-picked evaluation points. Floor
# robust train-only fit, evaluate all held points and explicitly label outliers.
split=((np.floor(sc[:,0]/1.5).astype(int)+3*np.floor(sc[:,1]/1.5).astype(int))%5==1)
tr=q[~split];he=q[split];o=np.median(tr[:,:2],axis=0)
X=np.column_stack([np.ones(len(tr)),tr[:,:2]-o]);w=np.linalg.lstsq(X,tr[:,2],rcond=None)[0]
for _ in range(4):
 e=abs(X@w-tr[:,2]);ok=e<.16;w=np.linalg.lstsq(X[ok],tr[ok,2],rcond=None)[0]
err=abs(np.column_stack([np.ones(len(he)),he[:,:2]-o])@w-he[:,2])
# Keep distinct actual high surfaces excluded, not overwrite with floor.
fitok=abs(X@w-tr[:,2])<=.12;tree=cKDTree(tr[fitok,:2]);assert np.median(err)<.04 and np.quantile(err,.9)<.14
# Existing terrain projection, all measured support retained (even high
# unknown fixtures). Do not place plane over ANY existing retained source.
M=np.load(D/'lidar_joined_ground_cp8.npz');V=M['vertices'];MF=np.concatenate([M['faces'],np.load(D/'adaptive_ground_gap_faces_cp9.npz')['faces']]);xyz=V[MF];lo,hi=np.array(inner.bounds[:2]),np.array(inner.bounds[2:])
m=np.all(xyz[:,:,:2].min(1)<hi,axis=1)&np.all(xyz[:,:,:2].max(1)>lo,axis=1)
polys=[Polygon(t[:,:2])for t in xyz[m]]
cover=unary_union([p.intersection(inner)for p in polys if p.is_valid and p.intersects(inner)])
gap=inner.difference(cover);parts=list(gap.geoms)if gap.geom_type in ('MultiPolygon','GeometryCollection')else[gap]
vv=[];ff=[];maxd=0;ar=0
for p in parts:
 if p.geom_type!='Polygon'or p.area<1e-9:continue
 for trp in triangulate(p):
  if not p.buffer(1e-8).covers(trp)or trp.area<1e-8:continue
  xy=np.array(trp.exterior.coords)[:3];probe=np.vstack([xy,xy.mean(0),(.5*(xy+np.roll(xy,1,axis=0)))])
  dist=tree.query(probe,workers=1)[0]
  if dist.max()>1.0:continue
  zz=np.column_stack([np.ones(3),xy-o])@w;idx=len(vv);vv.extend(np.column_stack([xy,zz]).tolist());ff.append([idx,idx+1,idx+2]);maxd=max(maxd,float(dist.max()));ar+=trp.area
out={'basin_source':basin['source'],'mapped_inner_area_m2':inner.area,'raw_interior_class2_count':len(q),'training_points':len(tr),'whole_block_held_points':len(he),'held_median_m':float(np.median(err)),'held_p90_m':float(np.quantile(err,.9)),'floor_plane_origin_xy':o.tolist(),'floor_plane_coefficients':w.tolist(),'existing_projection_area_m2':cover.area,'existing_uncovered_area_m2':gap.area,'qualified_gap_floor_area_m2':ar,'max_training_distance_m':maxd,'new_faces':len(ff),'remaining_hole_area_m2':gap.area-ar,'limits':'One mapped basin with direct floor source. Additional planar mineral floor visual only where nearby floor points support local gaps. No measured water level or functioning water/steps claim. Existing source triangles and any unknown raised surfaces remain untouched. No other basin extrapolation.'}
if ff:np.savez_compressed(D/'local_side_basin_floor_cp23.npz',vertices=np.array(vv,np.float32),faces=np.array(ff,np.int32))
(F/'local_side_basin_fit_cp23.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
