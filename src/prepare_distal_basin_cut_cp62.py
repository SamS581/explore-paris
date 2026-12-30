"""Plan/height-limited exact CP61 local terrain clip and unsupported floor.
Keep every known low source plane, no fill beyond permanent municipal edge.
"""
import pathlib,json,gzip,hashlib,math
import numpy as np
import shapely
from shapely.geometry import Polygon,box
from shapely.ops import unary_union
import terrace_cp2 as T
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
J=json.load(open(D/'distal_basin_fit_cp62.json'));sf=D/'actual_distal_basin_mesh_cp62.json.gz';Q=json.load(gzip.open(sf,'rt'));terrain=Q['objects']['IGN terrain, 25 m grid, ground datum at tower'];center=np.array(J['center_sc_m'])
assert terrain['total_faces']==363922
R0=J['candidate_inner_water_boundary_radius_m'];R1=J['candidate_outer_inner_lip_radius_m'];R2=J['outer_catch_inner_radius_m'];R3=J['outer_catch_outer_radius_m'];smin=178.344
# All plan polygons generated from same exact concentric source center and
# sampled arcs, then cut by actual municipal side returns. No beyond edge.
def poly(rad):
 th=np.linspace(-math.pi/2,math.pi/2,161);sc=np.column_stack([center[0]+rad*np.cos(th),center[1]+rad*np.sin(th)])
 return Polygon(sc).intersection(box(smin,center[1]-30,center[0]+30,center[1]+30))
def world(g):
 from shapely.ops import transform
 return transform(lambda s,c,z=None:(T.A[0]+np.asarray(s)*T.U[0]+np.asarray(c)*T.V[0],T.A[1]+np.asarray(s)*T.U[1]+np.asarray(c)*T.V[1]),g)
p0,p1,p2,p3=[world(poly(r))for r in (R0,R1,R2,R3)];lip=p1.difference(p0);core=p2.difference(p1);outerrim=p3.difference(p2)
assert core.area>250 and core.is_valid
thresholds=[(lip,J['municipal_source']['main_side_return_crest_z_m']-.02,'inner_lip'),(core,J['candidate_inferred_catch_water_z_m']-.02,'catch_water'),(outerrim,J['municipal_source']['outer_crest_fit_z_m']-.02,'outer_crest')]
def high_subpoly(V,z):
 arr=[]
 for a,b in zip(V,np.roll(V,-1,axis=0)):
  ai=a[2]>z;bi=b[2]>z
  if ai:arr.append(a[:2])
  if ai!=bi:
   d=(z-a[2])/(b[2]-a[2]);arr.append((a+(b-a)*d)[:2])
 if len(arr)<3:return Polygon()
 p=Polygon(arr);return p if p.is_valid else p.buffer(0)
def triangulate(p):
 if p.is_empty:return []
 out=[]
 for b in shapely.get_parts(shapely.constrained_delaunay_triangles(p)):
  if b.geom_type=='Polygon' and b.area>1e-8 and shapely.covers(p,b):out.append(np.asarray(b.exterior.coords)[:3,:2])
 return out
removed=[];res=[];covered=[];split_area_error=[];areas={k:0. for _,_,k in thresholds};total_area=0.
for f in terrain['local_faces']:
 V=np.array(f['xyz']);P0=Polygon(V[:,:2])
 if P0.area<1e-9 or not P0.is_valid:continue
 if not P0.intersects(p3):continue
 cuts=[]
 for zone,z,k in thresholds:
  if V[:,2].max()<=z or not P0.intersects(zone):continue
  h=high_subpoly(V,z)
  if h.is_empty:continue
  c=h.intersection(zone)
  if c.area<1e-7:continue
  areas[k]+=c.area;cuts.append(c)
 keep=P0
 if cuts:
  c=unary_union(cuts);keep=P0.difference(c)
  if c.area>1e-6:
   removed.append(f['face_id']);total_area+=c.area;tri=triangulate(keep)
   err=abs(sum(Polygon(a).area for a in tri)-keep.area);split_area_error.append(err);assert err<.001,(f['face_id'],err)
   a=np.c_[V[:,:2],np.ones(3)];coef=np.linalg.solve(a,V[:,2])
   for v in tri:
    if np.linalg.det(np.c_[v,np.ones(3)])*np.linalg.det(np.c_[V[:,:2],np.ones(3)])<0:v=v[[0,2,1]]
    res.append({'parent_face_id':f['face_id'],'xyz':np.c_[v,np.c_[v,np.ones(3)]@coef].tolist()})
 # Existing retained terrain projected coverage in floor. No overlap backing
 # added where that exact source surface remains, including genuine low points.
 c=keep.intersection(core)
 if c.area>1e-8:covered.append(c)
cover=unary_union(covered).intersection(core);gap=core.difference(cover);floortri=triangulate(gap)
floor_area=sum(Polygon(a).area for a in floortri);assert abs(floor_area-gap.area)<.01
# New water surface exact source-derived annulus, floor only unsupported.
watertri=triangulate(core);assert abs(sum(Polygon(a).area for a in watertri)-core.area)<.01
# Main pool distal missing coverage only, preserve original polygon and
# all its water except tiny overdraw concealed by new rounded lip.
old=Polygon(json.load(open(D/'main_water_shape_cp8.json'))['ring_xy_m']);main_gap=p0.difference(old)
maintri=triangulate(main_gap);oldover=old.intersection(p3).difference(p1)
assert oldover.area<.10,oldover.area
O={'baseline_cp61':J['baseline_cp61'],'source_mesh_sha256':hashlib.sha256(sf.read_bytes()).hexdigest(),'source_vertex_count':terrain['total_vertices'],'source_face_count':terrain['total_faces'],'source_local_face_count':terrain['local_face_count'],'removed_source_faces':removed,'residual_original_plane_triangles':res,'removed_high_area_m2':total_area,'removed_area_by_plan_zone_m2':areas,'max_area_reconstruction_residual_m2':max(split_area_error),'retained_low_coverage_area_m2':cover.area,'unsupported_floor_backing_area_m2':gap.area,'catch_water_area_m2':core.area,'floor_backing_triangles_xy':[p.tolist()for p in floortri],'water_triangles_xy':[p.tolist()for p in watertri],'main_distal_missing_water_area_m2':main_gap.area,'main_distal_missing_water_triangles_xy':[p.tolist()for p in maintri],'prior_main_overlap_outside_new_lip_m2':oldover.area,'thresholds_z_m':{k:z for _,z,k in thresholds},'source_plan_radii_m':[R0,R1,R2,R3],'source_plan_cut_station_m':smin,'limits':'Only source-plan restricted high terrain subfaces above inferred water/municipal crests removed. All low source terrain and outside original planes retained. New floor plane appears only in unsupported gap footprint, at class2 held fit1.35m inference. Water level2.05m inferred. No actual render or navigation expansion yet.'}
(D/'distal_basin_cut_cp62.json.gz').write_bytes(gzip.compress(json.dumps(O,separators=(',',':')).encode(),mtime=0));print(json.dumps({k:O[k]for k in ('removed_high_area_m2','removed_area_by_plan_zone_m2','max_area_reconstruction_residual_m2','retained_low_coverage_area_m2','unsupported_floor_backing_area_m2','catch_water_area_m2','main_distal_missing_water_area_m2','prior_main_overlap_outside_new_lip_m2')},indent=2));print('cut',len(removed),'res',len(res),'floor/water',len(floortri),len(watertri))
