"""Exact source-terrain footprint clipping for 53 source-mapped stair treads.
Preserve all outside source triangles/planes; no coarse terrain change.
"""
import pathlib,json,numpy as np
from shapely.geometry import Polygon,Point
from shapely import constrained_delaunay_triangles
from shapely.ops import unary_union
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof';J=json.load(open(F/'upper_flank_stair_fit_cp55.json'));foot=Polygon(J['footprint']['outer'],J['footprint']['holes'])
A=np.load(D/'lidar_joined_ground_cp8.npz');V=A['vertices'];F0=np.vstack([A['faces'],np.load(D/'adaptive_ground_gap_faces_cp9.npz')['faces']]);C=np.load(D/'path_material_exact_cp13.npz');W=np.load(D/'path_material_exact_welded_cp20.npz');keep=np.ones(len(F0),bool);keep[C['replace_face_indices']]=False
V=np.vstack([V,W['vertices_new']]);F0=np.vstack([F0[keep],W['new_faces']]);R0=np.load(D/'two_terraces_cut_cp41.npz');keep=np.ones(len(F0),bool);keep[R0['removed_face_indices']]=False
F0=np.vstack([F0[keep],R0['new_faces'],R0['apron_faces']+len(V)+len(R0['new_vertices'])]);V=np.vstack([V,R0['new_vertices'],R0['apron_vertices']]);assert len(F0)==304193
tri=V[F0].astype(float);lo=np.array(foot.bounds[:2]);hi=np.array(foot.bounds[2:]);candidate=np.flatnonzero(np.all(tri[:,:,:2].max(1)>=lo,1)&np.all(tri[:,:,:2].min(1)<=hi,1))
remove=[];outside=[];orig=[];area=0.;removed=0.;retained=0.;polys=[];max_roundoff=0.
def parts(g):
 if g.is_empty:return []
 if g.geom_type=='Polygon':return [g]
 if hasattr(g,'geoms'):return [p for q in g.geoms for p in parts(q)]
 return []
for i in candidate:
 v=tri[i];p=Polygon(v[:,:2])
 if not p.is_valid or p.area<1e-9:continue
 inter=p.intersection(foot)
 if inter.area<=1e-9:continue
 remove.append(int(i));area+=p.area;removed+=inter.area;polys.extend(parts(inter))
 coef=np.linalg.solve(np.c_[v[:,:2],np.ones(3)],v[:,2]);normal=np.cross(v[1]-v[0],v[2]-v[0])
 for g in parts(p.difference(foot)):
  if g.area<1e-9:continue
  for q in constrained_delaunay_triangles(g).geoms:
   if q.area<1e-10:continue
   xy=np.array(q.exterior.coords)[:3];zz=np.c_[xy,np.ones(3)]@coef;a=np.c_[xy,zz]
   if np.cross(a[1]-a[0],a[2]-a[0])@normal<0:a=a[[0,2,1]]
   # Source float precision preserved, track plane roundoff.
   aa=a.astype(np.float32).astype(float);max_roundoff=max(max_roundoff,float(abs(np.c_[aa[:,:2],np.ones(3)]@coef-aa[:,2]).max()))
   outside.append(a);orig.append(int(i));retained+=q.area
assert abs(area-removed-retained)<.0001,(area,removed,retained)
union=unary_union(polys);assert union.area<=foot.area+.001
np.savez_compressed(D/'upper_stair_terrain_cut_cp55.npz',removed_source_face_ids=np.array(remove,np.int32),outside_triangles=np.array(outside,np.float32),outside_parent_source_face=np.array(orig,np.int32))
O={'source_face_count':len(F0),'source_face_start_cp42':62564,'source_candidate_faces_bbox':len(candidate),'source_faces_removed_and_replaced':len(remove),'outside_exact_plane_residual_triangles':len(outside),'source_projected_total_area_m2':area,'source_projected_removed_area_sum_m2':removed,'source_projected_removed_union_m2':union.area,'source_projected_preserved_area_m2':retained,'source_projected_unsupported_footprint_area_m2':foot.area-union.area,'footprint_area_m2':foot.area,'max_float32_source_plane_roundoff_m':max_roundoff,'limits':'Only existing source terrain projected inside exact municipal stair footprint cut; outside original 3D triangle planes retained, candidate inferred physical tread heights fit source held. No coarse terrain or other source geometry edited.'}
(F/'upper_stair_terrain_cut_cp55.json').write_text(json.dumps(O,indent=2)+'\n');print(O)
