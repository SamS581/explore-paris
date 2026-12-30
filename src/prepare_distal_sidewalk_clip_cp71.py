"""Exact existing CP67 parent-map planar clipping of mapped sidewalk mineral.
Only orthophoto parent material0. Existing mapped asphalt, lawn and other
objects excluded; actual CP68 first-hit audit required before render.
"""
import pathlib,json,gzip,hashlib,numpy as np,shapely,collections
from shapely.geometry import Polygon
from shapely.ops import transform
import terrace_cp2 as T
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data'
def gz(n):return json.load(gzip.open(D/n,'rt'))
J=gz('distal_sidewalk_source_cp71.json.gz');C=json.load(open(D/'distal_vertex_grade_cp66.json'));A=gz('actual_distal_exterior_geometry_cp65.json.gz')['objects']['IGN terrain, 25 m grid, ground datum at tower'];P=gz('corrected_lawn_material_clip_cp67.json.gz')
region=shapely.geometry.shape(J['source_sidewalk_roi_geojson']);zone=transform(lambda s,c,z=None:(T.A[0]+np.asarray(s)*T.U[0]+np.asarray(c)*T.V[0],T.A[1]+np.asarray(s)*T.U[1]+np.asarray(c)*T.V[1]),region)
nf=A['total_faces'];cut=np.array(P['split_face_ids'],np.int32);keep=np.ones(nf,bool);keep[cut]=False;oldkeep=np.flatnonzero(keep);oldmap={int(j):i for i,j in enumerate(oldkeep)};actual={}
for q in A['local_faces']:
 id=q['face_id']
 if id not in oldmap:continue
 v=np.array(C['candidate_face_xyz'].get(str(id),q['xyz']),dtype=np.float32).astype(float);role='cp67_lawn' if id in P['whole_face_ids'] else 'ortho' if q['material_index']==0 else f'mat{q["material_index"]}'
 actual[oldmap[id]]=(id,v,role)
# Reconstruct actual CP67 vertex welding and float32 storage exactly as
# its verified renderer. Previously using high-precision offline clip XYZ
# left six barycentric fragments just outside tiny actual welded triangles.
# No barycentric threshold change; reclip exact stored source polygons.
F={q['face_id']:q for q in A['local_faces']};vold={}
for id in cut:
 q=F[int(id)];v=np.array(C['candidate_face_xyz'].get(str(id),q['xyz']),dtype=np.float32)
 for i,p in zip(q['vertex_ids'],v):
  if i in vold:assert np.array_equal(vold[i],p)
  vold[i]=p
lookup={tuple(np.round(p.astype(float),5)):p for i,p in sorted(vold.items())}
for i,q in enumerate(P['split_triangles']):
 stored=[]
 for p in q['xyz']:
  k=tuple(np.round(p,5))
  if k not in lookup:lookup[k]=np.array(p,dtype=np.float32)
  stored.append(lookup[k])
 actual[len(oldkeep)+i]=(q['parent_face_id'],np.array(stored,float),'cp67_lawn' if q['role']=='lawn' else 'ortho')
def tris(g):return [np.array(t.exterior.coords)[:3,:2]for t in shapely.get_parts(shapely.constrained_delaunay_triangles(g))if t.geom_type=='Polygon'and t.area>1e-8 and shapely.covers(g,t)]if not g.is_empty else []
whole=[];split=[];tri=[];areas=[];existing=collections.Counter();total=0.
for id,(parent,v,role) in actual.items():
 P0=Polygon(v[:,:2])
 if not P0.is_valid or P0.area<1e-8:continue
 hit=P0.intersection(zone)
 if hit.area<1e-7:continue
 existing[role]+=hit.area
 if role!='ortho':continue
 total+=hit.area
 item={'actual_cp68_face_id':id,'source_cp62_parent_id':parent,'xyz':v.tolist(),'source_overlap_m2':hit.area}
 if abs(hit.area-P0.area)<1e-7:
  whole.append(item);continue
 split.append(item);remain=P0.difference(hit);a=np.c_[v[:,:2],np.ones(3)];coef=np.linalg.solve(a,v[:,2]);area=0
 for k,g in [('sidewalk',hit),('retained_parent',remain)]:
  for x in tris(g):
   z=np.c_[x,np.ones(3)]@coef
   if np.linalg.det(np.c_[x,np.ones(3)])*np.linalg.det(a)<0:x=x[[0,2,1]];z=z[[0,2,1]]
   ar=Polygon(x).area;area+=ar;tri.append({'actual_cp68_face_id':id,'source_cp62_parent_id':parent,'xyz':np.c_[x,z].tolist(),'role':k})
 areas.append(abs(area-P0.area))
assert len(whole)>60 and len(split)>40 and max(areas)<.0002
for r in tri:
 a=actual[r['actual_cp68_face_id']][1];v=np.array(r['xyz']);w=np.linalg.solve(np.c_[a[:,:2],np.ones(3)].T,np.c_[v[:,:2],np.ones(3)].T).T;assert np.min(w)>-.0001 and np.max(w)<1.0001 and np.max(abs(w@a-v))<.00004
# Existing CP67 lawn is excluded even where source polygon overlaps.
O={'baseline_cp68':J['baseline_cp68'],'source_cp71_polygon_sha256':hashlib.sha256((D/'distal_sidewalk_source_cp71.json.gz').read_bytes()).hexdigest(),'prior_actual_cp68_expected_terrain_faces':len(oldkeep)+len(P['split_triangles']),'whole_actual_faces':whole,'split_actual_faces':split,'split_triangles':tri,'actual_local_mapped_area_m2':zone.area,'qualified_replacement_ortho_area_m2':total,'existing_actual_material_overlap_area_m2':dict(existing),'max_planar_area_residual_m2':max(areas),'material_source':J['candidate_material'],'candidate_scan_tint':J['candidate_scan_tint'],'limits':'Only exact ortho plane faces, original CP68 planar geometry, active material0; no existing asphalt, grass, or paving changed. Generic source-relative aggregate sidewalk, no exact measured reflectance. Exact parent map generated using already independently verified CP67 triangulation; actual face/position/normal and visibility will be checked before select.'}
(D/'distal_sidewalk_clip_cp71.json.gz').write_bytes(gzip.compress(json.dumps(O,separators=(',',':')).encode(),mtime=0));print(len(whole),len(split),len(tri),existing,total)
