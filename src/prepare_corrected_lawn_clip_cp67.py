"""CP67 source-confirmed exterior lawn interior, exact planar material split.
Use mapped sub-park polygon, three source epochs and conservative margin; no
physical grade, shape, source-water or path changes. CP66 prior remains.
"""
import pathlib,json,gzip,hashlib,numpy as np,shapely,collections
from shapely.geometry import Polygon,Point,box
from shapely.ops import transform,unary_union
from PIL import Image
import terrace_cp2 as T
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof';sf=D/'actual_distal_exterior_geometry_cp65.json.gz';orig=json.load(gzip.open(sf,'rt'))['objects']['IGN terrain, 25 m grid, ground datum at tower'];G=json.load(gzip.open(D/'osm_extract_odbl.json.gz','rt'));p=next(r for r in G['surfaces']if r['source']=='way/79738436');assert p['kind']=='park'
P=Polygon([T.station(v)for v in p['ring_m']]);assert P.is_valid
Q=json.load(open(D/'distal_basin_fit_cp62.json'));rad=Q['outer_catch_outer_radius_m']+.35
# Park is mapped; exact material boundary is not surveyed. Use 0.8m visual
# conservative inset to leave uncertain border, fence bases/footway.
# Restrict right sector + durable distal-side lawn; high left plateau retained.
region=P.buffer(-.8,join_style=2).intersection(box(177,12,200,29)).difference(Point(Q['center_sc_m']).buffer(rad,resolution=128));assert region.is_valid and region.geom_type=='Polygon'
def world(g):return transform(lambda s,c,z=None:(T.A[0]+np.asarray(s)*T.U[0]+np.asarray(c)*T.V[0],T.A[1]+np.asarray(s)*T.U[1]+np.asarray(c)*T.V[1]),g)
zone=world(region);C=json.load(open(D/'distal_vertex_grade_cp66.json'));F0={f['face_id']:f for f in orig['local_faces']}
# Resolve actual CP66 updated source grades before material split.
V={i:np.array(C['candidate_face_xyz'].get(str(i),f['xyz']))for i,f in F0.items()}
def tris(g):
 if g.is_empty:return []
 return [np.array(t.exterior.coords)[:3,:2]for t in shapely.get_parts(shapely.constrained_delaunay_triangles(g))if t.geom_type=='Polygon'and t.area>1e-8 and shapely.covers(g,t)]
whole=[];split=[];tri=[];areas=[];lawnarea=0.;existinggrass=0.;newlawn=0.;residual=0.
for i,f in F0.items():
 v=V[i];P0=Polygon(v[:,:2])
 if not P0.is_valid or P0.area<1e-8:continue
 hit=P0.intersection(zone)
 if hit.area<1e-7:continue
 if f['material_index']==2:existinggrass+=hit.area;continue
 assert f['material_index']==0,(i,f['material_index'],hit.area)
 lawnarea+=hit.area
 if zone.covers(P0) or abs(hit.area-P0.area)<1e-7:
  whole.append(i);continue
 split.append(i);remain=P0.difference(hit);a=np.c_[v[:,:2],np.ones(3)];coef=np.linalg.solve(a,v[:,2]);area=0
 for k,g in [('lawn',hit),('retained_parent',remain)]:
  for x in tris(g):
   z=np.c_[x,np.ones(3)]@coef
   if np.linalg.det(np.c_[x,np.ones(3)])*np.linalg.det(a)<0:x=x[[0,2,1]];z=z[[0,2,1]]
   t=np.c_[x,z];ar=Polygon(x).area;area+=ar
   if k=='lawn':newlawn+=ar
   else:residual+=ar
   tri.append({'parent_face_id':i,'xyz':t.tolist(),'role':k})
 areas.append(abs(area-P0.area))
assert len(whole)>1000 and len(split)>200 and max(areas)<.0002
# Preserve original actual raw first-hit source identity. Material changes
# only where CP66 hit lies in independently source-confirmed inner polygon.
J=json.load(open(F/'scene_audit_distal_basin_cp66.json'));targets=[];counts=collections.Counter()
for r in J['actual_records']:
 a=r['actual_xyz'];i=r['actual_face'];sc=T.station(a[:2]);p0=Point(a[:2]);inside=zone.covers(p0)
 chosen=r['actual_object']=='IGN terrain, 25 m grid, ground datum at tower'and (i in whole or i in split and inside)
 if chosen:assert i in F0 and F0[i]['material_index']==0
 counts[(r['camera'],r['label'],chosen)]+=1
 targets.append({'camera':r['camera'],'pixel_xy':r['pixel_xy'],'label':r['label'],'control':r['control'],'actual_object':r['actual_object'],'original_face_id':i,'actual_xyz':a,'source_polygon_inside':bool(inside),'candidate_lawn':bool(chosen),'source_boundary_distance_m':float(zone.boundary.distance(p0))})
# Independent source appearance proxy sampled across actual field interior.
E=json.load(open(F/'distal_exterior_ortho_epochs_cp63.json'));epochs={}
for e in E:
 a=np.array(Image.open(F/f"cp63_exterior_{e['epoch_layer']}_registered.jpg"));samples=[]
 for s in np.arange(178.25,200,.5):
  for c in np.arange(12.25,29,.5):
   if not region.covers(Point(s,c)):continue
   x=int((c+10)*14);y=int((s-178)*14);samples.append(np.median(a[y-2:y+3,x-2:x+3],axis=(0,1)))
 m=np.median(samples,0);linear=np.where(m/255<=.04045,m/255/12.92,((m/255+.055)/1.055)**2.4);epochs[e['epoch_layer']]={'sample_n':len(samples),'median_encoded_rgb8':m.tolist(),'linear_relative_green':(linear/linear[1]).tolist()}
# Preserve already frozen physically scaled CC0 grass hue from CP64; no
# image/tint tuning against current render. Material trial failed previously
# from observed undersides, now corrected geometry gives meaningful test.
U=json.load(open(D/'distal_lawn_cp64.json'));src={'asset':'Poly Haven leafy_grass CC0 Charlotte Baglioni, existing 2m UV and roughness/normal maps','frozen_cp64_median_linear':U['candidate_median_linear'],'frozen_cp64_tint':U['candidate_relative_tint']}
O={'source_baseline_cp66':'155ade8e4511582ad44ee9026f8f5dc5d0e9f7cf','source_osm_id':p['source'],'source_osm_license':G['license'],'source_osm_sha256':hashlib.sha256((D/'osm_extract_odbl.json.gz').read_bytes()).hexdigest(),'exact_cp62_mesh_snapshot_sha256':hashlib.sha256(sf.read_bytes()).hexdigest(),'source_total_faces':orig['total_faces'],'source_total_vertices':orig['total_vertices'],'source_polygon_area_m2':zone.area,'source_material_lawn_area_m2':lawnarea,'retained_existing_grass_area_m2':existinggrass,'unsupported_or_uncovered_area_m2':zone.area-lawnarea-existinggrass,'whole_face_ids':whole,'split_face_ids':split,'split_triangles':tri,'split_lawn_area_m2':newlawn,'split_other_area_m2':residual,'max_projected_area_residual_m2':max(areas),'material_source':src,'orthophoto_epochs_relative_color':epochs,'frozen_source_ray_classification':targets,'counts':[{'camera':k[0],'label':k[1],'source_lawn_change':k[2],'count':v}for k,v in counts.most_common()],'limits':'Mapped garden outline not surveyed lawn boundary; conservative 0.8m inset, right sector only, retain uncertain edge and unsupported ground. Ortho source epochs for source class/relative color, no imagery embedded. Exact CP66 Z plane of every source triangle retained, new material only on inside polygons; no grade, path, water, rim or lighting change. Leafy grass generic CC0 physical scan, not exact measured Paris species/reflectance. Source-requalified visible lawn controls explicitly changed.'}
(D/'corrected_lawn_material_clip_cp67.json.gz').write_bytes(gzip.compress(json.dumps(O,separators=(',',':')).encode(),mtime=0));print({k:v for k,v in O.items()if k not in ('whole_face_ids','split_face_ids','split_triangles','frozen_source_ray_classification')})
print('whole',len(whole),'split',len(split),'new triangles',len(tri))
