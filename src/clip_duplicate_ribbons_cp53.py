"""Clip exact CP52 duplicate old ribbon footprints only over supported terrain.
Retain all unqualified/outside/unsupported pieces on the original 3D plane.
No ground grade alteration; source masks and grade source documented.
"""
import pathlib,json,gzip,collections
import numpy as np
from shapely.geometry import Polygon,Point,LineString
from shapely.ops import unary_union
from shapely import constrained_delaunay_triangles
from acquire_terrain import to_xy
import terrace_cp2 as T
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
J=json.load(open(F/'ribbon_geometry_actual_cp52.json')) if (F/'ribbon_geometry_actual_cp52.json').exists() else json.load(gzip.open(F/'ribbon_geometry_actual_cp52.json.gz','rt'))
L=json.load(gzip.open(F/'low_gap_illumination_cp51.json.gz','rt'))
regions={q['name']:Polygon([T.xy(s,c)for s,c in [(q['s'][0],q['c'][0]),(q['s'][1],q['c'][0]),(q['s'][1],q['c'][1]),(q['s'][0],q['c'][1])]])for q in J['source_regions']}
# Stay away from actual mapped stair footprint (buffered 3cm) and never alter treads.
stairs=unary_union([LineString(r['points_m']).buffer(r['width_m']/2+.03,cap_style=2)for r in T.DATA['stairs']])
M=unary_union(list(regions.values())).difference(stairs)
terrain={}
for q in J['terrain_support_samples']:
 if not q['terrain_hit']or q['terrain_normal'][2]<.85:continue
 if q['terrain_material'] not in ('IGN open BD ORTHO aerial surface texture','Stone paving approximation','Mapped garden asphalt, scanned generic analogue'):continue
 p=np.array(q['terrain_vertices']);poly=Polygon(p[:,:2])
 if poly.is_valid and poly.area>1e-8:terrain[q['terrain_face']]=(p,poly,np.linalg.solve(np.c_[p[:,:2],np.ones(len(p))],p[:,2]))
def cliphalf(poly,coef,threshold,ge=True):
 # Exact linear elevation difference halfplane, clipping each convex piece.
 a=list(poly.exterior.coords)[:-1];out=[]
 def f(x):return (1 if ge else -1)*(np.r_[x,1.]@coef-threshold)
 for i,p in enumerate(a):
  q=a[(i+1)%len(a)];u,v=f(p),f(q)
  if u>=-1e-9:out.append(p)
  if (u>=0)!=(v>=0):out.append(tuple(np.array(p)+(np.array(q)-p)*(u/(u-v))))
 return Polygon(out)if len(out)>=3 else Polygon()
def parts(g):
 if g.is_empty:return []
 if g.geom_type=='Polygon':return [g]
 if hasattr(g,'geoms'):return [p for q in g.geoms for p in parts(q)]
 return []
fits=[];all_rem=[];outV=[];outF=[];overlap_areas=[]
for row in J['candidate_paving_polygons']:
 assert row['target_obstructor'];v=np.array(row['vertices']);poly=Polygon(v[:,:2]);assert poly.is_valid
 coef=np.linalg.lstsq(np.c_[v[:,:2],np.ones(len(v))],v[:,2],rcond=None)[0];assert np.max(abs(np.c_[v[:,:2],np.ones(len(v))]@coef-v[:,2]))<1e-4
 source=poly.intersection(M)
 pr=[];qual=[];delta=[]
 for fi,(g,p,gcoef)in terrain.items():
  for a in parts(source.intersection(p)):
   # Exact half-plane clipping ensures each replacement area is a proper
   # duplicate near lower physical ground, not a bridge/stair/real step.
   if a.area<1e-8:continue
   b=cliphalf(a,coef-gcoef,-.02,True)
   if b.is_empty:continue
   b=cliphalf(b,coef-gcoef,.20,False)
   if b.is_empty or b.area<1e-8:continue
   xyz=np.array(b.exterior.coords)[:-1];z=np.c_[xyz,np.ones(len(xyz))]@(coef-gcoef)
   assert z.min()>=-.02001 and z.max()<=.20001
   pr.append(b);qual.append(fi);delta.extend(z.tolist())
 rem=unary_union(pr);remain=poly.difference(rem);area_resid=0.;res=[]
 for g in parts(remain):
  for tri in constrained_delaunay_triangles(g).geoms:
   if tri.area<1e-9 or not g.buffer(1e-8).covers(tri):continue
   xy=np.array(tri.exterior.coords)[:3];zz=np.c_[xy,np.ones(3)]@coef
   res.append(np.c_[xy,zz].tolist());area_resid+=tri.area
 assert abs(poly.area-rem.area-area_resid)<.0005,(row['face'],poly.area,rem.area,area_resid)
 assert rem.area>1.
 rr=[{'outer':list(x.exterior.coords)[:-1],'holes':[list(h.coords)[:-1]for h in x.interiors]}for x in parts(rem)]
 all_rem.append(rem)
 fits.append({'face':row['face'],'original_vertices':row['vertices'],'original_area_m2':poly.area,'source_qualified_overlap_area_m2':rem.area,'unmodified_residual_area_m2':area_resid,'original_plane_coef_xy':coef.tolist(),'original_plane_max_residual_m':float(np.max(abs(np.c_[v[:,:2],np.ones(len(v))]@coef-v[:,2]))),'removed_region':rr,'exact_original_plane_residual_triangles':res,'underlying_terrain_face_ids':sorted(set(qual)),'ground_offset_range_m':[float(min(delta)),float(max(delta))]})
# Actual overhead ray locations must be inside exactly removed components.
rem_by={q['face']:p for q,p in zip(fits,all_rem)};hits=[]
for cam,rows in L['records'].items():
 for q in rows:
  a=q['actual_up_obstruction']
  if q['control']or not a or a['object']!='paving'or a['face']not in rem_by:continue
  pt=Point(a['point'][:2]);hits.append({'camera':cam,'pixel_xy':q['pixel_xy'],'label':q['label'],'face':a['face'],'overhead_point':a['point'],'source_clip_removes_obstruction':rem_by[a['face']].buffer(1e-7).covers(pt)})
# Independent local municipal elevations on already-existing grade; no fit
# from these labels, no exact construction grade claim.
source=json.load(gzip.open(D/'cluster_survey_altitudes_cp22.json.gz','rt'));labels=[]
for r in source['records']:
 p=r['geo_point_2d'];xy=to_xy(p['lon'],p['lat']);s,c=T.station(xy)
 if not (68<=s<=82 and 28<=c<=42):continue
 for k,(g,poly,co)in terrain.items():
  if poly.buffer(1e-7).covers(Point(xy)):
   pred=np.r_[xy,1.]@co;meas=r['altitude_en_metre']-33.88
   labels.append({'id':r['id'],'stc':[s,c],'source_z_m':meas,'existing_terrain_z_m':float(pred),'abs_error_m':float(abs(pred-meas))});break
assert len(labels)>=3 and max(q['abs_error_m']for q in labels)<.20
un=unary_union(all_rem);sumarea=sum(x.area for x in all_rem)
O={'source':'Exact CP52 old paving polygon vertices and actual terrain support triangles, official current + ordinary 2016–20 lower hardscape CP48, OSM mapped walkways 472119301/595908354/1213647864; existing surveyed-grade support retained. No change to steps/terrain grades.','source_masks':J['source_regions'],'independent_nearby_municipal_grade_labels':labels,'faces':fits,'removed_overlap_area_union_m2':un.area,'removed_overlap_area_per_face_sum_m2':sumarea,'prior_actual_overhead_samples':hits,'actual_predicted_overhead_removal_count':sum(x['source_clip_removes_obstruction']for x in hits),'actual_prior_overhead_count':len(hits),'limits':'Only exact duplicate ribbon overlap where actual terrain support is nearby within -0.02..+0.20m, slope low and documentary hardscape mask qualified, source stair footprints excluded. No flattening or missing ground filling. Residual old geometry stays on exact original plane. Actual visual proof and route support gate pending.'}
(D/'clipped_duplicate_ribbons_cp53.json').write_text(json.dumps(O,indent=2)+'\n');print({k:O[k]for k in ('removed_overlap_area_union_m2','removed_overlap_area_per_face_sum_m2','actual_predicted_overhead_removal_count','actual_prior_overhead_count','independent_nearby_municipal_grade_labels')})
print([(q['face'],q['original_area_m2'],q['source_qualified_overlap_area_m2'],q['unmodified_residual_area_m2'],q['ground_offset_range_m'])for q in fits])
