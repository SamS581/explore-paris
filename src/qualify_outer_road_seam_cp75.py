"""Source-only candidate continuous grade function for old road65 outside
verified source crossing. No terrain mesh or blanket proxy removal.
Strict independent held comparisons versus actual combined physical surface.
"""
import pathlib,json,gzip,hashlib,numpy as np,terrace_cp2 as T,shapely
from shapely.geometry import Polygon,Point
from shapely.ops import unary_union
from shapely.strtree import STRtree
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
A=np.load(D/'actual_distal_grade_cell_mesh_cp71_cp72.npz');J=json.load(open(D/'distal_root_grade_candidate_cp73.json'));L=np.load(D/'outer_full_road_grade_cp75.npz');Q=json.load(gzip.open(D/'actual_distal_grade_cell_geometry_cp71_cp72.json.gz','rt'))['objects'];v=np.array(next(r for r in Q['road']['local_faces']if r['face_id']==65)['xyz']);proxy=Polygon(v[:,:2]);cross=Polygon([T.xy(*x)for x in json.load(open(D/'outer_crosswalk_stripe_source_cp74.json'))['source_municipal_polygon_sc_m']]);region=proxy.difference(cross);pc=np.linalg.lstsq(np.c_[v[:,:2],np.ones(4)],v[:,2],rcond=None)[0]
V=A['root_face_xyz'].astype(float);FF=A['root_face_vertex_ids'];ch={int(i):z for i,z in J['old_root_changes_z'].items()}
for j,f in enumerate(FF):
 for k,i in enumerate(f):
  if int(i)in ch:V[j,k,2]=ch[int(i)]
VF=L['xyz'][L['training_faces']].astype(float);P=[Polygon(f[:,:2])for f in V];P1=[Polygon(f[:,:2])for f in VF];t=STRtree(P);t1=STRtree(P1);union=unary_union(P1);effective=region.intersection(union);gaps=region.difference(effective);assert region.area>96 and effective.area/region.area>.995
# Source continuity explicit: taper correction to zero at exact source
# supported region boundary, including tiny unsupported gaps and crossing.
# Fixed physical transition width at least1m; scale with correction magnitude
# to bound gradient; smoothstep never exceeds the source target.
def get(p,tt,VV):
 out=[]
 for i in tt.query(p,predicate='intersects'):
  a=VV[int(i)];w=np.linalg.solve(np.c_[a[:,:2],np.ones(3)],a[:,2]);out.append(float(np.r_[p.x,p.y,1]@w))
 return max(out)if out else None
def weight(p,delta):
 d=effective.boundary.distance(p);w=np.clip(d/max(1.,abs(delta)/.075),0,1);return float(w*w*(3-2*w)),d
rows=[]
for q in L['xyz'][L['held_supported_ids']]:
 p=Point(q[:2])
 if not effective.covers(p):continue
 old=get(p,t,V);src=get(p,t1,VF)
 if old is None or src is None:continue
 w,d=weight(p,src-old);new=old+w*(src-old);pro=float(np.r_[q[:2],1]@pc);rows.append({'source_held_xyz_m':q.tolist(),'old_cp73_terrain_z_m':old,'old_road65_proxy_z_m':pro,'old_physical_combined_surface_z_m':max(pro,old),'direct_training_tin_z_m':src,'source_taper_weight':w,'source_boundary_distance_m':d,'candidate_continuous_grade_z_m':new})
source=np.array([r['source_held_xyz_m'][2]for r in rows]);old=abs(source-np.array([r['old_physical_combined_surface_z_m']for r in rows]));new=abs(source-np.array([r['candidate_continuous_grade_z_m']for r in rows]));proxyerr=abs(source-np.array([r['old_road65_proxy_z_m']for r in rows]));assert len(rows)>=50 and np.median(new)<.85*np.median(old) and np.quantile(new,.9)<.85*np.quantile(old,.9) and max(new-old)<.08
# Independent true-source perimeter grade mismatch before taper (not ignored).
boundary=[];rings=[effective.boundary]if effective.boundary.geom_type=='LineString'else list(effective.boundary.geoms)
for b in rings:
 for s in np.arange(.1,b.length,.3):
  p=b.interpolate(s);oldz=get(p,t,V);src=get(p,t1,VF)
  if oldz is not None and src is not None:boundary.append({'xy_m':[p.x,p.y],'source_minus_old_grade_m':src-oldz,'candidate_blend_displacement_m':0.})
O={'source_road65_outside_crossing_area_m2':region.area,'source_supported_effective_area_m2':effective.area,'source_unverified_gap_area_m2':gaps.area,'source_effective_region_geojson':shapely.geometry.mapping(effective),'source_unsupported_preserved_region_geojson':shapely.geometry.mapping(gaps),'source_gap_components':[{'area_m2':q.area,'centroid_distance_to_original_region_border_m':q.centroid.distance(region.boundary)}for q in (list(gaps.geoms)if hasattr(gaps,'geoms')else[gaps])],'source_continuous_grade_rule':'old actual CP73 grade + smoothstep(clamp(distance_to_effective_boundary / max(1m,abs(source_tin-old)/0.075),0,1))*(source_tin-old); zero at all exact crossing/outer/gap interfaces','source_train_mesh_sha256':hashlib.sha256((D/'outer_full_road_grade_cp75.npz').read_bytes()).hexdigest(),'source_root_candidate_sha256':hashlib.sha256((D/'distal_root_grade_candidate_cp73.json').read_bytes()).hexdigest(),'source_independent_held_count':len(rows),'source_held_old_actual_combined_median_p90_m':np.quantile(old,[.5,.9]).tolist(),'source_held_proxy_plane_median_p90_m':np.quantile(proxyerr,[.5,.9]).tolist(),'source_held_candidate_median_p90_m':np.quantile(new,[.5,.9]).tolist(),'source_held_max_error_increase_m':float(max(new-old)),'source_held_records':rows,'source_perimeter_diagnostic':boundary,'limits':'Mathematical source-qualified grade function only, not meshed or rendered. Preserve physical source crossing and unsupported0.109m² gap. Need source-conditioned exact terrain split with common edge tessellation and actual physical slope/seam, proxy clipping strictly inside effective region, actual held validation and full headings before selection.'}
(D/'outer_road_continuous_grade_source_cp75.json').write_text(json.dumps(O,separators=(',',':'))+'\n');print({k:v for k,v in O.items()if k not in ('source_effective_region_geojson','source_unsupported_preserved_region_geojson','source_held_records','source_perimeter_diagnostic')})
