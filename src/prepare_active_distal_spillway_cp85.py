"""CP85 source-only optional historically documented active spillway plan.
No scene mutation, current operation claim, fixture placement or hydraulics.
Source rounded lip crest/profile remains exact, water level explicitly inferred.
"""
import pathlib,json,gzip,hashlib,math,numpy as np
from shapely.geometry import Polygon,Point
from shapely.ops import unary_union,triangulate
import terrace_cp2 as T
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
J=json.load(open(D/'distal_basin_fit_cp62.json'));C=json.load(gzip.open(D/'distal_basin_cut_cp62.json.gz'));W=json.load(open(D/'main_water_shape_cp8.json'))
center=J['center_sc_m'];s0=C['source_plan_cut_station_m'];R0,R1,R2,R3=C['source_plan_radii_m'];oldlevel=J['existing_inferred_main_water_z_m'];crest=J['municipal_source']['main_side_return_crest_z_m'];catchz=J['candidate_inferred_catch_water_z_m'];outercrest=J['municipal_source']['outer_crest_fit_z_m'];active=crest+.008;assert 3.63<crest<3.65 and oldlevel<crest and catchz<outercrest<crest and R0<R1<R2<R3
N=160
def row(rad,z):
 maxth=math.acos((s0-center[0])/rad);return [(*T.xy(center[0]+rad*math.cos(-maxth+2*maxth*j/N),center[1]+rad*math.sin(-maxth+2*maxth*j/N)),z)for j in range(N+1)]
def circpoly(rad):return Polygon([q[:2]for q in row(rad,0)])
def annular(a,b):return circpoly(b).difference(circpoly(a))
# Exact original CP8 main water source plus verified CP62 missing extension.
main=Polygon(W['ring_xy_m']);extension=unary_union([Polygon(t)for t in C['main_distal_missing_water_triangles_xy']]);old=main.union(extension);catch=unary_union([Polygon(t)for t in C['water_triangles_xy']])
source_inner=circpoly(R0);source_cap=circpoly(R0+.55);source_outer_face=circpoly(R1+.012);inner_gap=source_inner.difference(old).area
# Diagnose any source water extending beyond cap inside the source distal arc.
# Not permission to retain an overhang or cover unsupported ground.
distal=circpoly(R3);outside_cap=old.intersection(distal).difference(source_cap).area
# Flat shallow crest connector outside original source water union only.
# Existing water will be raised separately if source tests qualify.
connector=annular(R0-.20,R0+.55).difference(old)
def triangles(p):
 out=[]
 for q in triangulate(p):
  if p.covers(q):out.append([list(v)for v in q.exterior.coords[:-1]])
 area=sum(Polygon(q).area for q in out)
 return out,float(abs(area-p.area))
flat,flat_res=triangles(connector)
# Source cap top and outer profile, thin modeled sheet outward offset of
# source stone, ends 5mm into existing catch water to physically connect.
# No water hydraulics: observed historical continuous spill sheet.
prof=[(R0+.55,active),(R0+.74,crest-.025),(R1+.008,crest-.182),(R1+.012,catchz-.005)]
rows=[row(r,z)for r,z in prof];V=[];FACES=[];UV=[]
for k in range(len(rows)-1):
 for j in range(N):
  pts=[rows[k][j],rows[k+1][j],rows[k+1][j+1],rows[k][j+1]];at=len(V);V.extend(pts);FACES.append([at+i for i in range(4)])
  # Arc metric UV, vertical flow direction; physically scaled shader.
  uv=[]
  for x,y,z in pts:
   s,c=T.station((x,y));th=math.atan2(c-center[1],s-center[0]);uv.append([R1*th,z])
  UV.extend(uv)
foam=annular(R1+.012,R1+.18).intersection(catch);foam_tris,foam_res=triangles(foam)
# Strict source checks predeclared; do not promote if water source footprint
# already conflicts with a raised cap, gaps, or exact geometry connection.
G={'source_inner_uncovered_area_m2':float(inner_gap),'source_old_water_outside_cap_inside_distal_outer_arc_m2':float(outside_cap),'source_flat_connector_area_m2':float(connector.area),'flat_connector_untriangulated_area_m2':flat_res,'source_catch_foam_area_m2':float(foam.area),'foam_untriangulated_area_m2':foam_res,'sheet_end_z_m':prof[-1][1],'existing_catch_water_z_m':catchz,'sheet_max_radius_m':prof[-1][0],'source_outer_catch_inner_radius_m':R2}
gate=bool(inner_gap<.10 and outside_cap<.10 and flat_res<.0001 and foam_res<.0001 and prof[-1][0]<R2 and prof[-1][1]<catchz)
O={'source_CP62_fit_sha256':hashlib.sha256((D/'distal_basin_fit_cp62.json').read_bytes()).hexdigest(),'source_CP62_cut_sha256':hashlib.sha256((D/'distal_basin_cut_cp62.json.gz').read_bytes()).hexdigest(),'source_main_water_shape_sha256':hashlib.sha256((D/'main_water_shape_cp8.json').read_bytes()).hexdigest(),'historical_documentary_source':{'url':'https://commons.wikimedia.org/wiki/File:Fontaines_du_Trocad%C3%A9ro_2,_Paris_23_June_2013.jpg','author':'Guillaume Speurt','date':'2013-06-23','license':'CC BY-SA 2.0','observation':'Head-on distal rounded inner lip, weathered segmented coping and continuous thin falling water sheet into outer basin. Source reference only, no file pixels copied or embedded.'},'source_inferred_inactive_main_water_z_m':oldlevel,'source_measured_side_return_crest_z_m':crest,'optional_historical_active_water_z_m':active,'modeled_sheet_profile_radius_height_m':[list(q)for q in prof],'flat_connector_triangles_xy':flat,'sheet_vertices_xyz_m':V,'sheet_faces':FACES,'sheet_uv_metric_arc_height':UV,'foam_triangles_xy':foam_tris,'foam_surface_z_m':catchz+.006,'source_geometry_preflight':G,'source_geometry_gate':gate,'limits':'Optional historical source appearance only; CP84 physical normal qualification first. Source municipal lip geometry unchanged, active water level crest+.008 explicitly inferred and not current observed. Thin film shape original representative source-photo-supported visual, not hydraulic simulation or exact flow. No fixture placement from failed CP83. No geometry scene mutation or render; if source footprint/connector gate fails, revise physically or reject without arbitrary fill.'}
(F/'active_distal_spillway_source_cp85.json').write_text(json.dumps(O,separators=(',',':'))+'\n');print(json.dumps({k:v for k,v in O.items()if k not in ('flat_connector_triangles_xy','sheet_vertices_xyz_m','sheet_faces','sheet_uv_metric_arc_height','foam_triangles_xy')},indent=2))
