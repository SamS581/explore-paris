"""CP86 bounded old inferred side fallback / permanent catch overlap.
No scene mutation or rendering. Exact source CP8 fallback identities from
CP61 evaluated snapshot and CP62 source-qualified water footprint.
"""
import pathlib,json,gzip,hashlib,math,numpy as np
from shapely.geometry import Point,Polygon,LineString
from shapely.ops import unary_union,triangulate
import terrace_cp2 as T
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
P=D/'actual_distal_basin_mesh_cp62.json.gz';C=D/'distal_basin_cut_cp62.json.gz';F=D/'fountain_side_fallback_cp8.npz';B=D/'distal_basin_fit_cp62.json'
J=json.load(gzip.open(P));K=json.load(gzip.open(C));Q=json.load(open(B));old=np.load(F);vertices=old['vertices'];faces=old['faces'];fish=vertices[faces]
water=unary_union([Polygon(t)for t in K['water_triangles_xy']]);assert water.is_valid
WZ=Q['candidate_inferred_catch_water_z_m'];assert abs(WZ-2.05)<.001
route=LineString(T.DATA['connector']['points_m']);clip=[];low=[];orig_polys=[];res_polys=[];target_ids=[]
for x in J['objects']['paving']['local_faces']:
 xyz=np.array(x['xyz']);p=Polygon(xyz[:,:2]);a=p.intersection(water).area
 if a<1e-7:continue
 exact=np.flatnonzero(np.all(fish==xyz.astype('f4')[None,:,:],axis=(1,2)));assert len(exact)==1,(x['face_id'],exact)
 if xyz[:,2].min()<=WZ+.03:
  low.append({'face_id':x['face_id'],'CP8_fallback_triangle':int(exact[0]),'overlap_area_m2':a,'source_minmax_z_m':[float(xyz[:,2].min()),float(xyz[:,2].max())]});continue
 rem=p.difference(water);tris=[]
 # Constrained Delaunay available in shapely 2.1.2; no crossing source boundary.
 from shapely import constrained_delaunay_triangles
 for t in constrained_delaunay_triangles(rem).geoms:
  if t.area<1e-12:continue
  xy=np.array(t.exterior.coords)[:3];coeff=np.linalg.solve(np.vstack([xyz[:,:2].T,np.ones(3)]),np.vstack([xy.T,np.ones(3)]));z=coeff.T@xyz[:,2];uv=coeff.T@np.array(x['uv']['World UV']);v=np.c_[xy,z]
  if np.dot(np.cross(v[1]-v[0],v[2]-v[0]),np.cross(xyz[1]-xyz[0],xyz[2]-xyz[0]))<0:v=v[[0,2,1]];uv=uv[[0,2,1]]
  tris.append({'xyz_m':v.tolist(),'uv':uv.tolist()});res_polys.append(t)
 area=sum(Polygon(np.array(t['xyz_m'])[:,:2]).area for t in tris);assert abs(area-(p.area-a))<1e-7,(x['face_id'],area,p.area-a)
 assert rem.distance(route)>.24 or p.intersection(water).distance(route)>.24
 clip.append({'actual_old':x,'CP8_fallback_triangle_index':int(exact[0]),'source_overlap_area_m2':a,'old_area_m2':p.area,'retained_area_m2':area,'exact_plane_residuals':tris});orig_polys.append(p);target_ids.append(x['face_id'])
source_overlap=unary_union(orig_polys).intersection(water);res=unary_union(res_polys);R0,R1,R2,R3=K['source_plan_radii_m'];s0=K['source_plan_cut_station_m'];cx,cy=Q['center_sc_m'];rad=R1+.05;th=math.acos((s0-cx)/rad)
probes=[]
for i in range(1,160):
 p=Point(T.xy(cx+rad*math.cos(-th+2*th*i/160),cy+rad*math.sin(-th+2*th*i/160)));assert water.buffer(.001).covers(p);oldface=[r['actual_old']['face_id']for r,a in zip(clip,orig_polys)if a.buffer(.0001).covers(p)];assert not res.buffer(.00001).covers(p)
 probes.append({'arc_index':i,'xy_m':list(p.coords)[0],'exact_old_high_fallback_hit_faces':oldface})
assert sum(bool(q['exact_old_high_fallback_hit_faces'])for q in probes)==10 and len(clip)==70 and len(low)==3
assert res.intersection(water).area<1e-6 and source_overlap.distance(route)>.24
out={'source_hashes':{p.name:sha(p)for p in (P,C,F,B)},'source_catch_contact_level_inferred_m':WZ,'actual_old_fallback_faces':clip,'low_mixed_fallback_faces_preserved':low,'source_overlap_area_m2':float(source_overlap.area),'sum_overlap_area_m2':sum(q['source_overlap_area_m2']for q in clip),'retained_residual_area_m2':float(res.area),'new_residual_triangles':sum(len(q['exact_plane_residuals'])for q in clip),'source_route_separation_m':float(source_overlap.distance(route)),'source_residual_overlap_m2':float(res.intersection(water).area),'source_arc_probes':probes,'source_gate':True,'limits':'CP8 narrow fallback dry-strip prior-grid interpolation was explicitly inferred, not measured grade; forced minimum old main-level +.09 away from measured support. CP62 later source-qualified catch extent conflicts with this old high provisional geometry. Only directly matched faces and exact CP62 water footprint are eligible; low/mixed triangles preserved and no terrain, path, rim, material or water level change. CP86 is an inactive physical cleanup candidate; no CP85 historical mode until actual pass.'}
print(json.dumps(out,separators=(',',':')))
