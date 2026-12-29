"""Exact terrain subtraction for source-constrained pre-event apron.
Keep outside source triangles and their interpolated z/semantic indices.
No displacement outside the polygon; explicit restoration epoch candidate.
"""
import pathlib,json
import numpy as np,shapely
from shapely.geometry import Polygon,LineString
from shapely.ops import unary_union
import terrace_cp2 as T
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
J=json.load(open(D/'pre_event_apron_cp36.json'));poly=Polygon(J['polygon_xy_m']);assert poly.is_valid
a=np.load(D/'lidar_joined_ground_cp8.npz');v=a['vertices'];f=np.vstack([a['faces'],np.load(D/'adaptive_ground_gap_faces_cp9.npz')['faces']])
C=np.load(D/'path_material_exact_cp13.npz');W=np.load(D/'path_material_exact_welded_cp20.npz');keep=np.ones(len(f),bool);keep[C['replace_face_indices']]=False
flags=np.zeros(len(f),bool);flags[C['whole_inside_indices']]=True
f=np.vstack([f[keep],W['new_faces']]);flags=np.r_[flags[keep],C['new_inside_flags']];v=np.vstack([v,W['vertices_new']]).astype(float);assert len(f)==len(flags)
# Retain original face semantic identity even if clipped.
ap=json.load(open(F/'apron_material_eligible_faces_cp29.json'));eligible={i for q in ap['regions'].values()for i in q['source_relative_face_indices']}
assert len(f)==ap['source_face_count']
tri=v[f];mn=tri[:,:,:2].min(1);mx=tri[:,:,:2].max(1);lo,hi=np.array(poly.bounds[:2]),np.array(poly.bounds[2:]);sel=np.flatnonzero(np.all(mx>=lo,1)&np.all(mn<=hi,1))
nv=[];nf=[];ori=[];newflags=[];removed=[];inside=[];origarea=cutarea=keeparea=0.;seam_v=[];seam_f=[];seam_count=0;seam_skips=0
coef=np.array(J['plane_coefficients_z_m_at_60m_s_minus2p5m_c'])
def zplane(q):
 sc=T.station(q);return float(coef@np.array([1,sc[0]-60.,sc[1]+2.5]))
for i in sel:
 pts=tri[i];p=Polygon(pts[:,:2]);ar=p.area
 if ar<1e-10:continue
 cut=p.intersection(poly)
 if cut.area<1e-10:continue
 remain=p.difference(poly);inside.append(cut);removed.append(int(i));origarea+=ar;cutarea+=cut.area
 # Original triangle plane; restore unchanged z on clipped fragments.
 slope=np.linalg.solve(np.column_stack([pts[:,:2]-pts[0,:2],np.ones(3)]),pts[:,2])
 def oz(q):return float(slope@np.r_[np.array(q)-pts[0,:2],1.])
 for q in shapely.get_parts(shapely.constrained_delaunay_triangles(remain)):
  if q.area<=1e-10:continue
  r=list(q.exterior.coords)[:-1];assert len(r)==3 and remain.covers(q)
  if q.exterior.is_ccw!=p.exterior.is_ccw:r=r[::-1]
  k=len(v)+len(nv);nv.extend([(*x,oz(x))for x in r]);nf.append([k,k+1,k+2]);ori.append(int(i));newflags.append(bool(flags[i]));keeparea+=q.area
 # Only bounded boundary-height continuity with direct outside source
 # triangle geometry: no unsupported vertical wall or fill over holes.
 overlap=p.intersection(poly.boundary)
 for seg in shapely.get_parts(overlap):
  if seg.geom_type!='LineString' or seg.length<.04:continue
  a0,b0=list(seg.coords)[0],list(seg.coords)[-1];z0,z1=oz(a0),oz(b0);t0,t1=zplane(a0),zplane(b0)
  if max(abs(z0-t0),abs(z1-t1))>.24:seam_skips+=1;continue
  if max(abs(z0-t0),abs(z1-t1))<.006:continue
  k=len(seam_v);seam_v.extend([(*a0,z0),(*b0,z1),(*b0,t1),(*a0,t0)]);seam_f.append([k,k+1,k+2,k+3]);seam_count+=1
assert abs(origarea-cutarea-keeparea)<1e-6,(origarea,cutarea,keeparea)
source_union=unary_union(inside)
newv=[];newf=[]
for q in shapely.get_parts(shapely.constrained_delaunay_triangles(poly)):
 p=list(q.exterior.coords)[:-1];assert len(p)==3
 if not q.exterior.is_ccw:p=p[::-1]
 k=len(newv);newv.extend([(*x,zplane(x))for x in p]);newf.append([k,k+1,k+2])
assert abs(sum(Polygon([newv[i][:2]for i in f0]).area for f0 in newf)-poly.area)<1e-6
np.savez_compressed(D/'pre_event_apron_cut_cp36.npz',removed_face_indices=np.array(removed,dtype=np.int32),new_vertices=np.array(nv),new_faces=np.array(nf,dtype=np.int32),new_inside_flags=np.array(newflags,dtype=bool),new_original_face_indices=np.array(ori,dtype=np.int32),apron_vertices=np.array(newv),apron_faces=np.array(newf,dtype=np.int32),transition_vertices=np.array(seam_v),transition_faces=np.array(seam_f,dtype=np.int32))
audit={'baseline_source_face_count':len(f),'removed_faces':len(removed),'outside_fragment_faces':len(nf),'unaffected_faces':len(f)-len(removed),'area_original_affected_m2':origarea,'area_inside_removed_m2':cutarea,'area_outside_preserved_m2':keeparea,'area_conservation_abs_m2':abs(origarea-cutarea-keeparea),'source_union_inside_m2':source_union.area,'apron_area_m2':poly.area,'new_area_where_source_mesh_has_holes_m2':float(poly.difference(source_union).area),'prior_cp29_qualified_faces_intersected':len(eligible.intersection(removed)),'bounded_source_boundary_transitions':seam_count,'uncertain_height_transition_segments_left_explicit':seam_skips,'max_transition_height_m':.24,'limits':'Only exact candidate polygon clips source triangles. Outside source geometry/semantic identity and heights preserved. Bounded side seam joins where source triangle crosses boundary; no arbitrary walls or changes to measured source data. Planar new apron uses independent municipal source and archival photo evidence; not an exact contemporary scan.'}
(F/'pre_event_apron_cut_cp36.json').write_text(json.dumps(audit,indent=2)+'\n');print(audit)
