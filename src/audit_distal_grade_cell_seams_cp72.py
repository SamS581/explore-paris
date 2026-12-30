"""Source-only physical perimeter compatibility audit against old local CP65/66.
No guessed seam or overlay. Source measured TIN boundary errors and unsupported
existing snapshot edges explicitly quantified."""
import pathlib,json,gzip,numpy as np,collections
from shapely.geometry import Polygon,Point,LineString
from shapely.strtree import STRtree
import terrace_cp2 as T
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
L=np.load(D/'distal_full_grade_cell_cp72_diagnostic.npz');Q=json.load(gzip.open(D/'actual_distal_exterior_geometry_cp65.json.gz','rt'))['objects']['IGN terrain, 25 m grid, ground datum at tower']['local_faces'];C=json.load(open(D/'distal_vertex_grade_cp66.json'));V=[np.array(C['candidate_face_xyz'].get(str(q['face_id']),q['xyz']))for q in Q];tree=STRtree([Polygon(a[:,:2])for a in V]);E=LineString(json.load(open(D/'distal_curved_curb_source_cp70.json'))['exact_boundary_sc_m'])
def zact(xy):
 hits=[]
 for i in tree.query(Point(xy),predicate='intersects'):
  a=V[i];w=np.linalg.solve(np.c_[a[:,:2],np.ones(3)],a[:,2]);hits.append(float(np.r_[xy,1]@w))
 return max(hits)if hits else None
out={}
for name in ['road','upper']:
 v=L[name+'_xyz'];f=L[name+'_faces'];e=collections.Counter(tuple(sorted((int(a),int(b))))for row in f for a,b in zip(row,np.roll(row,1)));border=[x for x,c in e.items()if c==1];rows=[]
 for i,j in border:
  p=(v[i]+v[j])*.5;sc=T.station(p[:2]);s=E.project(Point(sc));d=E.distance(Point(sc));a=zact(p[:2]);l=float(np.linalg.norm(v[i,:2]-v[j,:2]));lab='qualified_curb_interface'if d<.8 and 14<=s<=26 else 'outer_other'
  rows.append({'type':lab,'length_m':l,'source_vertex_ids':[i,j],'source_midpoint_xyz_m':p.tolist(),'source_edge_arc_m':s,'source_edge_distance_m':d,'actual_old_ground_z_m':a,'source_minus_actual_ground_m':None if a is None else float(p[2]-a)})
 summary={}
 for lab in ['qualified_curb_interface','outer_other']:
  q=[r for r in rows if r['type']==lab];u=[r for r in q if r['actual_old_ground_z_m']is not None];e=[abs(r['source_minus_actual_ground_m'])for r in u]
  summary[lab]={'count':len(q),'boundary_length_m':sum(r['length_m']for r in q),'known_existing_count':len(u),'abs_height_delta_p50_p90_m':np.quantile(e,[.5,.9]).tolist()if e else None,'known_boundary_compatibility_le_008m_m':sum(r['length_m']for r in u if abs(r['source_minus_actual_ground_m'])<=.08),'known_incompatible_boundary_gt_008m_m':sum(r['length_m']for r in u if abs(r['source_minus_actual_ground_m'])>.08),'unknown_existing_length_m':sum(r['length_m']for r in q if r['actual_old_ground_z_m']is None)}
 out[name]={'records':rows,'summary':summary}
(F/'distal_grade_cell_seam_diagnostic_cp72.json').write_text(json.dumps({'source_only':True,'results':out,'limits':'Old source snapshot CP65 with exact CP66 vertex height corrections, material/fence CP67–71 did not affect physical ground. Source TIN boundary midpoints compared to existing terrain only. Source gap and actual missing mesh beyond snapshot explicit, no candidate grade patch. Current full TIN overlay rejected for seam incompatibility, plan exact coincident-vertex grade refinement before curb.'},indent=2)+'\n');print({k:v['summary']for k,v in out.items()})
