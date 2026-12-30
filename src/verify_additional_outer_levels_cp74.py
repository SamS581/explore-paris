"""Independent new municipal grade-label support for revised CP73 basal
candidate; no parameter training or source gate adjustment."""
import pathlib,json,gzip,numpy as np
from shapely.geometry import Polygon,Point
from shapely.strtree import STRtree
from acquire_terrain import to_xy
import terrace_cp2 as T
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data'
A=np.load(D/'actual_distal_grade_cell_mesh_cp71_cp72.npz');J=json.load(open(D/'distal_root_grade_candidate_cp73.json'));V=A['root_face_xyz'].astype(float);F=A['root_face_vertex_ids'];ids=A['root_face_ids'];ch={int(i):z for i,z in J['old_root_changes_z'].items()};aff=np.flatnonzero(np.isin(ids,J['all_affected_root_faces']));VN=V.copy()
for j in aff:
 for k,i in enumerate(F[j]):
  if int(i)in ch:VN[j,k,2]=ch[int(i)]
P=[Polygon(V[j,:,:2])for j in aff];tree=STRtree(P);S=json.load(gzip.open(D/'outer_walk_levels_cp74.json.gz','rt'));old={r['id']for r in json.load(gzip.open(D/'distal_basin_survey_altitudes_cp62.json.gz','rt'))['records']};rows=[]
for r in S['records']:
 if r['id']in old:continue
 p=to_xy(*r['geo_shape']['geometry']['coordinates']);a=tree.query(Point(p),predicate='intersects')
 if not len(a):continue
 zs=[]
 for i in a:
  j=aff[i];w=np.linalg.solve(np.c_[V[j,:,:2],np.ones(3)],V[j,:,2]);q=np.linalg.solve(np.c_[VN[j,:,:2],np.ones(3)],VN[j,:,2]);zs.append((float(np.r_[p,1]@w),float(np.r_[p,1]@q)))
 z=r['altitude_en_metre']-T.DATUM;o=max(x[0]for x in zs);n=max(x[1]for x in zs);rows.append({'new_independent_municipal_source_id':r['id'],'station_cross_m':list(T.station(p)),'source_z_m':z,'old_root_grade_m':o,'candidate_root_grade_m':n,'old_abs_error_m':abs(z-o),'candidate_abs_error_m':abs(z-n)})
a=np.array([r['old_abs_error_m']for r in rows]);b=np.array([r['candidate_abs_error_m']for r in rows]);assert len(rows)==8
O={'additional_independent_source_labels':rows,'prior_median_abs_error_m':float(np.median(a)),'candidate_median_abs_error_m':float(np.median(b)),'improved_count':int(np.sum(b<a)),'limits':'Independent new municipal labels not in original CP62 set, not used in LiDAR training or grade adjustment. Source grade comparison offline only, actual support/clearance requalification pending. Far errors remain; do not claim curb geometry.'}
(D/'outer_walk_additional_grade_check_cp74.json').write_text(json.dumps(O,indent=2)+'\n');print(O)
