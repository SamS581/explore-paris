"""Source-supported exact coincident coarse vertex correction, no blend mesh.
Retain original geometry topology, XY/UV/materials; change only measured grades
and all incident coarse triangles. Reject any camera-support change.
"""
import pathlib,json,gzip,hashlib,numpy as np,collections
from shapely.geometry import Polygon,Point
from shapely.strtree import STRtree
from shapely.ops import unary_union
import terrace_cp2 as T
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof';sf=D/'actual_distal_exterior_geometry_cp65.json.gz';Q=json.load(gzip.open(sf,'rt'));K=json.load(gzip.open(F/'distal_exterior_identity_cp63.json.gz','rt'));M=np.load(D/'distal_exterior_grade_tin_cp65.npz');VV=M['vertices'].astype(float);FF=M['faces'];sourcepol=[Polygon(VV[f,:2])for f in FF];source_tree=STRtree(sourcepol)
terrain=Q['objects']['IGN terrain, 25 m grid, ground datum at tower'];old={f['face_id']:f for f in terrain['local_faces']}
seeds=[20405,20406,20407,20408,20409,20061,20063,20065]
# All exact duplicates, every known incident face from full local extraction.
groups=collections.defaultdict(set);incidents=collections.defaultdict(set);vertex={}
for j,f in old.items():
 for i,p in zip(f['vertex_ids'],f['xyz']):groups[tuple(p)].add(i);incidents[i].add(j);vertex[i]=np.array(p)
routeeyes=[json.load(open(F/f'scene_audit_{key}_candidate_cp62.json'))['actual_camera_xyz_m']for key in K['cameras']]
candidate={};excluded=[]
for p in sorted(set(tuple(v)for f in seeds for v in old[f]['xyz'])):
 group=groups[p];inc=sorted(set.union(*(incidents[i]for i in group)));s,c=T.station(p[:2]);hits=[]
 for i in source_tree.query(Point(p[:2]),predicate='intersects'):
  f=VV[FF[int(i)]];w=np.linalg.solve(np.c_[f[:,:2],np.ones(3)],f[:,2]);hits.append(float(np.r_[p[:2],1]@w))
 if not hits:excluded.append({'xyz':p,'reason':'no qualified source TIN'});continue
 if any(Polygon(np.array(old[f]['xyz'])[:,:2]).covers(Point(e[:2]))for f in inc for e in routeeyes):excluded.append({'xyz':p,'reason':'incident face supports frozen camera, preserve'});continue
 if min(inc)<0 or max(inc)>=62564 or c>30.8 or max(hits)-min(hits)>.005:excluded.append({'xyz':p,'reason':'outside coarse no-path source boundary'});continue
 h=float(np.mean(hits));delta=h-p[2]
 if delta<.12 or delta>.7:excluded.append({'xyz':p,'reason':'insufficient or extreme grade correction','delta_z_m':delta});continue
 candidate[p]={'vertex_ids':sorted(group),'old_xyz_m':list(p),'source_z_m':h,'source_delta_m':delta,'incident_face_ids':inc,'station_cross_m':[s,c]}
assert len(candidate)==8
changes={i:r['source_z_m']for r in candidate.values()for i in r['vertex_ids']};affected=sorted(set.union(*(set(r['incident_face_ids'])for r in candidate.values())))
# Actual existing coarse original topology; all shared duplicate vertices updated
# together. Same XY for every vertex. No tessellated overlaid extra mesh.
P=[];A=[];B=[];norm_before=[];norm_after=[]
for j in affected:
 f=old[j];v=np.array(f['xyz']);w=v.copy()
 for k,i in enumerate(f['vertex_ids']):
  if i in changes:w[k,2]=changes[i]
 A.append(v);B.append(w);P.append(Polygon(v[:,:2]));n=np.cross(v[1]-v[0],v[2]-v[0]);n2=np.cross(w[1]-w[0],w[2]-w[0]);assert n[2]>0 and n2[2]>0;norm_before.append(float(np.linalg.norm(n[:2])/n[2]));norm_after.append(float(np.linalg.norm(n2[:2])/n2[2]))
A=np.array(A);B=np.array(B);region=unary_union(P);assert region.geom_type in ('Polygon','MultiPolygon')
# Independent same-flight held point cells in affected coarse areas, including
# edge cells; municipal labels separately. Former TIN validation is independent.
N=np.load(D/'lidar_distal_exterior_cp65_05m_open.npz');pts=N['local_xyz_m'][N['classification']==2].astype(float);sc=(pts[:,:2]-T.A)@np.array([T.U,T.V]).T;cell=np.floor(sc/.5).astype(int);held=((cell[:,0]*37+cell[:,1]*17)%5)==0;tree=STRtree(P);pts0=[]
coeffold=np.array([np.linalg.solve(np.c_[v[:,:2],np.ones(3)],v[:,2])for v in A]);coeffnew=np.array([np.linalg.solve(np.c_[v[:,:2],np.ones(3)],v[:,2])for v in B])
for p in pts[held]:
 ii=tree.query(Point(p[:2]),predicate='intersects')
 if len(ii):
  i=int(ii[0]);zold=float(np.r_[p[:2],1]@coeffold[i]);znew=float(np.r_[p[:2],1]@coeffnew[i]);pts0.append((p[2],zold,znew))
H=np.array(pts0);assert len(H)>150;old_err=abs(H[:,0]-H[:,1]);new_err=abs(H[:,0]-H[:,2]);assert np.median(new_err)<.55*np.median(old_err)
# Check independent municipal labels near affected actual triangles. Keep all,
# including any genuine curb top/bottom ambiguity, rather than tuning.
from acquire_terrain import to_xy
L=[]
for r in json.load(gzip.open(D/'distal_basin_survey_altitudes_cp62.json.gz','rt'))['records']:
 p=r['geo_point_2d'];xy=to_xy(p['lon'],p['lat']);i=tree.query(Point(xy),predicate='intersects')
 if len(i):
  i=int(i[0]);z=r['altitude_en_metre']-T.DATUM;z0=float(np.r_[xy,1]@coeffold[i]);z1=float(np.r_[xy,1]@coeffnew[i]);L.append({'id':r['id'],'source_z_m':z,'original_z_m':z0,'corrected_z_m':z1,'old_abs_error_m':abs(z0-z),'new_abs_error_m':abs(z1-z)})
assert len(L)>=5
# Identify boundary seams with unchanged faces sharing exact XY edge at any
# position; exact groups should all match same old coordinates/topology.
# At measured fine-coarse compositing edges, quantify difference to actual
# source edge on either side; no hole closure claim until actual rays.
O={'source_baseline_cp62':'e60c64cefdcea9f20733cf806e28546c849a3322','exact_actual_mesh_sha256':hashlib.sha256(sf.read_bytes()).hexdigest(),'source_grade_TIN_sha256':hashlib.sha256((D/'distal_exterior_grade_tin_cp65.npz').read_bytes()).hexdigest(),'source_total_faces':terrain['total_faces'],'source_total_vertices':terrain['total_vertices'],'source_supported_coarse_vertex_groups':list(candidate.values()),'excluded_source_groups':excluded,'affected_incident_face_ids':affected,'affected_projected_area_m2':region.area,'changed_vertex_count':len(changes),'all_affected_faces_coarse':max(affected)<62564,'affected_original_slope_max':max(norm_before),'affected_corrected_slope_max':max(norm_after),'affected_original_slope_p90':float(np.quantile(norm_before,.9)),'affected_corrected_slope_p90':float(np.quantile(norm_after,.9)),'held_source_points_count':len(H),'held_before_median_m':float(np.median(old_err)),'held_after_median_m':float(np.median(new_err)),'held_before_p90_m':float(np.quantile(old_err,.9)),'held_after_p90_m':float(np.quantile(new_err,.9)),'independent_municipal_source_checks':L,'candidate_face_xyz':{str(i):v.tolist()for i,v in zip(affected,B)},'limits':'Source-supported Z correction at same exact coarse corner coordinates, all coincident duplicates and incident source faces. No arbitrary interpolation inserted or materials changed; original coarse triangles remain linear approximation between corrected and unchanged vertices. Actual source-cell held representation samples are same flight used in full TIN, independent municipal labels separate. Exact frozen camera-support faces excluded. Need actual front-hit and physical seam/route check before selection.'}
(D/'distal_vertex_grade_cp66.json').write_text(json.dumps(O,indent=2)+'\n');print({k:v for k,v in O.items()if k not in ('source_supported_coarse_vertex_groups','excluded_source_groups','candidate_face_xyz','independent_municipal_source_checks')});print('municipal checks',L)
