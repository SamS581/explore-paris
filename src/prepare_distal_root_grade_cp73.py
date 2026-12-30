"""Source-supported basal grade candidate on exact original CP66 root mesh.
Full coincident original incident coverage, independent held source validation;
material-split descendants recompute only parent barycentric displacement.
No curb geometry and no arbitrary fill.
"""
import pathlib,json,gzip,hashlib,numpy as np,shapely,collections
from shapely.geometry import Polygon,Point
from shapely.ops import unary_union
from shapely.strtree import STRtree
import terrace_cp2 as T
from acquire_terrain import to_xy
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
meshfile=D/'actual_distal_grade_cell_mesh_cp71_cp72.npz';A=np.load(meshfile);L=np.load(D/'distal_full_grade_cell_cp72_diagnostic.npz');B=np.load(D/'distal_adjacent_base_grade_cp73.npz')
faces=[];labs=[]
for n in ('road','upper'):
 v=L[n+'_xyz'].astype(float);f=L[n+'_training_faces'];faces.extend(v[f]);labs += [n]*len(f)
P=[Polygon(v[:,:2])for v in faces];tree=STRtree(P)
bfaces=B['xyz'][B['training_faces']].astype(float);union=unary_union([Polygon(v[:,:2])for v in bfaces])
ids=A['root_face_ids'];FF=A['root_face_vertex_ids'];V=A['root_face_xyz'].astype(float);inc=collections.defaultdict(set);vertex={}
for j,(f,p) in enumerate(zip(FF,V)):
 for i,v in zip(f,p):
  i=int(i);inc[i].add(j)
  if i in vertex:assert np.array_equal(vertex[i],v)
  vertex[i]=v
g=A['root_coincident_group_vertex_ids'];off=A['root_coincident_group_offsets'];accepted=[];rejected=[];changes={};affected=set()
for a,b in zip(off,off[1:]):
 group=[int(i)for i in g[a:b]if int(i)in vertex]
 if not group:continue
 p=vertex[group[0]];idx=tree.query(Point(p[:2]),predicate='intersects')
 if not len(idx):continue
 z=[]
 for i in idx:
  v=faces[int(i)];w=np.linalg.solve(np.c_[v[:,:2],np.ones(3)],v[:,2]);z.append(float(np.r_[p[:2],1]@w))
 if max(z)-min(z)>.005:continue
 h=float(np.mean(z));d=h-p[2]
 if abs(d)<.04 or abs(d)>.4:continue
 I=set.union(*(inc[i]for i in group));errs=[];slope=[];rotations=[]
 for j in I:
  q=Polygon(V[j,:,:2]);diff=q.difference(union).area;errs.append(diff/q.area if q.area>1e-8 else 1.)
  n=np.cross(V[j,1]-V[j,0],V[j,2]-V[j,0]);slope.append(float(np.linalg.norm(n[:2])/abs(n[2]))if abs(n[2])>1e-9 else 100.)
  a=V[j].copy();a[np.isin(FF[j],group),2]=np.float32(h);nn=np.cross(a[1]-a[0],a[2]-a[0]);dot=float(n@nn/max(np.linalg.norm(n)*np.linalg.norm(nn),1e-15));rotations.append(dot)
 r={'original_vertex_ids':group,'source_old_xyz_m':p.tolist(),'source_station_cross_m':list(T.station(p[:2])),'source_target_z_m':h,'source_delta_m':d,'source_incident_face_ids':ids[sorted(I)].tolist(),'source_max_incident_unsupported_area_fraction':max(errs),'source_prior_max_slope':max(slope),'source_min_single_group_root_normal_dot':min(rotations)}
 # Complete root incidence support, ≤2% tiny TIN-edge coverage residual
 # acknowledged, no large unsupported face. Fit actual target per-side only.
 if max(errs)>.02 or max(slope)>.6 or min(rotations)<=.90:
  rejected.append(r);continue
 for i in group:changes[i]=float(np.float32(h))
 affected|=I;accepted.append(r)
affected=sorted(affected);assert len(accepted)>=12 and len(affected)>60
VN=V.copy()
for j in affected:
 for k,i in enumerate(FF[j]):
  if int(i)in changes:VN[j,k,2]=changes[int(i)]
N=np.cross(VN[affected,1]-VN[affected,0],VN[affected,2]-VN[affected,0]);N0=np.cross(V[affected,1]-V[affected,0],V[affected,2]-V[affected,0])
slope=np.linalg.norm(N[:,:2],axis=1)/np.maximum(abs(N[:,2]),1e-9);slope0=np.linalg.norm(N0[:,:2],axis=1)/np.maximum(abs(N0[:,2]),1e-9)
dot=(N*N0).sum(1)/np.maximum(np.linalg.norm(N,axis=1)*np.linalg.norm(N0,axis=1),1e-15);assert np.all(N[:,2]*N0[:,2]>0)and max(slope)<.6 and min(dot)>.90
P0=[Polygon(p[:,:2])for p in V];rt=STRtree(P0);aff=set(affected);region=unary_union([P0[i]for i in affected]);c0=np.array([np.linalg.solve(np.c_[v[:,:2],np.ones(3)],v[:,2])if P0[i].area>1e-10 else [0,0,0]for i,v in enumerate(V)]);c1=np.array([np.linalg.solve(np.c_[v[:,:2],np.ones(3)],v[:,2])if P0[i].area>1e-10 else [0,0,0]for i,v in enumerate(VN)])
def ground(pt,only=False):
 ii=[int(i)for i in rt.query(Point(pt),predicate='intersects')if P0[int(i)].area>1e-10 and(not only or int(i)in aff)]
 if not ii:return None
 z0=[float(np.r_[pt,1]@c0[i])for i in ii];z1=[float(np.r_[pt,1]@c1[i])for i in ii];return max(z0),max(z1),int(ii[np.argmax(z1)])
# Independent spatial-block held source cells (same .35m grid/1.05m block
# assignment as narrow per-side training). No held cells used in vertex fit.
held=[];held_xyz=[];baseheld=B['xyz'][B['held_cell_ids']].astype(float)
for p in baseheld:
 g0=ground(p[:2],only=True)
 if g0:held.append([float(p[2]),g0[0],g0[1]]);held_xyz.append({'source_xyz_m':p.tolist(),'prior_offline_affected_root_grade_m':g0[0],'candidate_offline_affected_root_grade_m':g0[1]})
E=np.array(held);assert len(E)>75
old=abs(E[:,0]-E[:,1]);new=abs(E[:,0]-E[:,2])
# Keep mean/median/p90 independent to reject broad bad grades.
metrics={'n':len(old),'old_median_m':float(np.median(old)),'new_median_m':float(np.median(new)),'old_p90_m':float(np.quantile(old,.9)),'new_p90_m':float(np.quantile(new,.9)),'improved_count':int(np.sum(new<old)),'worsened_gt_005m_count':int(np.sum(new-old>.05))}
# Reconstruct final material-split vertices as old stored XYZ plus barycentric
# displacement of exact original root parent. Never independently deform a
# split junction; all incident parent predictions must agree.
parentidx={int(j):i for i,j in enumerate(ids)};Fid=A['final_face_ids'];FV=A['final_face_xyz'].astype(float);FI=A['final_face_vertex_ids'];FP=A['final_face_root_parent_ids'];desc=collections.defaultdict(list);rootchanges=[];max_parent_diff=0.
for j,(p,face,v)in enumerate(zip(FP,FI,FV)):
 k=parentidx[int(p)];a=V[k];dz=VN[k,:,2]-a[:,2]
 if P0[k].area<1e-10:
  assert np.max(abs(dz))<1e-7
  continue
 w=np.linalg.solve(np.c_[a[:,:2],np.ones(3)].T,np.c_[v[:,:2],np.ones(3)].T).T
 dd=w@dz
 for i,p0,d in zip(face,v,dd):desc[int(i)].append((float(p0[2]),float(d),int(Fid[j]),int(FP[j])))
finalchange={};conflict=[]
for i,r in desc.items():
 z=[p[0]for p in r];d=[p[1]for p in r]
 assert max(z)-min(z)<.00001
 if max(abs(x)for x in d)<1e-8:continue
 gap=max(d)-min(d);max_parent_diff=max(max_parent_diff,gap)
 if gap>.00004:conflict.append({'vertex_id':i,'parent_displacement_difference_m':gap,'parents':r});continue
 finalchange[i]=float(np.float32(z[0]+np.mean(d)))
for i,h in changes.items():
 if i in finalchange:assert abs(finalchange[i]-h)<.00004
# Every source affected final descendant is already archived; no UV/material
# changes. Independent municipal level checks.
labels=[]
for r in json.load(gzip.open(D/'distal_basin_survey_altitudes_cp62.json.gz','rt'))['records']:
 xy=to_xy(*r['geo_shape']['geometry']['coordinates']);p=ground(xy,only=True)
 if p:
  z=r['altitude_en_metre']-T.DATUM;labels.append({'id':r['id'],'source_z_m':z,'old_grade_z_m':p[0],'candidate_grade_z_m':p[1],'old_error_m':abs(z-p[0]),'new_error_m':abs(z-p[1])})
eyes=[]
for k in ('distal_basin','distal_basin_translate2m'):
 a=json.load(open(F/f'scene_audit_{k}_candidate_cp62.json'));eye=np.array(a['actual_camera_xyz_m']);p=ground(eye[:2]);assert p
 eyes.append({'camera':k,'old_exact_eye_xyz_m':eye.tolist(),'old_original_ground_z_m':p[0],'candidate_predicted_ground_z_m':p[1],'old_eye_height_above_candidate_m':float(eye[2]-p[1]),'candidate_requalified_eye_xyz_m':[float(eye[0]),float(eye[1]),p[1]+1.65]})
fence=json.load(open(D/'distal_garden_fence_cp68.json'));posts=[]
for p in fence['qualified_posts']:
 g0=ground(p['xy_m'])
 if g0:posts.append({'source_post_id':p['id'],'old_ground_m':g0[0],'candidate_ground_m':g0[1],'source_ground_target_m':p['ground_test']['source_grade_z_m'],'candidate_ground_delta_m':g0[1]-g0[0]})
# Existing actual road/paving and basin mesh bindings need later actual checks.
# Gate frozen before view: median and p90 independent source improve by ≥15%,
# no material descendant seam disagreement, no held large-regression majority.
qualified=metrics['new_median_m']<.85*metrics['old_median_m'] and metrics['new_p90_m']<.85*metrics['old_p90_m'] and not conflict and metrics['worsened_gt_005m_count']<.10*metrics['n']
O={'source_mesh_snapshot_sha256':hashlib.sha256(meshfile.read_bytes()).hexdigest(),'source_adjacent_training_sha256':hashlib.sha256((D/'distal_adjacent_base_grade_cp73.npz').read_bytes()).hexdigest(),'source_per_side_training_sha256':hashlib.sha256((D/'distal_full_grade_cell_cp72_diagnostic.npz').read_bytes()).hexdigest(),'source_supported_original_groups':accepted,'source_rejected_unsupported_groups':rejected,'original_changed_vertex_count':len(changes),'all_affected_root_faces':ids[affected].tolist(),'affected_area_m2':region.area,'prior_max_slope':float(max(slope0)),'candidate_max_slope':float(max(slope)),'candidate_min_actual_root_normal_dot':float(min(dot)),'source_independent_held_metrics':metrics,'source_independent_held_xyz':held_xyz,'old_root_changes_z':changes,'candidate_final_vertex_changes_z':finalchange,'candidate_final_vertex_count':len(finalchange),'max_split_parent_displacement_disagreement_m':max_parent_diff,'split_parent_conflicts':conflict,'independent_older_municipal_label_checks':labels,'requalified_camera_support_diagnostic':eyes,'source_fence_post_support_diagnostic':posts,'qualified_offline_gate':qualified,'limits':'Source-supported original CP66 roots, smooth basal grade only (real curb later exact physical breakline), full incident coverage ≥98%, per-side target training, broader adjacent ground training coverage and independent held evaluation. Every material descendant follows root displacement, no topology/UV/material change. Actual root/descendant, fence, route, old/frozen and requalified eye gate required; no new walk claim.'}
(D/'distal_root_grade_candidate_cp73.json').write_text(json.dumps(O,indent=2)+'\n');print({k:v for k,v in O.items()if k in ('original_changed_vertex_count','affected_area_m2','source_independent_held_metrics','candidate_final_vertex_count','max_split_parent_displacement_disagreement_m','qualified_offline_gate','requalified_camera_support_diagnostic','source_fence_post_support_diagnostic')});print('conflict',len(conflict),'roots',len(affected),'labels',len(labels));assert qualified,'offline source/physical seam gate failed; do not render'
