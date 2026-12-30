"""Exact source local geometry prediction for new far-crossing black seam.
Actual raw pixel mask + frozen projection recovered from prior actual rays;
local geometry prediction only, actual full-scene rays/sun audit still needed.
"""
import pathlib,json,gzip,numpy as np,hashlib,collections
from scipy.spatial.transform import Rotation
from PIL import Image
import terrace_cp2 as T
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
raw=F/'distal_basin_crosswalk_day_raw_cp74.png';base=F/'distal_basin_crosswalk_day_raw_baseline_cp73.png';X=np.asarray(Image.open(base).convert('RGB'),float)/255.;Y=np.asarray(Image.open(raw).convert('RGB'),float)/255.;l0=X.mean(2);l1=Y.mean(2)
# Frozen candidate dark pixels newly visible in raw, same independent pose.
target=[];controls=[]
for y in range(165,181):
 for x in range(250,391):
  if l1[y,x]<.27 and l0[y,x]>.45:target.append((x,y))
  elif (x%8==0 and y%3==0)and l1[y,x]>.48:controls.append((x,y))
assert len(target)>15
# Recover exact camera normalized view-frame from prior actual ray directions
# (same physical camera lens, aspect and resolution). No guessed projection.
K=json.load(gzip.open(F/'distal_road_identity_cp69.json.gz','rt'));C=json.load(open(F/'scene_audit_distal_basin_candidate_cp62.json'));rot0=Rotation.from_euler('xyz',C['actual_camera_rotation']);r=K['cameras']['distal_basin']['pixels'];pix=np.asarray([a['pixel_xy']for a in r],float);d=np.asarray([a['direction']for a in r]);local=rot0.inv().apply(d);q=local[:,:2]/(-local[:,2:3]);A=np.c_[pix,np.ones(len(pix))];coef=np.linalg.lstsq(A,q,rcond=None)[0];err=float(np.max(abs(A@coef-q)));assert err<1e-5
C1=json.load(open(F/'scene_audit_distal_basin_crosswalk_cp74.json'));org=np.array(C1['actual_source_crossing_camera_xyz']);rot=Rotation.from_euler('xyz',C1['actual_source_crossing_camera_rotation'])
# Exact current CP73 terrain vertices from actual local CP71 snapshot and
# verified candidate Z-only change. CP74 material subdivisions preserve plane.
M=np.load(D/'actual_distal_grade_cell_mesh_cp71_cp72.npz');J=json.load(open(D/'distal_root_grade_candidate_cp73.json'));V=M['final_face_xyz'].astype(float);Z={int(i):z for i,z in J['candidate_final_vertex_changes_z'].items()}
for j,f in enumerate(M['final_face_vertex_ids']):
 for k,i in enumerate(f):
  if int(i)in Z:V[j,k,2]=np.float32(Z[int(i)])
tri=list(V);meta=[{'object':'IGN terrain, 25 m grid, ground datum at tower','cp73_face_id':int(i),'root_parent_id':int(p),'material_index':int(m)}for i,p,m in zip(M['final_face_ids'],M['final_face_root_parent_ids'],M['final_face_material_index'])]
Q=json.load(gzip.open(D/'actual_distal_grade_cell_geometry_cp71_cp72.json.gz','rt'))['objects'];P0=json.load(gzip.open(D/'outer_crosswalk_candidate_cp74.json.gz','rt'));clips={(r['object'],r['face_id']):r for r in P0['exact_proxy_face_clips']}
for n in ('paving','road'):
 for r in Q[n]['local_faces']:
  i=r['face_id'];v=np.array(r['xyz']);k=(n,i)
  if k in clips:
   for z in clips[k]['outside_residual_triangles_xyz']:tri.append(np.array(z));meta.append({'object':n,'cp73_face_id':i,'retained_proxy_residual':True})
  else:
   for j in range(1,len(v)-1):tri.append(v[[0,j,j+1]]);meta.append({'object':n,'cp73_face_id':i,'retained_proxy_residual':False})
tri=np.array(tri);v0=tri[:,0];e1=tri[:,1]-v0;e2=tri[:,2]-v0;n=np.cross(e1,e2);N=n/np.maximum(np.linalg.norm(n,axis=1)[:,None],1e-12)
def cast(o,d):
 p=np.cross(np.broadcast_to(d,e2.shape),e2);det=np.einsum('ij,ij->i',e1,p);ok=abs(det)>1e-10
 s=o-v0;u=np.zeros(len(det));u[ok]=np.einsum('ij,ij->i',s[ok],p[ok])/det[ok];q=np.cross(s,e1);k=np.zeros(len(det));k[ok]=q[ok]@d/det[ok];dist=np.zeros(len(det));dist[ok]=np.einsum('ij,ij->i',e2[ok],q[ok])/det[ok];ok&=(u>=-1e-7)&(k>=-1e-7)&(u+k<=1.0000001)&(dist>.0001)&(dist<80)
 if not np.any(ok):return None
 i=np.flatnonzero(ok)[int(np.argmin(dist[ok]))];hit=o+d*dist[i];return {**meta[i],'xyz_m':hit.tolist(),'station_cross_m':list(T.station(hit[:2])),'depth_m':float(dist[i]),'geometric_normal':N[i].tolist(),'view_front':bool(N[i]@(-d)>0)}
rows=[];counts=collections.Counter()
for label,arr in [('new_dark',target),('bright_control',controls)]:
 for x,y in arr:
  p=np.r_[x,y,1]@coef;d=rot.apply([p[0],p[1],-1]);d/=np.linalg.norm(d);hit=cast(org,d);rows.append({'label':label,'pixel_xy':[x,y],'origin_m':org.tolist(),'direction':d.tolist(),'baseline_luma':float(l0[y,x]),'candidate_luma':float(l1[y,x]),'offline_local_first_hit':hit})
  counts[(label,hit['object']if hit else'local_mesh_miss',hit['cp73_face_id']if hit else None,hit['view_front']if hit else None)]+=1
O={'source_candidate_raw_sha256':hashlib.sha256(raw.read_bytes()).hexdigest(),'source_baseline_raw_sha256':hashlib.sha256(base.read_bytes()).hexdigest(),'projection_actual_prior_ray_fit_max_abs':err,'source_new_dark_pixels':len(target),'source_bright_controls':len(controls),'offline_local_geometry_counts':[{'key':list(k),'count':v}for k,v in counts.most_common()],'records':rows,'limits':'Actual raw mask, exact recovered projection, local CP73 terrain/CP74 clipped old paving and road source mesh only. Offline first hit not definitive actual full scene or Cycles shading; actual source/sun/normal ray cache audit required. No geometry change.'}
(D/'crosswalk_exit_offline_cp76.json.gz').write_bytes(gzip.compress(json.dumps(O,separators=(',',':')).encode(),mtime=0));print('dark',len(target),'controls',len(controls),'proj err',err);print(O['offline_local_geometry_counts'][:20])
