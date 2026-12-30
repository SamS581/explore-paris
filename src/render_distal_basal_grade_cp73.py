"""CP73 broad source-grounded basal grade, exact original-root displacement.
Physical preflight independent of rendering; source curb remains absent.
Old fixed cameras and separately requalified 1.65m eyes. No new route claim.
"""
import sys,pathlib,runpy,json,gzip,hashlib,argparse,math,collections,numpy as np
from mathutils import Vector
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof';D=R/'data'
P=argparse.ArgumentParser();P.add_argument('--render',action='store_true');P.add_argument('--camera',choices=('distal_basin','distal_basin_translate2m'),default='distal_basin');P.add_argument('--eye',choices=('fixed','requalified'),default='fixed');A=P.parse_args(sys.argv[sys.argv.index('--')+1:]if '--'in sys.argv else [])
sys.argv=[sys.argv[0],'--','--camera',A.camera];G=runpy.run_path(str(R/'src/render_distal_sidewalk_cp71.py'));G68=G['G'];G67=G68['G']
import bpy,terrace_cp2 as T
S=bpy.context.scene;dg=bpy.context.evaluated_depsgraph_get();name='IGN terrain, 25 m grid, ground datum at tower';o=bpy.data.objects[name];m=o.data
J=json.load(open(D/'distal_root_grade_candidate_cp73.json'));meshfile=D/'actual_distal_grade_cell_mesh_cp71_cp72.npz';Q=np.load(meshfile);assert J['qualified_offline_gate'] and hashlib.sha256(meshfile.read_bytes()).hexdigest()==J['source_mesh_snapshot_sha256']
base_mesh=json.load(gzip.open(D/'actual_distal_grade_cell_geometry_cp71_cp72.json.gz','rt'));assert base_mesh['terrain_npz_sha256']==J['source_mesh_snapshot_sha256']
# Exact original root mapping and physical predecessor snapshots.
rootV=G67['V'];rootFF=G67['FF'];rootids=Q['root_face_ids'];assert np.array_equal(rootFF[rootids],Q['root_face_vertex_ids'])and np.array_equal(rootV[rootFF[rootids]],Q['root_face_xyz'])
nv=len(m.vertices);nf=len(m.polygons);V=np.empty(nv*3,np.float32);m.vertices.foreach_get('co',V);V=V.reshape(-1,3);ff=np.empty(len(m.loops),np.int32);m.loops.foreach_get('vertex_index',ff);ff=ff.reshape(-1,3)
parmap=G67['MAP'][G['MAP']];finalids=Q['final_face_ids'];assert np.array_equal(ff[finalids],Q['final_face_vertex_ids'])and np.array_equal(V[ff[finalids]],Q['final_face_xyz'])and np.array_equal(parmap[finalids],Q['final_face_root_parent_ids'])
mi=np.empty(nf,np.int32);m.polygons.foreach_get('material_index',mi);smooth=np.empty(nf,np.bool_);m.polygons.foreach_get('use_smooth',smooth);norm=np.empty(nf*9,np.float32);m.corner_normals.foreach_get('vector',norm);CN=norm.reshape(nf,3,3)
assert np.array_equal(mi[finalids],Q['final_face_material_index'])and np.array_equal(smooth[finalids],Q['final_face_use_smooth'])
UV=[]
for j,u in enumerate(m.uv_layers):
 b=np.empty(nf*6,np.float32);u.data.foreach_get('uv',b);uv=b.reshape(nf,3,2);assert np.array_equal(uv[finalids],Q[f'final_uv_{j}']);UV.append(b)
affectedroots=set(J['all_affected_root_faces']);affected=np.flatnonzero(np.isin(parmap,list(affectedroots)));changed={int(k):v for k,v in J['candidate_final_vertex_changes_z'].items()};rootchanged={int(k):v for k,v in J['old_root_changes_z'].items()}
assert len(rootchanged)==18 and len(changed)==76 and len(affectedroots)==78 and set(affected).issubset(set(finalids))
assert set(np.flatnonzero(np.any(np.isin(ff,list(changed)),axis=1))).issubset(set(affected))
old_eye_location=S.camera.location.copy();old_eye_rotation=S.camera.rotation_euler.copy()
def direct_ground(x,y,start=150):
 h,p,n,i=o.ray_cast(Vector((x,y,start)),Vector((0,0,-1)),distance=300);return {'z_m':float(p.z),'face':int(i),'root_face':int(parmap[i])}if h else None
def cast(x,y,z=18):
 h,p,n,i,ob,M=S.ray_cast(dg,Vector((x,y,z)),Vector((0,0,-1)),distance=50);return {'object':ob.original.name,'z_m':float(p.z),'face':int(i)}if h else None
def same(a,b,tol=.002):return bool(a)==bool(b)and(not a or a['object']==b['object']and abs(a['z_m']-b['z_m'])<tol)
def support(x,y):
 a=[]
 for n in G['support_names']:
  ob=bpy.data.objects.get(n)
  if ob:
   h,p,nn,i=ob.ray_cast(Vector((x,y,150)),Vector((0,0,-1)),distance=300)
   if h:a.append((float(p.z),n))
 return max(a)if a else None
oldphysical=[(p,cast(*p))for p,h in G['physical']];assert len(oldphysical)==154
route=G['route'];oldroute=[support(*p)for p in route];assert len(oldroute)==417
eye_old=[]
for pos,r,h in G['anchors']:
 a=cast(pos.x,pos.y,pos.z+.5);assert a and a['object']==r['support_object']and abs(a['z_m']-r['support_z_m'])<.002
 eye_old.append((pos,r,a))
# Independent source held coordinates, no held fit used.
held=[]
for p in J['source_independent_held_xyz']:
 xyz=p['source_xyz_m'];h=direct_ground(*xyz[:2]);assert h
 held.append({**p,'actual_old_terrain':h})
assert len(held)==294
# Freeze prior actual foreground and older control rays including fences.
rayref=json.load(gzip.open(F/'distal_road_identity_cp69.json.gz','rt'));oldrays=[]
for cam,doc in rayref['cameras'].items():
 for r in doc['pixels']:
  h,p,n,i,ob,M=S.ray_cast(dg,Vector(r['origin_m']),Vector(r['direction']),distance=3000);assert h
  oldrays.append({'camera':cam,'pixel_xy':r['pixel_xy'],'origin_m':r['origin_m'],'direction':r['direction'],'old_object':ob.original.name,'old_face':int(i),'old_xyz':list(p)})
for r in G68['oldrays']:
 h,p,n,i,ob,M=S.ray_cast(dg,Vector(r['origin_m']),Vector(r['direction']),distance=3000);assert h
 oldrays.append({'camera':r['camera'],'pixel_xy':r['pixel_xy'],'label':r['label'],'origin_m':r['origin_m'],'direction':r['direction'],'old_object':ob.original.name,'old_face':int(i),'old_xyz':list(p)})
assert len(oldrays)==3520+912
# Source proxy overlap diagnostic: old mapped crosswalk/road model can
# intersect corrected measured-grade terrain. Quantify real physical cause.
proxy_samples=[]
for obname in ('paving','road'):
 for f in base_mesh['objects'][obname]['local_faces']:
  v=np.array(f['xyz'],float);assert len(v)==4
  for a in np.linspace(.05,.95,9):
   for b in np.linspace(.05,.95,9):
    p=(1-a)*(1-b)*v[0]+a*(1-b)*v[1]+a*b*v[2]+(1-a)*b*v[3]
    h=direct_ground(*p[:2])
    if h and h['root_face']in affectedroots:proxy_samples.append({'object':obname,'face':f['face_id'],'proxy_xyz_m':p.tolist(),'old_terrain_z_m':h['z_m'],'old_proxy_minus_terrain_m':float(p[2]-h['z_m'])})
# Deform only exact original-root descendants; preserve all stored XY/topology,
# materials and UV. Rotate normals by physically changed parent plane.
VN=V.copy()
for i,z in changed.items():VN[i,2]=z
assert np.array_equal(VN[:,:2],V[:,:2])and np.sum(VN[:,2]!=V[:,2])==len(changed)
rootN=rootV.copy()
for i,z in rootchanged.items():rootN[i,2]=z
rot={}
for p in affectedroots:
 ii=rootFF[p];a=rootV[ii].astype(float);b=rootN[ii].astype(float)
 n0=Vector(np.cross(a[1]-a[0],a[2]-a[0])).normalized();n1=Vector(np.cross(b[1]-b[0],b[2]-b[0])).normalized();assert n0.dot(n1)>.90;rot[p]=n0.rotation_difference(n1)
CNnew=CN.copy()
for i in affected:
 q=rot[int(parmap[i])]
 CNnew[i]=np.asarray([list(q@Vector(v))for v in CN[i]],dtype=np.float32)
m.vertices.foreach_set('co',VN.ravel());m.update()
try:m.normals_split_custom_set(CNnew.reshape(-1,3))
except TypeError:m.normals_split_custom_set(CNnew.reshape(-1,3).tolist())
m.update();bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get()
chk=np.empty(nv*3,np.float32);m.vertices.foreach_get('co',chk);assert np.array_equal(chk.reshape(-1,3),VN)
chkidx=np.empty(len(ff)*3,np.int32);m.loops.foreach_get('vertex_index',chkidx);assert np.array_equal(chkidx.reshape(-1,3),ff)
chkm=np.empty(nf,np.int32);m.polygons.foreach_get('material_index',chkm);assert np.array_equal(chkm,mi)
chks=np.empty(nf,np.bool_);m.polygons.foreach_get('use_smooth',chks);assert np.array_equal(chks,smooth)
for j,u in enumerate(m.uv_layers):
 b=np.empty(nf*6,np.float32);u.data.foreach_get('uv',b);assert np.array_equal(b,UV[j])
actualcn=np.empty(nf*9,np.float32);m.corner_normals.foreach_get('vector',actualcn);actualcn=actualcn.reshape(nf,3,3);dot=(actualcn*CNnew).sum(axis=2)/np.maximum(np.linalg.norm(actualcn,axis=2)*np.linalg.norm(CNnew,axis=2),1e-9);angle=np.degrees(np.arccos(np.clip(dot,-1,1)));assert np.quantile(angle,.99)<.4 and max(angle.ravel())<5.
# Held actual terrain supports independent source. Do not rely on predicted
# root grades if existing actual terrain overlaps.
for r in held:
 h=direct_ground(*r['source_xyz_m'][:2]);assert h;r['actual_candidate_terrain']=h
source=np.array([r['source_xyz_m'][2]for r in held]);e0=abs(source-np.array([r['actual_old_terrain']['z_m']for r in held]));e1=abs(source-np.array([r['actual_candidate_terrain']['z_m']for r in held]));metrics={'n':len(e0),'old_median_m':float(np.median(e0)),'candidate_median_m':float(np.median(e1)),'old_p90_m':float(np.quantile(e0,.9)),'candidate_p90_m':float(np.quantile(e1,.9)),'worsened_gt_005m_count':int(np.sum(e1-e0>.05))}
assert metrics['candidate_median_m']<.85*metrics['old_median_m'] and metrics['candidate_p90_m']<.85*metrics['old_p90_m'] and metrics['worsened_gt_005m_count']<.1*len(e0),metrics
for r in proxy_samples:
 h=direct_ground(*r['proxy_xyz_m'][:2]);assert h;r['new_terrain_z_m']=h['z_m'];r['new_proxy_minus_terrain_m']=r['proxy_xyz_m'][2]-h['z_m']
# Re-anchor exact same mapped fence to new source-qualified actual ground.
posts=G68['posts'];links=G68['links'];oldbase=G68['base_actual'];newbase={};newfoot=[]
for id,p in posts.items():
 x,y=p['xy_m'];old=oldbase[id];h=direct_ground(x,y,old+1.4);assert h
 z=h['z_m'];src=p['ground_test']['source_grade_z_m'];assert abs(z-src)<.22,(id,z,src)
 samples=[z]
 for j in range(8):
  t=j*math.tau/8;rad=.88*p['mapped_radius_m'];h=direct_ground(x+rad*math.cos(t),y+rad*math.sin(t),old+1.4);assert h;samples.append(h['z_m'])
 assert max(samples)-min(samples)<.11
 newbase[id]=z;newfoot.append({'id':id,'xy_m':[x,y],'old_actual_ground_z_m':old,'source_ground_z_m':src,'new_actual_ground_z_m':z,'new_footprint_9_sample_z_m':samples,'base_bottom_m':min(samples)-.035,'base_top_m':max(samples)+.012})
B=G68['Batch'];bases=B('cp73_source_reanchored_bases');stem=B('cp73_source_reanchored_posts');rail=B('cp73_source_reanchored_rails');foot={r['id']:r for r in newfoot}
for id,p in posts.items():
 f=foot[id];x,y=p['xy_m'];z=newbase[id];bases.tube((x,y,f['base_bottom_m']),(x,y,f['base_top_m']),p['mapped_radius_m'],16);stem.tube((x,y,z-.025),(x,y,z+.42),.065/2,12)
railprobes=[]
for ln in links:
 xy=np.array(ln['path_xy_m']);ds=np.r_[0,np.cumsum(np.linalg.norm(np.diff(xy,axis=0),axis=1))];a,b=ln['post_ids'];z0=newbase[a]+.40;z1=newbase[b]+.40;zz=z0+(z1-z0)*ds/ds[-1]
 for p,q,h,k in zip(xy,xy[1:],zz,zz[1:]):rail.tube((*p,h),(*q,k),.045/2,10,extra=.006)
 for r in ln['segment_ground_probes']:
  p=np.array(r['xy_m']);v=xy[1:]-xy[:-1];d=np.clip(np.sum((p-xy[:-1])*v,axis=1)/np.maximum(np.sum(v*v,axis=1),1e-12),0,1);near=xy[:-1]+d[:,None]*v;err=np.linalg.norm(near-p,axis=1);i=int(err.argmin());assert err[i]<.002
  z=float((1-d[i])*zz[i]+d[i]*zz[i+1]);h=direct_ground(*p,r['rail_center_z_m']+.6);assert h;clear=z-h['z_m'];assert .24<clear<.58,(ln['id'],clear);railprobes.append({'source_line_id':ln['id'],'xy_m':p.tolist(),'new_rail_center_m':z,'new_actual_ground_m':h['z_m'],'new_clearance_m':clear})
fence_names=['cp68_low_garden_post_footings','cp68_low_garden_fence_posts','cp68_low_garden_single_bar'];fence_delta={}
for n,b in zip(fence_names,(bases,stem,rail)):
 ob=bpy.data.objects[n];m0=ob.data;assert len(m0.vertices)==len(b.v)and len(m0.polygons)==len(b.f)
 for p,f in zip(m0.polygons,b.f):assert tuple(p.vertices)==tuple(f)
 a=np.empty(len(m0.vertices)*3,np.float32);m0.vertices.foreach_get('co',a);v=np.asarray(b.v,dtype=np.float32);fence_delta[n]=float(np.max(abs(v-a.reshape(-1,3))));m0.vertices.foreach_set('co',v.ravel());m0.update()
bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get()
for id,p in posts.items():
 x,y=p['xy_m'];z=newbase[id];h=cast(x,y,z+1.1);assert h and h['object']in fence_names and abs(h['z_m']-(z+.42))<.035
for r in railprobes:
 h=cast(*r['xy_m'],r['new_rail_center_m']+.1);assert h and h['object']in fence_names and abs(h['z_m']-r['new_rail_center_m']-.0225)<.032
# Prior source basin/crest and old connector unchanged.
physical_changes=[]
for p,h in oldphysical:
 q=cast(*p)
 if not same(h,q):physical_changes.append({'xy_m':list(p),'old':h,'new':q})
assert not physical_changes,physical_changes
afterroute=[support(*p)for p in route];assert all(bool(a)==bool(b)and(not a or a[1]==b[1]and abs(a[0]-b[0])<.001)for a,b in zip(oldroute,afterroute))
# Requalify both real mapped source eye supports. Prior cameras remain fixed
# for visual comparison; separate physically supported 1.65m eyes.
eyes=[]
sourceeye=json.load(open(F/'distal_full_grade_cell_cp72.json'))['road']['old_camera_support_reference_diagnostic']
for i,(pos,r,old) in enumerate(eye_old):
 h=cast(pos.x,pos.y,pos.z+.7);assert h and h['object']not in fence_names
 target=sourceeye[i]['source_tin_support_z_m'];assert abs(h['z_m']-target)<.15
 olderr=abs(old['z_m']-target);newerr=abs(h['z_m']-target);assert newerr<=olderr+.02
 for z in(.25,.85,1.4):
  for j in range(8):
   t=j*math.tau/8;hit,*rest=S.ray_cast(dg,Vector((pos.x,pos.y,h['z_m']+z)),Vector((math.cos(t),math.sin(t),0)),distance=.24);assert not hit
 eyes.append({'camera':('distal_basin','distal_basin_translate2m')[i],'old_support':old,'new_support':h,'source_tin_ground_m':target,'old_source_error_m':olderr,'new_source_error_m':newerr,'old_exact_eye_xyz_m':list(pos),'fixed_eye_new_clearance_m':pos.z-h['z_m'],'requalified_1p65m_eye_xyz_m':[pos.x,pos.y,h['z_m']+1.65]})
# Old fixed ray controls: unaffected geometry must remain identical; changes
# limited to source-qualified terrain parent or reanchored measured fence.
rc=collections.Counter();raychanged=[];maxunchanged=0.
for r in oldrays:
 h,p,n,i,ob,M=S.ray_cast(dg,Vector(r['origin_m']),Vector(r['direction']),distance=3000);assert h
 new=ob.original.name;old=r['old_object'];err=(p-Vector(r['old_xyz'])).length
 if new==old and i==r['old_face']and err<.002:status='unchanged';maxunchanged=max(maxunchanged,err)
 else:
  a=old==name and int(parmap[r['old_face']])in affectedroots;b=new==name and int(parmap[i])in affectedroots
  fs=old in fence_names or new in fence_names
  assert a or b or fs, (r,new,i,err)
  status='source_ground_or_reanchored_fence';raychanged.append({**r,'new_object':new,'new_face':int(i),'new_xyz':list(p),'delta_m':err})
 rc[(r['camera'],status)]+=1
O={'camera':A.camera,'eye_mode':A.eye,'source_original_root_count':len(rootchanged),'actual_changed_descendant_vertices':len(changed),'actual_affected_root_faces':len(affectedroots),'actual_affected_final_faces':len(affected),'actual_exact_xy_topology_uv_material_unchanged':True,'actual_physical_parent_rotated_normal_p99_deg':float(np.quantile(angle,.99)),'actual_normal_encoding_max_deg':float(max(angle.ravel())),'physical_candidate_held_metrics':metrics,'physical_held_records':held,'actual_proxy_overlap_samples':proxy_samples,'proxy_new_terrain_above_old_proxy_count':sum(r['new_proxy_minus_terrain_m']<-.002 for r in proxy_samples),'proxy_old_terrain_above_old_proxy_count':sum(r['old_proxy_minus_terrain_m']<-.002 for r in proxy_samples),'actual_source_fence_posts_reanchored':newfoot,'actual_source_rail_ground_probes':railprobes,'actual_fence_coordinate_max_change_m':fence_delta,'actual_154_basin_crest_unchanged':len(oldphysical),'actual_417_connector_unchanged':len(route),'actual_requalified_eye_supports':eyes,'actual_all_frozen_rays_count':len(oldrays),'actual_frozen_ray_counts':[{'camera':k[0],'status':k[1],'count':v}for k,v in rc.items()],'actual_max_unchanged_ray_error_m':maxunchanged,'actual_source_changed_rays':raychanged,'limits':'Source-supported basal grade, no actual curb yet. Genuine requalified corrected ground and fence supports may differ from provisional paving/road proxy; separately report fixed-coordinate image vs actual supported 1.65m eye. No new route claim, no material or topology change.'}
if A.eye=='requalified':
 i=0 if A.camera=='distal_basin'else 1;S.camera.location=Vector(eyes[i]['requalified_1p65m_eye_xyz_m']);S.camera.rotation_euler=old_eye_rotation
else:
 assert (S.camera.location-old_eye_location).length<.00001 and (S.camera.rotation_euler.to_quaternion().dot(old_eye_rotation.to_quaternion()))>.999999
(F/f'scene_audit_{A.camera}_{A.eye}_cp73.json').write_text(json.dumps(O,separators=(',',':'))+'\n');print({k:v for k,v in O.items()if k not in ('actual_proxy_overlap_samples','physical_held_records','actual_source_changed_rays','actual_source_rail_ground_probes','actual_source_fence_posts_reanchored')},flush=True)
if A.render:S.render.filepath=str(F/f'{A.camera}_{A.eye}_day_raw_cp73.png');bpy.ops.render.render(write_still=True)
