"""CP66 exact measured grade correction of 28 source-supported coarse vertices.
Original CP62 topology, material, UV, XY and all source-basin gates unchanged.
"""
import sys,pathlib,runpy,json,gzip,hashlib,math,argparse,collections,numpy as np
from mathutils import Vector
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof';P=argparse.ArgumentParser();P.add_argument('--render',action='store_true');P.add_argument('--camera',choices=('distal_basin','distal_basin_translate2m'),default='distal_basin');A=P.parse_args(sys.argv[sys.argv.index('--')+1:]if '--'in sys.argv else [])
sys.argv=[sys.argv[0],'--','--camera',A.camera];G=runpy.run_path(str(R/'src/render_distal_basin_crescent_cp62.py'))
import bpy,terrace_cp2 as T
S=bpy.context.scene;dg=bpy.context.evaluated_depsgraph_get();J=json.load(open(D/'distal_vertex_grade_cp66.json'));B=json.load(open(F/'distal_vertex_grade_boundary_test_cp66.json'));Q=json.load(gzip.open(D/'actual_distal_exterior_geometry_cp65.json.gz','rt'));K=json.load(gzip.open(F/'distal_exterior_identity_cp63.json.gz','rt'));L=json.load(gzip.open(F/'distal_vertex_grade_ray_test_cp66.json.gz','rt'));assert hashlib.sha256((D/'actual_distal_exterior_geometry_cp65.json.gz').read_bytes()).hexdigest()==J['exact_actual_mesh_sha256'];assert B['summary']['changed_control_extra_count']==39 and B['summary']['changed_control_extra_improved']==39
name='IGN terrain, 25 m grid, ground datum at tower';o=bpy.data.objects[name];m=o.data;assert (len(m.vertices),len(m.polygons))==(J['source_total_vertices'],J['source_total_faces'])
# Exact pre-edit snapshot and incidence: every local duplicate and all actual
# global incident faces must match the previously reviewed source candidate.
for f in Q['objects'][name]['local_faces']:
 p=m.polygons[f['face_id']];assert list(p.vertices)==f['vertex_ids']and p.material_index==f['material_index'];assert np.array_equal(np.array([list(m.vertices[i].co)for i in p.vertices]),np.array(f['xyz']))
changes={};inc={}
for r in J['source_supported_coarse_vertex_groups']:
 for i in r['vertex_ids']:
  assert list(m.vertices[i].co)==r['old_xyz_m'];changes[i]=r['source_z_m'];inc[i]=set()
affected=set()
for p in m.polygons:
 ids=set(p.vertices).intersection(changes)
 if ids:
  affected.add(p.index)
  for i in ids:inc[i].add(p.index)
assert len(changes)==28 and affected==set(J['affected_incident_face_ids']) and len(affected)==18
for r in J['source_supported_coarse_vertex_groups']:assert set.union(*(inc[i]for i in r['vertex_ids']))==set(r['incident_face_ids'])
def ray(x,y,z=18):
 h,p,n,i,ob,M=S.ray_cast(dg,Vector((x,y,z)),Vector((0,0,-1)),distance=50)
 return (ob.original.name,float(p.z))if h else None
base=json.load(open(F/f'distal_basin_identity_{A.camera}_cp62.json'));W=json.load(open(F/f'scene_audit_{A.camera}_candidate_cp62.json'))
frozen_physical=[]
for k in ('predeclared_catch_hits','predeclared_controls'):
 for r in base[k]:frozen_physical.append((r['xy_m'],ray(*r['xy_m'])))
for q in W['actual_crest_surface_rays']:frozen_physical.append((q['point_xy_m'],ray(*q['point_xy_m'])))
assert len(frozen_physical)==154
route=G['route'];support_names=G['support_names']
def support(x,y):
 a=[]
 for n in support_names:
  obj=bpy.data.objects.get(n)
  if obj:
   h,p,nn,i=obj.ray_cast(Vector((x,y,150)),Vector((0,0,-1)),distance=300)
   if h:a.append((float(p.z),n))
 return max(a)if a else None
before_route=[support(*r)for r in route];assert len(before_route)==417
camera_anchors=[]
for r in base['positions']:
 p=Vector(r['position_m']);h=ray(p.x,p.y,p.z+.5);assert h and h[0]==r['support_object'] and abs(h[1]-r['support_z_m'])<.002;camera_anchors.append((p,r,h))
# Record original geometry/UV/material/flags checksum before same actual vertex-only edit.
def arrays():
 V=np.empty(len(m.vertices)*3,np.float32);m.vertices.foreach_get('co',V);V=V.reshape(-1,3);LL=np.empty(len(m.loops),np.int32);m.loops.foreach_get('vertex_index',LL);M=np.empty(len(m.polygons),np.int32);m.polygons.foreach_get('material_index',M);smooth=np.empty(len(m.polygons),np.bool_);m.polygons.foreach_get('use_smooth',smooth);U=[]
 for u in m.uv_layers:
  a=np.empty(len(m.loops)*2,np.float32);u.data.foreach_get('uv',a);U.append((u.name,a.tobytes()))
 return V,LL.tobytes(),M.tobytes(),smooth.tobytes(),U
V0,*orig=arrays();bindings={x.name:tuple(k.name for k in x.data.materials)for x in S.objects if x.type=='MESH'}
for i,z in changes.items():m.vertices[i].co.z=z
m.update();bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get();V1,*after=arrays()
assert np.array_equal(V0[:,:2],V1[:,:2]) and set(np.flatnonzero(V0[:,2]!=V1[:,2]))==set(changes) and orig==after
assert bindings=={x.name:tuple(k.name for k in x.data.materials)for x in S.objects if x.type=='MESH'}
for i in affected:
 p=m.polygons[i];a=np.array([list(m.vertices[j].co)for j in p.vertices]);assert np.max(abs(a-np.array(J['candidate_face_xyz'][str(i)])))<.00002
# All basin/crest and old physical controls still same.
def samehit(a,b):return bool(a)==bool(b)and (not a or a[0]==b[0] and abs(a[1]-b[1])<.002)
assert all(samehit(h,ray(*p))for p,h in frozen_physical)
after_route=[support(*r)for r in route];assert all(bool(a)==bool(b)and(not a or a[1]==b[1]and abs(a[0]-b[0])<.001)for a,b in zip(before_route,after_route))
for pos,r,h in camera_anchors:
 assert samehit(h,ray(pos.x,pos.y,pos.z+.5))
 for z in(.25,.85,1.4):
  for j in range(8):
   t=j*math.tau/8;ok,*rest=S.ray_cast(dg,Vector((pos.x,pos.y,r['support_z_m']+z)),Vector((math.cos(t),math.sin(t),0)),distance=.24);assert not ok
# All 912 actual rays agree with separately calculated offline predicted
# grade-only geometry; left dark patch and nonaffected controls unchanged.
actual=[];cnt=collections.Counter();errmax=0.;source_controls={(r['camera'],tuple(r['pixel_xy']))for r in B['sparse_control_source_rechecks']if r['improved']};oldcontrol=0
for key,c in K['cameras'].items():
 for r,p in zip(c['records'],L['records'][key]):
  assert r['pixel_xy']==p['pixel_xy'];h,x,n,i,ob,M=S.ray_cast(dg,Vector(r['origin_m']),Vector(r['direction']),distance=3000);a=r['actual_first'];b=p['candidate'];assert h and b and ob.original.name==b['object']and i==b['face'],(key,r['pixel_xy'],i,b)
  err=(x-Vector(b['point_m'])).length;assert err<.003;errmax=max(errmax,err);view=float(-n.dot(Vector(r['direction'])));assert (view>0)==(b['front_cosine']>0)
  if r['control']and p['status']!='identical':
   q=p['independent_source_grade_at_new_hit'];assert(q and q['improved'])or(key,tuple(r['pixel_xy']))in source_controls
   assert view>0;oldcontrol+=1
  if r['label']=='left_black_patch' or p['status']=='identical':assert ob.original.name==a['object']and i==a['face'] and (x-Vector(a['hit_m'])).length<.002
  cnt[(key,r['label'],p['status'],view>0)]+=1
  actual.append({'camera':key,'pixel_xy':r['pixel_xy'],'label':r['label'],'control':r['control'],'actual_object':ob.original.name,'actual_face':i,'actual_xyz':list(x),'actual_view_front_cosine':view,'source_requalified':bool(r['control']and p['status']!='identical')})
assert len(actual)==912 and oldcontrol==294
O={'actual_camera':A.camera,'actual_all_912_predicted_first_hits_match':True,'actual_max_offline_ray_delta_m':errmax,'actual_changed_source_vertex_count':len(changes),'actual_affected_incident_faces':sorted(affected),'actual_other_vertex_heights_unchanged':len(V0)-len(changes),'actual_all_XY_topology_UV_material_and_shading_flags_unchanged':True,'actual_cp62_catch_crest_and_controls_unchanged':len(frozen_physical),'actual_connector_route_417_unchanged':len(route),'actual_camera_anchors_and_24cm_clearance_unchanged':len(camera_anchors),'actual_changed_independently_source_requalified_controls':oldcontrol,'actual_unchanged_controls':512-oldcontrol,'actual_counts':[{'key':list(k),'count':v}for k,v in cnt.most_common()],'actual_records':actual,'limits':J['limits']+' CP66 retains same aerial source material; appearance not altered.'}
(F/f'scene_audit_{A.camera}_cp66.json').write_text(json.dumps(O,indent=2)+'\n');print({k:v for k,v in O.items()if k!='actual_records'},flush=True)
if A.render:S.render.filepath=str(F/f'{A.camera}_day_raw_cp66.png');bpy.ops.render.render(write_still=True)
