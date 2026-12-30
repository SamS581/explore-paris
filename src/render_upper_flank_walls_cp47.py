"""Physical-source flank retaining faces, from exact CP42 saved scene.
Actual ray identity, source-face contact, and unchanged camera clearance gates.
First matched native wide view, second predeclared 2m translated lower-eye.
"""
import bpy,argparse,sys,json,gzip,pathlib,math,collections
import numpy as np
from mathutils import Vector
R=pathlib.Path(__file__).resolve().parents[1];sys.path.insert(0,str(R/'src'));import terrace_cp2 as T
D=R/'data';F=R/'proof';S=bpy.context.scene
P=argparse.ArgumentParser();P.add_argument('--render',action='store_true');P.add_argument('--camera',choices=('palace_glazing_center','right_palace_roof_translate2m'),default='palace_glazing_center');A=P.parse_args(sys.argv[sys.argv.index('--')+1:]if '--'in sys.argv else [])
J=json.load(open(F/'upper_flank_retaining_fit_cp47.json'));N=np.load(D/'upper_flank_retaining_cp47.npz');V=N['vertices'];faces=N['faces'];kind=N['face_kind']
Q=json.load(open(F/'palace_void_actual_identity_cp45.json')) if (F/'palace_void_actual_identity_cp45.json').exists() else json.load(gzip.open(F/'palace_void_actual_identity_cp45.json.gz','rt'))
base=json.load(open(F/'scene_audit_cp42.json'));mat=bpy.data.materials['Warm limestone approximation']
# Exact saved original physical illumination/camera. Use same generic stone
# scan prior scene uses, not new source texture or color.
assert abs(S.view_settings.exposure+.7)<1e-6 and S.cycles.samples==10 and S.render.resolution_x==640 and S.render.resolution_y==360
before={o.name:len(o.data.polygons)for o in S.objects if o.type=='MESH'}
K={}
for side in ('left','right'):
 f=faces[np.char.startswith(kind,side)];ids=np.unique(f);lookup={int(x):i for i,x in enumerate(ids)};ff=[[lookup[int(i)]for i in p]for p in f]
 m=bpy.data.meshes.new('CP47 '+side+' measured retaining geometry');m.from_pydata(V[ids].tolist(),[],ff);m.update()
 o=bpy.data.objects.new('cp47_'+side+'_source_flank_wall',m);bpy.context.collection.objects.link(o);m.materials.append(mat)
 uv=m.uv_layers.new(name=mat.get('pbr_uv_name','World UV'));scale=float(mat.get('pbr_scale_m',3.))
 for p in m.polygons:
  n=p.normal;axis=max(range(3),key=lambda i:abs(n[i]));u,v=(0,1)if axis==2 else((1,2)if axis==0 else(0,2))
  for li in p.loop_indices:
   q=m.vertices[m.loops[li].vertex_index].co;uv.data[li].uv=q[u]/scale,q[v]/scale
 K[side]=o.name
bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get()
assert all(len(bpy.data.objects[n].data.polygons)==c for n,c in before.items())
def ray(o,p,dist=3000):
 h,x,n,i,ob,M=S.ray_cast(dg,Vector(o),Vector(p).normalized(),distance=dist)
 return {'object':ob.original.name,'point':list(x),'normal':list(n),'face':i}if h else None
# Use exact previously saved full-scene first hit and traverse same ray.
pred={tuple(i['pixel_xy']):q['side']for q in J['sides']for i in q['predicted_prior_ray_occlusion']}
origin=Vector(Q['camera']['position_m']);actual=[]
for r in Q['records']:
 old=r['actual_first']
 if not old:continue
 p=Vector(old['hit_m']);hit=ray(origin,p-origin);name=hit['object']if hit else None
 target=pred.get(tuple(r['pixel_xy']));actual.append({'pixel_xy':r['pixel_xy'],'label':r['label'],'predicted_side':target,'actual':hit,'prior':old['object'],'retaining_hit':name in K.values()})
qualified=[x for x in actual if x['predicted_side']]
confirmed=sum(x['actual']['object']==K[x['predicted_side']]for x in qualified if x['actual'])
control=sum(x['retaining_hit']for x in actual if x['label']=='central_control')
assert confirmed>=190 and control==0,(confirmed,control)
# 1m station across each source fit: actual horizontal ray must recover new
# front face at the measured fitted height band; separately probe floor/cap
# surroundings and report any missing source contact (not walkable).
contact=[]
for q in J['sides']:
 side=q['side'];lo,hi=q['cross_extent_m'];cent=q['full_source_plane_center_cross_m'];a,b,c=q['front_plane_s_coef_c_z'];mid=q['fit_center_cross_m']
 def zfit(name,x):
  k,m=q['fits'][name]['coef'];return k+m*(x-mid)
 for x in np.r_[lo+.25,np.arange(lo+.75,hi-.25,1),hi-.25]:
  low=zfit('lower',x);top=zfit('cap',x);zz=(low+top)*.5;st=a+b*(x-cent)+c*(zz-20)
  p=(*T.xy(st+1,x),zz);hit=ray(p,(-T.U[0],-T.U[1],0),2);assert hit and hit['object']==K[side],(side,x,hit)
  h=np.array(hit['point']);err=abs(T.station(h[:2])[0]-st);assert err<.003
  lower=ray((*T.xy(st+.45,x),low+1),(0,0,-1),2);upper=ray((*T.xy(st-.25,x),top+1),(0,0,-1),2)
  contact.append({'side':side,'cross_m':float(x),'actual_face_residual_m':float(err),'expected_lower_z':low,'actual_lower':lower,'expected_cap_z':top,'actual_cap':upper})
# No new object may intersect the fixed map connector corridor in plan.
# No stairs or route geometry changed. Actual supported lower camera body
# and all saved previously body-checked eyes must remain clear.
cams=[]
for q in base['camera_checks']:
 if 'actual_support_m'not in q:continue
 pos=Vector(q['position_m']);r=ray(pos,(0,0,-1),6);assert r and r['object'] not in K.values() and abs(r['point'][2]-q['actual_support_m'])<.001,(q['name'],r)
 obstacle=[]
 for z0 in [.35,1.10,1.60]:
  o=Vector((pos.x,pos.y,r['point'][2]+z0))
  for i in range(16):
   ang=i*math.tau/16;h=ray(o,(math.cos(ang),math.sin(ang),0),.24)
   if h:obstacle.append(h['object'])
 assert not obstacle,(q['name'],obstacle)
 cams.append({'name':q['name'],'support_m':r['point'][2],'eye_height_m':pos.z-r['point'][2],'body_radius_m':.24,'actual_obstacle_hits':obstacle})
out={'baseline':'CP42 exact saved scene, no CP44 color or CP43 roof changes','actual_source_wall_objects':list(K.values()),'actual_prior_mesh_count_unchanged':len(before),'actual_predicted_ray_count':len(qualified),'actual_confirmed_wall_first_hits':confirmed,'actual_control_wall_first_hits':control,'actual_rays':actual,'actual_surface_contact_rays':contact,'actual_camera_checks':cams,'source_fit':J,'limits':'Source-constrained vertical wall and cap strip only. No new route authorization, no novel carving or measured material claim. Grade contact rays recorded separately; absent support not fabricated. New translated view is not an exact matched baseline unless corresponding prior actual exists.'}
(F/f'scene_audit_{A.camera}_cp47.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({'actual_confirmed':confirmed,'actual_control':control,'contact_n':len(contact),'max_face_residual':max(x['actual_face_residual_m']for x in contact),'actual_floor_support_count':sum(x['actual_lower']is not None for x in contact),'actual_cap_support_count':sum(x['actual_cap']is not None for x in contact),'camera_support_count':len(cams)},indent=2),flush=True)
S.camera=bpy.data.objects['AUDIT '+A.camera]
if A.render:
 S.render.filepath=str(F/f'{A.camera}_day_raw_cp47.png');bpy.ops.render.render(write_still=True)
