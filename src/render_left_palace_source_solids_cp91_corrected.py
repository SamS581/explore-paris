"""CP91 physical left source roof test on exact selected CP88 cache.
Run baseline and candidate separately, no scene save. Mandatory exact stored
source solid SHA and source actual preflight before any candidate placement.
No scene-wide photorealism claims; original generic vertical fascia and
native broad source shape only.
"""
import sys,pathlib,json,hashlib,subprocess,collections, numpy as np
import bpy
from mathutils import Vector
from bpy_extras.object_utils import world_to_camera_view
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
sys.path.insert(0,str(R/'src'))
from acquire_terrain import to_xy
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for q in iter(lambda:f.read(1024*1024),b''):h.update(q)
 return h.hexdigest()
C=F/'cp88_selected_cache_context_cp89.json';assert sha(C)=='cbd3caf1612848a5c385f9bcd5d13943096fd71432509423f4a247d5cabb2541'
J=json.load(open(C));assert J['source_CP88_fixed_semantic_audit_sha256']=='54c399e55571c5084d0a85049125a3bde0b8c802b23a7ce5d3c859fa8a951570'
assert sha(pathlib.Path(bpy.data.filepath))==J['serialized_blend_sha256']=='6f9864bad6e7d883963f97629dfaaecb1d7c82e84831ef267568f550f2dbdd3e'
Q=D/'left_palace_mns_tier_fit_cp91.json';assert sha(Q)=='1925a80e59b14163f6148675850759c0d86b34fc4134f58793c28383ce876b68'
T=json.load(open(Q));assert T['central_protected_source_cells_under88_5']==876 and T['central_very_low_source_cells_under85']==280
S=bpy.context.scene;bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get()
def cast(o,d,dist=3000):
 h,p,n,i,ob,M=S.ray_cast(dg,Vector(o),Vector(d),distance=dist)
 return {'object':ob.original.name,'face':int(i),'xyz_m':list(p),'normal':list(n)}if h else None
def same(a,b):
 return bool(a)==bool(b)and(not a or(a['object']==b['object']and np.linalg.norm(np.array(a['xyz_m'])-np.array(b['xyz_m']))<.002 and np.linalg.norm(np.array(a['normal'])-np.array(b['normal']))<.002))
def bindings():
 return {o.name:[o.data.name,len(o.data.vertices),len(o.data.polygons),[m.name for m in o.data.materials]]for o in S.objects if o.type=='MESH'}
assert bindings()==J['actual_scene_mesh_bindings']
def support(x,y):
 a=[]
 for n in J['source_support_object_names']:
  obj=bpy.data.objects.get(n)
  if obj:
   h,p,nn,i=obj.ray_cast(Vector((x,y,150)),Vector((0,0,-1)),distance=300)
   if h:a.append((float(p.z),n))
 return max(a)if a else None
def controls():
 for p,g,h in zip(J['source_route_xy_m'],J['actual_route_support'],J['actual_route_head_first_hits']):
  x=support(*p);assert bool(x)==bool(g) and(not x or x[1]==g[1] and abs(x[0]-g[0])<.001),(p,x,g)
  assert same(h,cast((*p,x[0]+.04),(0,0,1),2.16)if x else None)
 for r,h in J['source_protected_CP912']:assert same(h,cast(r['origin_m'],r['direction']))
 for r,h in J['source_protected_CP692']:assert same(h,cast(J['source_protected_CP692_origin_m'],r['direction']))
 for p,h in J['source_basin154']:assert same(h,cast((*p[:2],p[2]if len(p)>2 else 18),(0,0,-1),50))
 for p,h in J['source_fence74']:assert same(h,cast(p,(0,0,-1),50))
 for p,h in J['source_eyes2']:assert same(h,cast((*p[:2],p[2]+.5),(0,0,-1),50))
controls()

import argparse,gzip,math
P=argparse.ArgumentParser();P.add_argument('--mode',choices=('baseline','candidate'),required=True);P.add_argument('--camera',choices=('fixed','translated'),required=True);P.add_argument('--solids-sha',required=True);P.add_argument('--render',action='store_true')
A=P.parse_args(sys.argv[sys.argv.index('--')+1:]if '--'in sys.argv else [])
P0=F/'left_palace_native_preflight_cp91.json.gz';assert sha(P0)=='41030f10e606aa41c267a12c791cc40b32e3ab03b5ad8fd8d57fcd5d3ea781b1'
E=json.load(gzip.open(P0));assert E['all_prior_mesh_bindings_exact']==239
Z=D/'left_palace_source_solids_cp91.json.gz';assert sha(Z)==A.solids_sha
M=json.load(gzip.open(Z));assert M['source_fit_sha']==sha(Q) and M['source_actual_preflight_sha']==sha(P0)
assert M['source_centers_all_inside']==5912 and M['all_protected_lower_centers_outside']==876
assert M['old_roof_contact_bottom_z_m']==49.40 and M['upper_mid_contact_overlap_z_m']==.03
S0=E['source_cell_actual_supports'];B0=bindings()
for k,n in [('intermediate',4540),('upper',1372),('protected_lower',876)]:
 assert len(S0[k]['rows'])==n
 for q in S0[k]['rows']:
  assert same(q['hit'],cast((*q['xy_m'],100),(0,0,-1),100)),(k,q['rowcol'])
fixed=bpy.data.objects['AUDIT palace_glazing_center'];ep=E['existing_camera_source_visibility']['palace_glazing_center']
assert np.linalg.norm(np.array(fixed.matrix_world.translation)-np.array(ep['eye_position_m']))<.001
assert np.linalg.norm(np.array(fixed.rotation_euler)-np.array(ep['rotation']))<.0001 and fixed.data.lens==24
assert S.render.resolution_x==640 and S.render.resolution_y==360 and S.render.resolution_percentage==100
assert S.render.engine=='CYCLES' and S.cycles.samples==10 and S.render.threads==1
assert abs(S.view_settings.exposure-(-.7))<1e-6
if A.camera=='fixed':
 cam=fixed
else:
 # Predeclared +2m in actual camera's local right direction. Maintain
 # heading/lens and genuinely supported 1.65m eye, never raise eye to hide gaps.
 d=fixed.matrix_world.to_quaternion()@Vector((1,0,0));d.z=0;d.normalize()
 pos=fixed.matrix_world.translation+d*2.;g=support(pos.x,pos.y);assert g
 pos.z=g[0]+1.65
 cam=fixed.copy();cam.data=fixed.data.copy();cam.name='CP91 exact 2m translated palace eye';S.collection.objects.link(cam);cam.location=pos
bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get();S.camera=cam
pos=cam.matrix_world.translation;ground=support(pos.x,pos.y)
assert ground and abs(pos.z-ground[0]-1.65)<.002
def body_clear():
 # Full predeclared standing capsule center and eight .24m radial
 # vertical checks, same root support when present, no floating.
 q=[]
 for i in range(9):
  dx=0 if i==0 else .24*math.cos((i-1)*math.pi/4);dy=0 if i==0 else .24*math.sin((i-1)*math.pi/4)
  g=support(pos.x+dx,pos.y+dy);assert g and abs(g[0]-ground[0])<.15
  hit=cast((pos.x+dx,pos.y+dy,max(g[0],ground[0])+.04),(0,0,1),2.16)
  assert not hit,(i,hit);q.append([dx,dy,g,hit])
 return q
body=body_clear()
camera={'position_m':list(pos),'rotation':list(cam.rotation_euler),'lens_mm':cam.data.lens,'ground':list(ground),'eye_height_m':float(pos.z-ground[0]),'exposure':float(S.view_settings.exposure),'resolution':[S.render.resolution_x,S.render.resolution_y],'samples':S.cycles.samples}
if A.mode=='candidate':
 baseline=json.load(open(F/f'left_palace_{A.camera}_baseline_audit_cp91.json'))
 assert baseline['camera']==camera and baseline['source_solids_sha']==sha(Z),(baseline['camera'],camera,baseline['source_solids_sha'],sha(Z))
 for q in M['solids']:
  me=bpy.data.meshes.new(q['name']);me.from_pydata(q['vertices'],[],q['faces']);me.update()
  assert not me.validate(verbose=False,clean_customdata=False)
  ob=bpy.data.objects.new(q['name'],me);S.collection.objects.link(ob)
  me.materials.append(bpy.data.materials['Generic weathered zinc roofs'])
  me.materials.append(bpy.data.materials['Pale weathered ashlar, original generic limestone'])
  assert len(me.polygons)==len(q['material_indices'])
  for p,m in zip(me.polygons,q['material_indices']):p.material_index=m
 bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get()
 assert {k:v for k,v in bindings().items()if k in B0}==B0
 assert len(bindings())==len(B0)+2
 controls();assert body_clear()==body
 # Replay all exact selected cell centers. Upper is a strict subset of
 # intermediate; rays in upper must hit only upper, remainder mid.
 upper_set={tuple(q['rowcol'])for q in S0['upper']['rows']};assert len(upper_set)==1372
 shell={'intermediate':'cp91_left_palace_intermediate_source_shell','upper':'cp91_left_palace_upper_source_shell'}
 normals=[];hits_count=collections.Counter()
 for k in ('intermediate','upper'):
  for q in S0[k]['rows']:
   h=cast((*q['xy_m'],100),(0,0,-1),100)
   target='upper'if tuple(q['rowcol'])in upper_set else'intermediate'
   assert h and h['object']==shell[target] and h['normal'][2]>.999,(k,q['rowcol'],h)
   hits_count[(k,target)]+=1
 assert hits_count=={('intermediate','intermediate'):3168,('intermediate','upper'):1372,('upper','upper'):1372}
 for q in S0['protected_lower']['rows']:assert same(q['hit'],cast((*q['xy_m'],100),(0,0,-1),100)),q['rowcol']
 held=[]
 for k,limit in [('intermediate',.20),('upper',.15)]:
  residual=[]
  for q in T[k]['held_actual_probes']:
   h=cast((*q['xy_m'],100),(0,0,-1),100)
   assert h and h['object']==shell[k] and abs(h['xyz_m'][2]-q['model_z_rel_m'])<.003 and h['normal'][2]>.999,(q,h)
   residual.append(abs(h['xyz_m'][2]-q['source_z_rel_m']))
   held.append({'tier':k,'source':q,'actual_hit':h})
  # Fit's original full block holdout thresholds also apply to actual
  # predeclared 80 source targets per tier; never change thresholds.
  assert float(np.quantile(residual,.9))<limit,(k,np.quantile(residual,.9))
else:
 held=[];hits_count={}
# Preserve exact unchanged base sources and camera, compare source-held
# target visibility in both actuals without calling a photo a match.
vis={}
for k in ('intermediate','upper'):
 q=[Vector((*p['xy_m'],p['model_z_rel_m']))for p in T[k]['held_actual_probes']]
 out=[]
 for v in q:
  u=world_to_camera_view(S,cam,v);out.append([float(u.x),float(u.y),float(u.z)])
 vis[k]=out
O={'mode':A.mode,'camera':camera,'source_solids_sha':sha(Z),'source_CP88_cache_sha':J['serialized_blend_sha256'],'old_mesh_bindings_preserved':len(B0),'source_original_cell_preflight_counts':[4540,1372,876],'source_candidate_cell_hits':{str(k):v for k,v in hits_count.items()},'actual_held_targets':held,'actual_route_head_controls':417,'actual_source_CP912':912,'actual_source_CP692':692,'actual_basin':154,'actual_fence':74,'actual_original_eyes':2,'actual_camera_body_clearance_9':body,'actual_candidate_projected_holdouts':vis,'limits':'Broad native source plateau shell; source epoch unknown, inferred vertical fascia and generic material, no thin rims or central court plan/use, no roof access. Actual matched physical illustration not a real-photo reconstruction metric.'}
(F/f'left_palace_{A.camera}_{A.mode}_audit_cp91.json').write_text(json.dumps(O,indent=2)+'\n')
print('PASS CP91',A.mode,A.camera,'original 239 bindings, all source and 876 protected cells, 417/912/692/154/74/2 controls, actual9 body support',flush=True)
if A.render:
 S.render.filepath=str(F/f'left_palace_{A.camera}_{A.mode}_day_raw_cp91.png');bpy.ops.render.render(write_still=True)
