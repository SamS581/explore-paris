"""CP97 actual left cornice, source-bounded broad ledge and inferred fascia.
Exact CP91 cache replay, exact old 102 generic box faces only, no other
mesh/roof/glazing/material edits. New source-supported camera baseline and
candidate separately, fixed/translated exact prior pose from native audit.
"""
import sys,pathlib,json,gzip,hashlib,argparse,math,numpy as np
from mathutils import Vector,Euler
import bpy
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
P=argparse.ArgumentParser();P.add_argument('--mode',choices=('baseline','candidate'),required=True);P.add_argument('--camera',choices=('fixed','translated'),required=True);P.add_argument('--render',action='store_true');A=P.parse_args(sys.argv[sys.argv.index('--')+1:]if '--'in sys.argv else [])
geom=D/'left_palace_cornice_geometry_cp97.json.gz';assert sha(geom)=='8fa8074e50e4561494bf2d0abd8029201bb292b4c7c71f2e1d82fd96faba9a97';Q=json.load(gzip.open(geom))
pr=F/'left_palace_cornice_native_preflight_cp97.json.gz';assert sha(pr)=='c0e44bbcc0384d209be288e7f19c371e2c5a53e981bf2d8700bfe3e725f7a3f4';K=json.load(gzip.open(pr));assert K['native_preflight_gate'] and K['exact_old_ledge_faces_count']==102 and K['predeclared_selected_camera_name']=='trocadero_actual'
rp=R/'src/render_left_palace_source_solids_cp91_corrected.py';assert sha(rp)=='e07eb7e7e0b44baa44ded0b73e5d028682d7e0044670b0d13e9c6b9c8e74e0e4';s=rp.read_text();marker="(F/f'left_palace_{A.camera}_{A.mode}_audit_cp91.json').write_text";assert s.count(marker)==1
sys.argv=[sys.argv[0],'--','--solids-sha','d71d2945e798218ad7f6ae684c0b42caeb48aa1f650c0cec3e16e4ac19e566ee','--mode','candidate','--camera','fixed']
G={'__file__':str(rp),'__name__':'__main__'};exec(compile(s[:s.index(marker)],str(rp),'exec'),G)
S=bpy.context.scene;bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get();assert len(G['bindings']())==241 and len(G['held'])==160
def cast(o,d,dist=3000):
 h,p,n,i,ob,M=S.ray_cast(dg,Vector(o),Vector(d),distance=dist);return {'object':ob.original.name,'face':int(i),'xyz_m':list(p),'normal':list(n)}if h else None
def same(a,b):return bool(a)==bool(b)and(not a or(a['object']==b['object']and (Vector(a['xyz_m'])-Vector(b['xyz_m'])).length<.002 and (Vector(a['normal'])-Vector(b['normal'])).length<.002))
def prior():
 # Separate actual existing 28 central glazing,12 right flanking and135
 # right roof source probes from exact read-only CP97 preflight.
 for k in ('actual_prior_central_glaze','actual_prior_right_flank'):
  for r in K[k]:
   o=Vector(r['origin_m']);t=Vector(r['target_m']);h=cast(o,(t-o).normalized(),3);assert same(r['actual'],h),(k,r,h)
 for r in K['actual_prior_right_roof']:
  ob=bpy.data.objects[r['object']];z=r['actual_z_m'];x,y=r['xy_m'];h,p,n,i=ob.ray_cast(Vector((x,y,z+1)),Vector((0,0,-1)),distance=2);assert h and abs(p.z-z)<.002
 for r in G['held']:
  q=r['source'];assert same(r['actual_hit'],cast((*q['xy_m'],100),(0,0,-1),100))
 for r in G['S0']['protected_lower']['rows']:assert same(r['hit'],cast((*r['xy_m'],100),(0,0,-1),100))
 G['controls']();assert G['body_clear']()==G['body']
prior()
# Exact frozen supported-eye viewpoint from source-only native preflight.
plan=K['prior_camera_candidates']['trocadero_actual'][A.camera];assert plan['gate']
old_cam=bpy.data.objects['AUDIT trocadero_actual'];cam=old_cam.copy();cam.data=old_cam.data.copy();cam.name='CP97 left pavilion '+A.camera;S.collection.objects.link(cam)
cam.location=Vector(plan['position_m']);cam.rotation_euler=Euler(plan['rotation']);cam.data.lens=plan['lens_mm'];S.camera=cam
bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get()
pos=cam.matrix_world.translation
assert (pos-Vector(plan['position_m'])).length<.001
assert np.max(abs(np.array(cam.rotation_euler)-np.array(plan['rotation'])))<1e-6 and cam.data.lens==35.
assert S.render.resolution_x==640 and S.render.resolution_y==360 and S.cycles.samples==10 and S.render.threads==1 and abs(S.view_settings.exposure+.7)<1e-6
def body():
 g=G['support'](pos.x,pos.y);assert g and abs(pos.z-g[0]-1.65)<.002
 out=[]
 for r in plan['actual_body_probes']:
  a=G['support'](pos.x+r['dx'],pos.y+r['dy']);assert a and a[1]==r['ground'][1]and abs(a[0]-r['ground'][0])<.001
  h=cast((pos.x+r['dx'],pos.y+r['dy'],max(g[0],a[0])+.04),(0,0,1),2.16);assert h is None;out.append({'dx':r['dx'],'dy':r['dy'],'ground':list(a),'clearance':h})
 return list(g),out
ground,bc=body();camera={'position_m':list(pos),'rotation':list(cam.rotation_euler),'lens_mm':cam.data.lens,'ground':ground,'body_probes':bc,'exposure':float(S.view_settings.exposure),'resolution':[S.render.resolution_x,S.render.resolution_y],'samples':S.cycles.samples}
# Exact old box face/vertex identities frozen on the read-only scene.
obj=bpy.data.objects['palace_stone'];old=obj.data;V=[tuple(v.co)for v in old.vertices];remove=set()
for box in K['source_old_exact_ledge_faces']:
 ids=box['exact_matching_faces'];assert len(ids)==6 and not remove.intersection(ids)
 want=[Vector(v)for v in box['exact_expected_vertices_m']]
 for i in ids:
  p=old.polygons[i];assert len(p.vertices)==4 and all(min((Vector(V[v])-w).length for w in want)<.001 for v in p.vertices)
 remove.update(ids)
assert len(remove)==102 and len(old.uv_layers)==0 and not old.has_custom_normals
for r in K['source_wall_contact_checks']:
 t=Vector(r['target_m']);u=Vector((.713898831883992,-.7002488542187496,0));assert same(r['actual'],cast(t+u*.8,-u,2))
for r in K['source_held_top_old_hits']:
 x,y,z=r['source_probe']['source_xyz_m'];assert same(r['actual_old_topdown_hit'],cast((x,y,100),(0,0,-1),100))
B0=G['bindings']()
held=[];outer=[]
if A.mode=='candidate':
 base=json.load(open(F/f'left_palace_cornice_{A.camera}_baseline_audit_cp97.json'));assert base['camera']==camera and base['source_geometry_sha256']==sha(geom) and base['native_preflight_sha256']==sha(pr)
 # Remove only actual102 old narrow generic box faces, retain all old
 # vertices, unchanged remaining topology/material/smooth flags. No
 # other source structure or previous selected roof touched.
 keep=[p.index for p in old.polygons if p.index not in remove];faces=[tuple(old.polygons[i].vertices)for i in keep]
 m=bpy.data.meshes.new('palace_stone CP97 exact left ledge removal');m.from_pydata(V,[],faces);m.update()
 for material in old.materials:m.materials.append(material)
 for p,i in zip(m.polygons,keep):p.material_index=old.polygons[i].material_index;p.use_smooth=old.polygons[i].use_smooth
 assert len(m.vertices)==len(old.vertices) and len(m.polygons)==len(old.polygons)-102 and all(tuple(p.co)==tuple(r.co)for p,r in zip(m.vertices,old.vertices))
 assert all(tuple(p.vertices)==tuple(old.polygons[i].vertices)and p.material_index==old.polygons[i].material_index and p.use_smooth==old.polygons[i].use_smooth for p,i in zip(m.polygons,keep))
 obj.data=m
 # Source-supported top, inferred original lower fascia; unchanged same
 # existing palace stone material, no texture/lighting change.
 me=bpy.data.meshes.new('CP97 left source ledge original fascia');me.from_pydata(Q['vertices'],[],Q['faces']);me.update();assert not me.validate(verbose=False,clean_customdata=False)
 C=bpy.data.objects.new('cp97_left_palace_cornice',me);S.collection.objects.link(C);me.materials.append(old.materials[0]);assert len(me.vertices)==902 and len(me.polygons)==1800
 bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get();B=G['bindings']();assert set(B)==set(B0)|{C.name}
 for name,r in B0.items():
  if name==obj.name:assert B[name]==[m.name,r[1],r[2]-102,r[3]]
  else:assert B[name]==r,(name,B[name],r)
 # Actual existing wall contacts on retained stone object survive even
 # where new cornice should physically occlude them from outside.
 for r in K['source_wall_contact_checks']:
  t=Vector(r['target_m']);u=Vector((.713898831883992,-.7002488542187496,0));h,p,n,i=obj.ray_cast(t+u*.8,-u,distance=2);assert h and (p-t).length<.004
 for r in Q['actual_held_top_probes_inside_width']:
  x,y,z=r['source_xyz_m'];tz=r['plane_predicted_z_rel_m'];h,p,n,i=C.ray_cast(Vector((x,y,tz+.15)),Vector((0,0,-1)),distance=.4)
  assert h and abs(p.z-tz)<.003 and n.z>.9,(r,p,n)
  h2=cast((x,y,100),(0,0,-1),100);assert h2 and h2['object']==C.name and abs(h2['xyz_m'][2]-tz)<.003,(r,h2)
  held.append({'source':r,'actual':h2,'source_abs_residual_m':abs(h2['xyz_m'][2]-z),'plane_abs_residual_m':abs(h2['xyz_m'][2]-tz)})
 assert len(held)==31 and np.quantile([r['source_abs_residual_m']for r in held],.9)<.18
 prior();assert body()==(ground,bc)
 # Both predeclared supported views must see actual new source outer
 # fascia; no adaptive camera or shape based on result.
 W=np.array(Q['vertices']);nprofile=len(Q['profile_fraction_dz']);samples=[Vector((W[i*nprofile+1]+W[i*nprofile+2])/2)for i in range(0,len(W)//nprofile,4)]
 for name,p in K['prior_camera_candidates']['trocadero_actual'].items():
  eye=Vector(p['position_m']);hits=0
  for t in samples:
   d=t-eye;h=cast(eye,d.normalized(),float(d.length)+.10)
   if h and h['object']==C.name:hits+=1
  assert hits>=.70*len(samples),(name,hits,len(samples));outer.append({'camera':name,'actual_source_outer_hits':hits,'source_outer_samples':len(samples)})
O={'mode':A.mode,'camera':camera,'source_geometry_sha256':sha(geom),'native_preflight_sha256':sha(pr),'actual_old_box_faces_identified':len(remove),'actual_old_faces_removed':102 if A.mode=='candidate'else 0,'actual_prior_other_mesh_bindings':240,'actual_source_wall_contacts':17,'actual_source_held_top_targets':held,'actual_outer_visibility':outer,'actual_prior_controls':[417,912,692,154,74,2,160,876,28,12,135],'limits':'Source-constrained broad top/width; lower fascia original modeled inference with same existing stone. No exact architectural ornament, hidden structure or independent survey. Matched raw from supported eye, no source-photo accuracy metric or new path access.'}
(F/f'left_palace_cornice_{A.camera}_{A.mode}_audit_cp97.json').write_text(json.dumps(O,indent=2)+'\n')
print('PASS CP97',A.mode,A.camera,'old exact102 source contact17 prior controls, new held',len(held),'visibility',outer,flush=True)
if A.render:
 S.render.filepath=str(F/f'left_palace_cornice_{A.camera}_{A.mode}_day_raw_cp97.png');bpy.ops.render.render(write_still=True)
