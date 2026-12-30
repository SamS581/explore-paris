"""CP54 integrate only scoped qualified CP44 dielectric glazing into the
exact CP53 source-grounded CP47 walls + clipped lower ribbon scene.
CP42 experimental architecture remains baseline; CP41 optional and CP2 main
stay untouched. No CP43/49/50 materials or unsupported geometry.
"""
import sys,pathlib,json,gzip,runpy,argparse,hashlib,struct,math
from mathutils import Vector
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof';D=R/'data'
P=argparse.ArgumentParser();P.add_argument('--render',action='store_true');P.add_argument('--camera',choices=('palace_glazing_center','right_palace_roof_translate2m'),default='right_palace_roof_translate2m');A=P.parse_args(sys.argv[sys.argv.index('--')+1:]if '--'in sys.argv else [])
sys.argv=[sys.argv[0],'--','--camera',A.camera];runpy.run_path(str(R/'src/render_clipped_ribbons_cp53.py'))
import bpy
S=bpy.context.scene;dg=bpy.context.evaluated_depsgraph_get();J=json.load(open(D/'palace_glazing_material_cp44.json'));B=json.load(open(F/'scene_audit_cp42.json'));Q=json.load(open(F/f'scene_audit_{A.camera}_cp53.json'))
assert len(Q['actual_route_lost_support'])==0 and len(Q['actual_route_support_changes'])==0 and Q['actual_overheads_removed']==81 and len(Q['actual_supported_eye_checks'])==11
K=['cp42_right_glass','cp42_left_glass'];old=bpy.data.materials['Generic recessed dark window'];assert all(bpy.data.objects[k].data.materials[0]==old for k in K)
def digest(o):
 h=hashlib.sha256();m=o.data
 for v in m.vertices:h.update(struct.pack('<3f',*v.co))
 for p in m.polygons:h.update(struct.pack('<I',len(p.vertices)));h.update(struct.pack('<'+'I'*len(p.vertices),*p.vertices))
 return h.hexdigest()
M={o.name:tuple(m.name for m in o.data.materials)for o in S.objects if o.type=='MESH'};H={n:digest(bpy.data.objects[n])for n in M}
# Exact CP44 independently actual-qualified material; original two object slots only.
C=J['proposed_generic_dark_dielectric'];m=old.copy();m.name='CP44 generic dielectric dark interior glazing analogue';m.diffuse_color=(*C['base_color'],1);bs=m.node_tree.nodes.get('Principled BSDF')
for k,v in [('Base Color',(*C['base_color'],1)),('Metallic',C['metallic']),('Roughness',C['roughness']),('IOR',C['ior']),('Specular IOR Level',C['specular_ior_level']),('Transmission Weight',C['transmission'])]:
 assert not bs.inputs[k].is_linked;bs.inputs[k].default_value=v
for n in K:bpy.data.objects[n].data.materials[0]=m
bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get()
M2={o.name:tuple(m.name for m in o.data.materials)for o in S.objects if o.type=='MESH'};assert set(n for n in M if M[n]!=M2[n])==set(K);assert H=={n:digest(bpy.data.objects[n])for n in M}
# Re-run source 28 CP42 aperture recess rays against full combined geometry.
apertures=[]
for f in B['isolated_palace_glazing_cp42']['source_fit']['facades']:
 side=f['side'];name='cp42_'+side+'_glass'
 for q in f['predeclared_actual_rays']:
  z=q['target_z_m'];o=Vector((*q['outside_xy_m'],z));target=Vector((*q['glazing_target_xy_m'],z))
  hit,pt,normal,i,obj,mat=S.ray_cast(dg,o,(target-o).normalized(),distance=3.)
  assert hit and obj.original.name==name,(side,q,obj.name if hit else None)
  err=(pt-target).length;assert err<.001
  apertures.append({'side':side,'object':obj.original.name,'target_m':list(target),'actual_m':list(pt),'abs_residual_m':err})
assert len(apertures)==28
# No changed sky, exposure, geometry, or other material binding.
assert abs(S.view_settings.exposure+.7)<1e-6 and S.cycles.samples==10 and S.render.resolution_x==640 and S.render.resolution_y==360
camera=next(q for q in B['camera_checks']if q['name']==A.camera);S.camera=bpy.data.objects['AUDIT '+A.camera];assert math.dist(S.camera.location,camera['position_m'])<1e-5 and S.camera.data.lens==camera['lens_mm']
result={'verified_components':{'CP44':'d3e58e08eae2a9da3581842dedfea13e8be83e89','CP47':'13c70f44e36876df76700e9c2f0bf9a6a30d0fda','CP53':'a4dc76d1a4fe425af325521990ede5539dea32a7'},'underlying_experimental_cp42':'25d2b66fbcaecd02e78a28ea5561a51e81d33c9b','optional_prior_cp41':'48cc12aec3b77635a8426a5015eee01062a5ef7d','main_retained_cp2':'0050e03ee1d8d55cc0f26aee6928177cdb2a8e83','actual_full_mesh_geometry_hashes_unchanged_vs_CP53':H,'actual_changed_material_bindings':[{ 'object':n,'before':M[n],'after':M2[n]}for n in K],'actual_unchanged_bindings':len(M)-2,'actual_glazing_rays':apertures,'actual_glazing_shader':{'base_color':list(bs.inputs['Base Color'].default_value[:3]),'metallic':bs.inputs['Metallic'].default_value,'roughness':bs.inputs['Roughness'].default_value,'ior':bs.inputs['IOR'].default_value,'specular_ior_level':bs.inputs['Specular IOR Level'].default_value,'transmission':bs.inputs['Transmission Weight'].default_value},'actual_cp53_source_overheads_removed':Q['actual_overheads_removed'],'actual_cp53_route_support_samples':Q['actual_route_support_samples'],'actual_cp53_route_support_lost':Q['actual_route_lost_support'],'actual_cp53_route_grade_changes':Q['actual_route_support_changes'],'actual_cp53_supported_eyes':Q['actual_supported_eye_checks'],'actual_camera':camera,'limits':'Only qualified CP44 materials on exact CP53 geometry with CP47 walls. CP42 underlying right-only roof architecture remains experimental and broader scene not selected. Generic glazing appearance, source-held clear geometry, no exact photo reflectance or lifelike quality claim.'}
(F/f'scene_audit_{A.camera}_cp54.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({'all_geometry_hashes':len(H),'unchanged_materials':len(M)-2,'actual_aperture_rays':len(apertures),'max_recess_residual_m':max(x['abs_residual_m']for x in apertures),'actual_route_clear':len(Q['actual_route_lost_support'])==0,'actual_overheads_removed':Q['actual_overheads_removed']},indent=2),flush=True)
if A.render:S.render.filepath=str(F/f'{A.camera}_day_raw_cp54.png');bpy.ops.render.render(write_still=True)
