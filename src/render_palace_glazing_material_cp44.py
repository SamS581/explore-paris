"""Isolated generic dark dielectric glazing analogue from CP42 saved scene.
No geometry, source roof, frame, reveal, light or camera edited.
"""
import bpy,argparse,sys,json,pathlib,hashlib,struct,math
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
P=argparse.ArgumentParser();P.add_argument('--render',action='store_true');P.add_argument('--camera',choices=('right_palace_roof','palace_glazing_center'),default='right_palace_roof');A=P.parse_args(sys.argv[sys.argv.index('--')+1:]if '--' in sys.argv else [])
J=json.load(open(D/'palace_glazing_material_cp44.json'));old_audit=json.load(open(F/'scene_audit_cp42.json'));S=bpy.context.scene
K=['cp42_right_glass','cp42_left_glass'];old=bpy.data.materials['Generic recessed dark window'];assert all(bpy.data.objects[k].data.materials[0]==old for k in K)
def digest(o):
 h=hashlib.sha256();m=o.data
 for v in m.vertices:h.update(struct.pack('<3f',*v.co))
 for p in m.polygons:h.update(struct.pack('<I',len(p.vertices)));h.update(struct.pack('<'+'I'*len(p.vertices),*p.vertices))
 return h.hexdigest()
M={o.name:tuple(m.name for m in o.data.materials)for o in S.objects if o.type=='MESH'}
H={n:digest(bpy.data.objects[n])for n in M if n.startswith(('cp42_','cp40_right_'))}
C=J['proposed_generic_dark_dielectric'];m=old.copy();m.name='CP44 generic dielectric dark interior glazing analogue';m.diffuse_color=(*C['base_color'],1)
B=m.node_tree.nodes.get('Principled BSDF')
for k,v in [('Base Color',(*C['base_color'],1)),('Metallic',C['metallic']),('Roughness',C['roughness']),('IOR',C['ior']),('Specular IOR Level',C['specular_ior_level']),('Transmission Weight',C['transmission'])]:
 assert not B.inputs[k].is_linked;B.inputs[k].default_value=v
for n in K:bpy.data.objects[n].data.materials[0]=m
M2={o.name:tuple(m.name for m in o.data.materials)for o in S.objects if o.type=='MESH'};assert set(n for n in M if M[n]!=M2[n])==set(K)
assert all(digest(bpy.data.objects[n])==h for n,h in H.items())
q=next(q for q in old_audit['camera_checks']if q['name']==A.camera);S.camera=bpy.data.objects['AUDIT '+A.camera];assert math.dist(S.camera.location,q['position_m'])<1e-5 and S.camera.data.lens==q['lens_mm']
assert abs(S.view_settings.exposure+.70)<1e-6 and S.render.resolution_x==640 and S.render.resolution_y==360 and S.cycles.samples==10
audit={'baseline_cp42':'25d2b66fbcaecd02e78a28ea5561a51e81d33c9b','source_fit':J,'actual_changed_materials':[{'object':n,'before':M[n],'after':M2[n],'geometry_sha256':H[n]}for n in K],'actual_unchanged_mesh_material_bindings':len(M)-len(K),'actual_aperture_and_roof_geometry_hashes_unchanged':H,'actual_exposure':float(S.view_settings.exposure),'actual_bsdf':{'base_color':list(B.inputs['Base Color'].default_value[:3]),'metallic':B.inputs['Metallic'].default_value,'roughness':B.inputs['Roughness'].default_value,'ior':B.inputs['IOR'].default_value,'specular_ior_level':B.inputs['Specular IOR Level'].default_value,'transmission':B.inputs['Transmission Weight'].default_value},'actual_camera':q,'limits':'Generic nonmetal dark interior-backed glazing analogue, no exact photo reflection/material scan. Existing closed architectural scene has no transparent interior. CP43 not mixed, aperture geometry unchanged.'}
(F/f'scene_audit_{A.camera}_cp44.json').write_text(json.dumps(audit,indent=2)+'\n');print(json.dumps(audit,indent=2),flush=True)
if A.render:
 S.render.filepath=str(F/f'{A.camera}_day_raw_cp44.png');bpy.ops.render.render(write_still=True)
