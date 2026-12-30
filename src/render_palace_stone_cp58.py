"""CP58 generic scanned physical stone, CP57 exact geometry & light.
No arbitrary albedo increase, no documentary image projected into scene.
"""
import sys,pathlib,json,runpy,math,argparse,hashlib,struct
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof';D=R/'data';M=R/'materials'
P=argparse.ArgumentParser();P.add_argument('--render',action='store_true');P.add_argument('--camera',choices=('right_palace_roof_translate2m','palace_glazing_center'),default='palace_glazing_center');A=P.parse_args(sys.argv[sys.argv.index('--')+1:]if '--'in sys.argv else [])
sys.argv=[sys.argv[0],'--','--camera',A.camera];runpy.run_path(str(R/'src/render_palace_cornice_cp57.py'))
import bpy
S=bpy.context.scene;Q=json.load(open(D/'palace_stone_material_cp58.json'));scan=json.load(open(M/'palace_stone_grain_source_cp58.json'))
assert abs(S.view_settings.exposure+.70)<1e-6 and S.render.resolution_x==640 and S.render.resolution_y==360 and S.cycles.samples==10
S.camera=bpy.data.objects['AUDIT '+A.camera]
def digest(o):
 h=hashlib.sha256();m=o.data
 for v in m.vertices:h.update(struct.pack('<3f',*v.co))
 for p in m.polygons:
  h.update(struct.pack('<I',len(p.vertices)));h.update(struct.pack('<'+'I'*len(p.vertices),*p.vertices));h.update(struct.pack('<I?',p.material_index,p.use_smooth))
 h.update(struct.pack('<16f',*(v for row in o.matrix_world for v in row)))
 return h.hexdigest()
old=bpy.data.materials['Pale weathered ashlar, original generic limestone']
mesh=[o for o in S.objects if o.type=='MESH'];H={o.name:digest(o)for o in mesh};bindings={o.name:tuple(m.name for m in o.data.materials)for o in mesh}
O=[o for o in mesh if old in list(o.data.materials)];assert {'palace_stone','cp57_right_cornice'}<=set(o.name for o in O)
assert all(len(o.data.materials)==1 and o.data.materials[0]==old and len(o.data.uv_layers)==0 for o in O)
assert all(o.name in ('palace_stone','cp57_right_cornice') or o.name.startswith('cp40_right_') for o in O),[o.name for o in O]
mat=bpy.data.materials.new('CP58 generic smooth mineral stone CC0 scan at 1.5m');mat.use_nodes=True;mat.diffuse_color=(*Q['generic_target_linear_rgb'],1)
n=mat.node_tree.nodes;l=mat.node_tree.links;bs=n.get('Principled BSDF');bs.inputs['Metallic'].default_value=0.;bs.inputs['IOR'].default_value=1.46;bs.inputs['Transmission Weight'].default_value=0.;bs.inputs['Specular IOR Level'].default_value=.5
uv=n.new('ShaderNodeUVMap');uv.uv_map='CP58 world planar metre UV'
imgs={}
for r in scan['files']:
 p=M/r['file'];assert hashlib.sha256(p.read_bytes()).hexdigest()==r['sha256'];tex=n.new('ShaderNodeTexImage');tex.label=r['role']+' 1.5m physical tile';tex.image=bpy.data.images.load(str(p),check_existing=True);tex.image.colorspace_settings.name='sRGB'if r['role']=='diff'else'Non-Color';tex.extension='REPEAT';tex.interpolation='Linear';l.new(uv.outputs['UV'],tex.inputs['Vector']);imgs[r['role']]=tex
gain=n.new('ShaderNodeMixRGB');gain.blend_type='MULTIPLY';gain.inputs[0].default_value=1.;gain.inputs[2].default_value=(*Q['scan_linear_rgb_gain'],1);l.new(imgs['diff'].outputs['Color'],gain.inputs[1])
mix=n.new('ShaderNodeMixRGB');mix.inputs[0].default_value=Q['albedo_map_blend'];mix.inputs[1].default_value=(*Q['generic_target_linear_rgb'],1);l.new(gain.outputs[0],mix.inputs[2]);l.new(mix.outputs[0],bs.inputs['Base Color'])
rough=n.new('ShaderNodeMapRange');rough.inputs['From Min'].default_value=0.;rough.inputs['From Max'].default_value=1.;rough.inputs['To Min'].default_value=Q['generic_roughness_range'][0];rough.inputs['To Max'].default_value=Q['generic_roughness_range'][1];l.new(imgs['rough'].outputs['Color'],rough.inputs['Value']);l.new(rough.outputs['Result'],bs.inputs['Roughness'])
normal=n.new('ShaderNodeNormalMap');normal.space='TANGENT';normal.uv_map=uv.uv_map;normal.inputs['Strength'].default_value=Q['normal_strength'];l.new(imgs['normal'].outputs['Color'],normal.inputs['Color']);l.new(normal.outputs['Normal'],bs.inputs['Normal'])
tile=Q['physical_tile_width_m'];uv_audit=[]
for o in O:
 m=o.data;layer=m.uv_layers.new(name=uv.uv_map);layer.active_render=True;w=o.matrix_world;N=w.to_3x3().inverted().transposed()
 maxerr=0.;axes=[0,0,0]
 for p in m.polygons:
  v=(N@p.normal).normalized();a=max(range(3),key=lambda i:abs(v[i]));axes[a]+=1
  j,k=((1,2),(0,2),(0,1))[a]
  for ind in p.loop_indices:
   co=w@m.vertices[m.loops[ind].vertex_index].co
   u,v=co[j]/tile,co[k]/tile;layer.data[ind].uv=(u,v);maxerr=max(maxerr,abs(layer.data[ind].uv[0]*tile-co[j]),abs(layer.data[ind].uv[1]*tile-co[k]))
 assert maxerr<.001
 m.materials[0]=mat;uv_audit.append({'object':o.name,'faces':len(m.polygons),'vertices':len(m.vertices),'dominant_normal_axis_counts':axes,'max_uv_metre_reconstruction_error':maxerr})
assert all(digest(o)==H[o.name]for o in mesh)
changed=[o.name for o in mesh if tuple(m.name for m in o.data.materials)!=bindings[o.name]];assert set(changed)==set(o.name for o in O)
prior=json.load(open(F/f'scene_audit_{A.camera}_cp57.json'))
J={'baseline_cp57':Q['baseline_commit'],'source_fit':Q,'actual_uv_audit':uv_audit,'actual_mesh_hashes_unchanged':H,'actual_changed_exact_material_bindings':changed,'actual_unchanged_mesh_material_bindings':len(mesh)-len(changed),'actual_physical_tile_m':tile,'actual_exposure':S.view_settings.exposure,'actual_camera_m':list(S.camera.location),'actual_camera_lens_mm':S.camera.data.lens,'actual_prior_source_top_held':len(prior['actual_top_held_rays']),'actual_prior_roof_held':prior['actual_prior_upper_roof_held_rays'],'actual_prior_central_recesses':prior['actual_prior_central_recess_rays'],'actual_prior_flanking_recesses':prior['actual_prior_flanking_recess_rays'],'actual_prior_tread_footings':prior['actual_prior_stair_gate'],'actual_prior_route_support':prior['actual_prior_route_support_samples'],'actual_prior_route_support_lost':prior['actual_prior_route_support_lost'],'limits':Q['limits']}
(F/f'scene_audit_{A.camera}_cp58.json').write_text(json.dumps(J,indent=2)+'\n');print(json.dumps({k:J[k]for k in J if k.startswith('actual_')and k!='actual_mesh_hashes_unchanged'},indent=2),flush=True)
if A.render:S.render.filepath=str(F/f'{A.camera}_day_raw_cp58.png');bpy.ops.render.render(write_still=True)
