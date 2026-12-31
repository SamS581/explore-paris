"""CP103 exact existing source-aligned mineral cladding course material.
Replay selected CP100 + CP102 actual source identity; alter only39 recorded
palace_stone face material indices. Original graph copied per measured plan
segment, geometry, lighting, cameras, original graph and all other bindings exact.
No source photo texture or copied decoration; physical course scale representative.
"""
import sys,pathlib,json,gzip,hashlib,argparse,collections,numpy as np
from mathutils import Vector,Euler
import bpy
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
P=argparse.ArgumentParser();P.add_argument('--camera',choices=('fixed','translated'),required=True);P.add_argument('--render',action='store_true');A=P.parse_args(sys.argv[sys.argv.index('--')+1:]if '--'in sys.argv else [])
src=D/'west_pavilion_cladding_face_scope_cp103.json';audit=F/'west_pavilion_native_identity_cp102.json.gz'
assert sha(src)=='aff6a6463a1e2d082baddd197fb629832bb4b9bbdb095f84871225d201f54420' and sha(audit)=='a4086ac6e780db7dc442d01157cc05207d6e33491f0bd71ff4c040b8a44a4c06'
Q=json.load(open(src));J=json.load(gzip.open(audit));assert Q['source_CP102_native_sha256']==sha(audit) and Q['source_scope_count']==39 and Q['source_scope_segment_count']==19
assert abs(Q['representative_metric_course_height_m']-1.648533574)<1e-8
rp=R/'src/audit_west_pavilion_native_identity_cp102.py';z=rp.read_bytes();assert hashlib.sha1(b'blob '+str(len(z)).encode()+b'\0'+z).hexdigest()=='9a19a2907d6e9bea71760a50751276f6a3e83c6b'
s=z.decode();marker="with gzip.open(F/'west_pavilion_native_identity_cp102.json.gz','wt')";assert s.count(marker)==1
E={'__file__':str(rp),'__name__':'__main__'};exec(compile(s[:s.index(marker)],str(rp),'exec'),E);assert E['O']==J
C=E['G'];G=C['G'];H=C['H'];S=bpy.context.scene
def refresh():
 bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get()
 for env in (E,C,G,H):env['dg']=dg
 return dg
dg=refresh()
B0=H['bindings']();obj=bpy.data.objects['palace_stone'];m=obj.data;assert m.users==1
old=bpy.data.materials['Pale weathered ashlar, original generic limestone'];assert old.use_nodes and old in m.materials[:]
def matgraph(mat):
 return {'name':mat.name,'nodes':[(n.name,n.bl_idname)for n in mat.node_tree.nodes],'links':[(l.from_node.name,l.from_socket.name,l.to_node.name,l.to_socket.name)for l in mat.node_tree.links]}
original_graph=matgraph(old)
def mesh_hash(me):
 # Exact vertex and loop/edge topology, no material values included.
 h=hashlib.sha256()
 co=np.empty(len(me.vertices)*3,np.float32);me.vertices.foreach_get('co',co);h.update(co.tobytes())
 p=np.empty(len(me.loops),np.int32);me.loops.foreach_get('vertex_index',p);h.update(p.tobytes())
 for attr in ('loop_start','loop_total'):
  p=np.empty(len(me.polygons),np.int32);me.polygons.foreach_get(attr,p);h.update(p.tobytes())
 p=np.empty(len(me.edges)*2,np.int32);me.edges.foreach_get('vertices',p);h.update(p.tobytes());return h.hexdigest()
before_hash=mesh_hash(m);original_indices=[p.material_index for p in m.polygons];original_slots=[q.name for q in m.materials]
faces={r['face']:r for r in Q['exact_face_scope']};assert len(faces)==39
for f,r in faces.items():
 p=m.polygons[f];assert tuple(p.vertices)==tuple(r['vertex_indices']) and p.use_smooth==r['use_smooth'] and m.materials[p.material_index]==old
 coords=np.array([list(obj.matrix_world@m.vertices[i].co)for i in p.vertices]);assert np.array_equal(coords,np.array(r['world_vertices_m']))
# Independent source rhythm relative course and restrained physical material
# parameters; no source image pixels, no global hue/exposure/normal treatment.
period=Q['representative_metric_course_height_m'];anchor=Q['representative_phase_anchor_z_m'];rules=Q['original_material_rules']
assert rules=={'panel_factor_min_max':[.85,1.10],'joint_width_m':.012,'joint_recess_bump_distance_m':.004,'joint_color_factor':.88,'joint_bump_strength':.8,'same_horizontal_phase_all_faces':True,'segment_specific_panel_seed':True,'geometry_and_all_noneligible_faces_unchanged':True}
newm={};graph_records=[]
def material(segment):
 mat=old.copy();mat.name='CP103 course edge '+str(segment);N=mat.node_tree.nodes;L=mat.node_tree.links
 assert len(N)==len(old.node_tree.nodes) and len(L)==len(old.node_tree.links)
 ps=[n for n in N if n.type=='BSDF_PRINCIPLED'];assert len(ps)==1;pr=ps[0]
 base=pr.inputs['Base Color'];normal=pr.inputs['Normal'];assert len(base.links)<=1 and len(normal.links)<=1
 base_src=base.links[0].from_socket if base.is_linked else None;normal_src=normal.links[0].from_socket if normal.is_linked else None
 base_default=tuple(base.default_value)
 old_rough=pr.inputs['Roughness'].links[0].from_socket if pr.inputs['Roughness'].is_linked else None;rough_default=pr.inputs['Roughness'].default_value
 def op(name,typ,a,b=None):
  n=N.new('ShaderNodeMath');n.name='CP103 '+name;n.label=n.name;n.operation=typ
  for i,v in enumerate([a,b]):
   if v is None:continue
   if isinstance(v,(int,float)):n.inputs[i].default_value=v
   else:L.new(v,n.inputs[i])
  return n.outputs[0]
 geo=N.new('ShaderNodeNewGeometry');geo.name='CP103 exact world surface position';sep=N.new('ShaderNodeSeparateXYZ');L.new(geo.outputs['Position'],sep.inputs[0])
 z=sep.outputs['Z'];u=op('metric course normalized','DIVIDE',op('shared inferred phase','SUBTRACT',z,anchor),period)
 band=op('course integer','FLOOR',u);fraction=op('course fraction','FRACT',u)
 # Stable per-course/plan-edge variation, inferred natural mineral cladding.
 h=op('deterministic seed','ADD',band,segment*.61803398875)
 h=op('course hash angle','MULTIPLY',h,12.9898);h=op('course hash sine','SINE',h);h=op('course hash multiplier','MULTIPLY',h,43758.5453);h=op('course hash fraction','FRACT',h)
 panel=op('restrained panel multiplier','ADD',op('panel range','MULTIPLY',h,.25),.85)
 # Original physical recess profile. Smooth joint transition full width 12mm,
 # modeled bump not actual displaced geometry. Original normal preserved.
 d=op('nearest joint distance','MULTIPLY',op('cycle edge minimum','MINIMUM',fraction,op('one minus phase','SUBTRACT',1.,fraction)),period)
 mr=N.new('ShaderNodeMapRange');mr.name='CP103 restrained smooth joint';mr.interpolation_type='SMOOTHSTEP';mr.clamp=True;L.new(d,mr.inputs['Value']);mr.inputs['From Min'].default_value=0;mr.inputs['From Max'].default_value=rules['joint_width_m']/2;mr.inputs['To Min'].default_value=0.;mr.inputs['To Max'].default_value=1.
 mask=mr.outputs['Result'];joint=op('joint relative mineral color','ADD',op('joint color transition','MULTIPLY',mask,1-rules['joint_color_factor']),rules['joint_color_factor']);factor=op('combined original material multiplier','MULTIPLY',panel,joint)
 mix=N.new('ShaderNodeMixRGB');mix.name='CP103 original mineral material multiplied';mix.blend_type='MULTIPLY';mix.inputs[0].default_value=1.
 if base_src:L.new(base_src,mix.inputs[1])
 else:mix.inputs[1].default_value=base_default
 L.new(factor,mix.inputs[2]);L.new(mix.outputs['Color'],base)
 bump=N.new('ShaderNodeBump');bump.name='CP103 inferred .004m cladding seam';bump.inputs['Strength'].default_value=rules['joint_bump_strength'];bump.inputs['Distance'].default_value=rules['joint_recess_bump_distance_m'];L.new(mask,bump.inputs['Height'])
 if normal_src:L.new(normal_src,bump.inputs['Normal'])
 L.new(bump.outputs['Normal'],normal)
 assert pr.inputs['Roughness'].default_value==rough_default
 assert (pr.inputs['Roughness'].links[0].from_socket==old_rough if old_rough else not pr.inputs['Roughness'].is_linked)
 assert base.links[0].from_node==mix and normal.links[0].from_node==bump
 assert len(N)>len(old.node_tree.nodes)and matgraph(old)==original_graph
 # No new texture/alpha/emission nodes, existing graph is copied, not replaced.
 graph_records.append({'segment':segment,'original_material':old.name,'new_material':mat.name,'original_base_driver':base_src.node.name if base_src else None,'original_normal_driver':normal_src.node.name if normal_src else None,'original_roughness_driver':old_rough.node.name if old_rough else None,'original_node_count':len(old.node_tree.nodes),'new_node_count':len(N),'added_nodes':[n.name for n in N if n.name not in old.node_tree.nodes]})
 return mat
for seg in sorted({r['source_plan_segment']for r in faces.values()}):
 mat=material(seg);m.materials.append(mat);newm[seg]=(len(m.materials)-1,mat.name)
assert len(newm)==19
for f,r in faces.items():m.polygons[f].material_index=newm[r['source_plan_segment']][0]
dg=refresh()
assert mesh_hash(m)==before_hash and matgraph(old)==original_graph
assert [q.name for q in m.materials][:len(original_slots)]==original_slots
assert all(p.material_index==(newm[faces[p.index]['source_plan_segment']][0]if p.index in faces else original_indices[p.index])for p in m.polygons)
B=H['bindings']();assert set(B)==set(B0)
for n,r in B0.items():
 if n==obj.name:assert B[n][:3]==r[:3] and B[n][3][:len(r[3])]==r[3]and len(B[n][3])==len(r[3])+19
 else:assert B[n]==r
# Replay 354 direct source and 2862 exact frozen CP100 screen grid. Geometry
# first hit, normal, object, mesh, face/world point unchanged; material change
# restricted to exact selected faces. No camera or broad appearance edits.
def compare(old,new):
 assert bool(old)==bool(new),(old,new)
 if not old:return False
 assert {k:v for k,v in old.items()if k!='material'}=={k:v for k,v in new.items()if k!='material'},(old,new)
 tgt=old['object']==obj.name and old['face']in faces
 expect=newm[faces[old['face']]['source_plan_segment']][1]if tgt else old['material']
 assert new['material']==expect,(old,new,expect)
 return tgt
counts=collections.Counter()
for r in J['actual_direct_probes']:
 h=E['cast'](r['origin_m'],r['direction'],8.0);tgt=compare(r['actual_hit'],h);counts[('direct','panel'if tgt else'unchanged')]+=1
for r in J['actual_screen_rows']:
 h=E['cast'](r['origin_m'],r['direction']);tgt=compare(r['actual'],h);counts[(r['camera'],r['region'],'panel'if tgt else'unchanged')]+=1
assert counts[('fixed','facade','panel')]==196 and counts[('translated','facade','panel')]==247 and not counts[('fixed','ground','panel')] and not counts[('translated','ground','panel')]
# All prior exact source/route/ground/glazing/roof controls unchanged.
G['prior']();assert G['body']()==(G['ground'],G['bc'])
for r in G['held']:
 x,y,z=r['source']['source_xyz_m'];assert G['same'](r['actual'],G['cast']((x,y,100),(0,0,-1),100))
# CP100 source leaf geometry and controls preserved exactly because only
# material index changed on known palace_stone faces, all other bindings exact.
p=E['A' if A.camera=='fixed'else 'B']['camera'];cam=S.camera;cam.location=Vector(p['position_m']);cam.rotation_euler=Euler(p['rotation']);cam.data.lens=p['lens_mm'];dg=refresh()
assert np.linalg.norm(np.array(cam.location)-p['position_m'])<.001 and np.linalg.norm(np.array(cam.rotation_euler)-p['rotation'])<1e-6 and cam.data.lens==35 and abs(S.view_settings.exposure-p['exposure'])<1e-6 and S.cycles.samples==p['samples']==10
g=H['support'](*p['position_m'][:2]);assert g and abs(p['position_m'][2]-g[0]-1.65)<.002
for r in p['body_probes']:
 xy=np.array(p['position_m'][:2])+[r['dx'],r['dy']];a=H['support'](*xy);assert a and a[1]==r['ground'][1]and abs(a[0]-r['ground'][0])<.001
 assert E['cast']((*xy,max(g[0],a[0])+.04),(0,0,1),2.16)is None
raw=F/f'visible_palace_physical_leaf_{A.camera}_candidate_day_raw_cp100.png'
raw_sha={'fixed':'e59fbaf10f48be5cdd48708b5dc6efb0e7456f36db5b0cec364341aa054db259','translated':'e491ec50a9547e62e14112e23ae10d85edf8212ac6fe72907f4914ed520b6cf7'}[A.camera];assert sha(raw)==raw_sha
O={'camera':p,'source_scope_sha256':sha(src),'source_CP102_native_sha256':sha(audit),'source_CP100_exact_baseline_raw_sha256':raw_sha,'actual_original_mesh_topology_sha256':before_hash,'actual_mesh_topology_unchanged':True,'actual_original_material_graph_preserved':True,'actual_other_mesh_bindings_unchanged':len(B0)-1,'actual_scope_face_count':len(faces),'actual_material_slots_added':len(newm),'actual_original_material_indices_preserved_outside_scope':len(m.polygons)-len(faces),'actual_source_face_materials':[{ 'face':i,'source_segment':r['source_plan_segment'],'new_material':newm[r['source_plan_segment']][1]}for i,r in sorted(faces.items())],'actual_new_material_graphs':graph_records,'actual_native_replayed_ray_counts':[{'kind':list(k),'count':v}for k,v in sorted(counts.items())],'source_representative_course_height_m':period,'source_inferred_phase_anchor_z_m':anchor,'original_material_rules':rules,'actual_prior_CP100_controls_preserved':True,'limits':'Source relative cladding course rhythm from two independent photos, mapped onto existing modeled aperture dimension. Exact39 source-qualified actual faces, unobserved others unchanged. Physical joint bump and variation original inferred mineral cladding, not surveyed panel position or source pixel texture. No exact material reflectance or scene-wide realism claim.'}
(F/f'west_pavilion_cladding_{A.camera}_candidate_audit_cp103.json').write_text(json.dumps(O,indent=2)+'\n')
print('PASS CP103 exact native cladding',A.camera,'source faces',len(faces),'other bindings',len(B0)-1,'ray counts',counts,flush=True)
if A.render:
 S.render.filepath=str(F/f'west_pavilion_cladding_{A.camera}_candidate_day_raw_cp103.png');bpy.ops.render.render(write_still=True)
