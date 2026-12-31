"""CP95 actual source-relative asphalt material variant, exact CP91 geometry.
Only replace the existing mapped asphalt slot in actual terrain; keep same
packed scan albedo/normal/roughness, metric UV, light, geometry and route.
Single-photo relative display chroma informs modest luma-neutral correction,
not measured reflectance. Original bounded broad wear is generic inference.
"""
import sys,pathlib,json,gzip,hashlib,argparse,collections,numpy as np
from mathutils import Vector,Euler
import bpy
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof';D=R/'data'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
P=argparse.ArgumentParser();P.add_argument('--camera',choices=('fixed','translated'),required=True);P.add_argument('--render',action='store_true');A=P.parse_args(sys.argv[sys.argv.index('--')+1:]if '--'in sys.argv else [])
PF=F/'palace_path_material_preflight_cp95.json.gz';assert sha(PF)=='95aaa3da8c30dd6e2c1cc6c21fa847e3add694970040278f2c4c073864daafc6'
J=json.load(gzip.open(PF));assert J['source_mapped_scan_relevance_gate'] and all(v['fraction']==1. for v in J['camera_mask_actual_counts'].values())
for k,h in J['source_raw_camera_hashes'].items():
 assert sha(F/f'left_palace_{k}_candidate_day_raw_cp91.png')==h['raw'] and sha(F/f'left_palace_{k}_candidate_audit_cp91.json')==h['audit']
ref=R/'references'/J['source_photo']['file'];assert sha(ref)==J['source_photo']['sha256']
rp=R/'src/render_left_palace_source_solids_cp91_corrected.py';assert sha(rp)=='e07eb7e7e0b44baa44ded0b73e5d028682d7e0044670b0d13e9c6b9c8e74e0e4';s=rp.read_text();marker="(F/f'left_palace_{A.camera}_{A.mode}_audit_cp91.json').write_text";assert s.count(marker)==1
sys.argv=[sys.argv[0],'--','--solids-sha','d71d2945e798218ad7f6ae684c0b42caeb48aa1f650c0cec3e16e4ac19e566ee','--mode','candidate','--camera',A.camera]
G={'__file__':str(rp),'__name__':'__main__'};exec(compile(s[:s.index(marker)],str(rp),'exec'),G)
S=bpy.context.scene;bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get();pose={k:json.load(open(F/f'left_palace_{k}_candidate_audit_cp91.json'))['camera']for k in ('fixed','translated')};assert G['camera']==pose[A.camera] and len(G['held'])==160
oldname='Mapped garden asphalt, scanned generic analogue';newname='CP95 mapped asphalt CC0 relative chroma and wear'
mat=bpy.data.materials[oldname];assert mat['pbr_scale_m']==2. and mat['pbr_uv_name']=='World UV 2m'
obj=bpy.data.objects['IGN terrain, 25 m grid, ground datum at tower'];me=obj.data
assert J['actual_material_bindings']==[{'object':obj.name,'slot':3,'polygon_count':17793}]
assert me.materials[3]==mat
# Exact source terrain geometry and all source-material parent/rest boundaries.
def mesh_hash():
 h=hashlib.sha256()
 for coll,attr,n,dtype in [(me.vertices,'co',3*len(me.vertices),np.float32),(me.loops,'vertex_index',len(me.loops),np.int32),(me.polygons,'material_index',len(me.polygons),np.int32),(me.polygons,'loop_start',len(me.polygons),np.int32),(me.polygons,'loop_total',len(me.polygons),np.int32)]:
  z=np.empty(n,dtype);coll.foreach_get(attr,z);h.update(z.tobytes())
 for uv in me.uv_layers:
  z=np.empty(2*len(uv.data),np.float32);uv.data.foreach_get('uv',z);h.update(uv.name.encode());h.update(z.tobytes())
 return h.hexdigest()
mesh0=mesh_hash();bind0=G['bindings']();assert len(bind0)==241
# Replay all exact target hits at both original source eyes, independent of
# current selected camera. No new occlusion or positional/material spill.
frame=S.camera.data.view_frame(scene=S);xmin=min(q.x/-q.z for q in frame);xmax=max(q.x/-q.z for q in frame);ymin=min(q.y/-q.z for q in frame);ymax=max(q.y/-q.z for q in frame)
def audit_targets(expected):
 c=collections.Counter()
 for r in J['rows']:
  p=pose[r['camera']];o=Vector(p['position_m']);rot=Euler(p['rotation']).to_quaternion();x,y=r['pixel_xy'];d=(rot@Vector((xmin+(x+.5)/640*(xmax-xmin),ymax-(y+.5)/360*(ymax-ymin),-1))).normalized()
  h,q,n,i,ob,M=S.ray_cast(dg,o,d,distance=3000);a=r['actual'];assert h and ob.original.name==a['object'] and i==a['face'] and (q-Vector(a['xyz_m'])).length<.002 and (n-Vector(a['surface_normal'])).length<.002
  face=ob.original.data.polygons[i];assert ob.original.data.materials[face.material_index].name==expected and face.material_index==3 and r['qualifies_mapped_scan']
  uv=me.uv_layers.get('World UV 2m')
  for j in face.loop_indices:
   v=me.vertices[me.loops[j].vertex_index].co;u=uv.data[j].uv;assert abs(u[0]-v.x/2)<.0001 and abs(u[1]-v.y/2)<.0001
  c[r['camera']]+=1
 assert dict(c)=={'fixed':399,'translated':397}
 return dict(c)
a0=audit_targets(oldname)
# Existing source ratio evidence from actual photo and actual raw mask
# medians; luminance-weight normalized 60% relative chroma correction.
# This is not an inversion of lighting or a calibrated BRDF.
def lin(x):return np.where(x<=.04045,x/12.92,((x+.055)/1.055)**2.4)
b=np.median([np.median(lin(np.array([r['rgb']for r in J['rows']if r['camera']==k])/255.),0)for k in ('fixed','translated')],0);base=b/b[1]
stats=J['source_photo']['source_same_image_roi_stats'];target=np.median([[stats[k]['R_G'],1.,stats[k]['B_G']]for k in ('road_train1','road_train2','road_train3')],0)
factor=(target/base)**.6;factor/=factor@np.array([.2126,.7152,.0722])
assert np.max(abs(factor-np.array([1.01962641,.98935802,1.04762561])))<1e-6
# Clone only actual source-mapped slot, other pre-existing asphalt copied
# materials and all geometric parent faces remain exactly untouched.
m=mat.copy();m.name=newname;assert m.name==newname,(m.name,newname);me.materials[3]=m;assert me.materials[3]==m
nodes=m.node_tree.nodes;links=m.node_tree.links;bs=nodes.get('Principled BSDF');assert bs
tints=[n for n in nodes if n.bl_idname=='ShaderNodeVectorMath'and n.operation=='MULTIPLY'];assert len(tints)==1
tint=tints[0];old=np.array(tint.inputs[1].default_value);assert np.max(abs(old-np.array([1.2760883016931475,1.924156518455452,2.730980566019699])))<1e-6
assert bs.inputs['Base Color'].is_linked and bs.inputs['Base Color'].links[0].from_node==tint
def input_link(name):
 z=bs.inputs[name].links;assert len(z)==1;return(z[0].from_node.name,z[0].from_socket.name)
normal0=input_link('Normal');rough0=input_link('Roughness')
assert nodes[normal0[0]].bl_idname=='ShaderNodeNormalMap' and abs(nodes[normal0[0]].inputs['Strength'].default_value-.65)<1e-6
tex0=[(n.image.name,bytes(n.image.packed_file.data),n.image.colorspace_settings.name)for n in nodes if n.bl_idname=='ShaderNodeTexImage'];assert len(tex0)==3
tint.inputs[1].default_value=(old*factor).tolist()
# Nonrepeating broad native-coordinate aggregate wear, only neutral scalar
# modulation. Native UV 2m scale preserves original scan texel/normal/rough.
# 0.75 per UV unit = approximately 2.67m broad noise scale; .2..8 maps
# to .90..1.10 around mean1, within same-photo observed variation.
uv=next(n for n in nodes if n.bl_idname=='ShaderNodeUVMap'and n.uv_map=='World UV 2m')
noise=nodes.new('ShaderNodeTexNoise');noise.name='CP95 original broad aggregate wear';noise.noise_dimensions='3D';noise.inputs['Scale'].default_value=.75;noise.inputs['Detail'].default_value=2.;noise.inputs['Roughness'].default_value=.6;noise.inputs['Distortion'].default_value=.15;links.new(uv.outputs['UV'],noise.inputs['Vector'])
mr=nodes.new('ShaderNodeMapRange');mr.name='CP95 neutral bounded wear 0.90 to 1.10';mr.clamp=True;mr.inputs['From Min'].default_value=.2;mr.inputs['From Max'].default_value=.8;mr.inputs['To Min'].default_value=.90;mr.inputs['To Max'].default_value=1.10;links.new(noise.outputs['Fac'],mr.inputs['Value'])
mul=nodes.new('ShaderNodeVectorMath');mul.name='CP95 scan tint x neutral weathering';mul.operation='MULTIPLY';links.new(tint.outputs['Vector'],mul.inputs[0]);links.new(mr.outputs['Result'],mul.inputs[1]);links.new(mul.outputs['Vector'],bs.inputs['Base Color'])
assert input_link('Normal')==normal0 and input_link('Roughness')==rough0
assert [(n.image.name,bytes(n.image.packed_file.data),n.image.colorspace_settings.name)for n in nodes if n.bl_idname=='ShaderNodeTexImage']==tex0
bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get()
assert mesh_hash()==mesh0
bind=G['bindings']();assert set(bind)==set(bind0)
for k,v in bind0.items():
 if k==obj.name:
  expected=[v[0],v[1],v[2],list(v[3])];expected[3][3]=newname;assert bind[k]==expected,(bind[k],expected)
 else:assert bind[k]==v,(k,bind[k],v)
a1=audit_targets(newname);assert a0==a1
G['controls']();assert G['body_clear']()==G['body']
# All physically qualified CP91 roof source rays/new protected old lower
# surfaces, not merely earlier route controls.
for r in G['held']:
 q=r['source'];h=G['cast']((*q['xy_m'],100),(0,0,-1),100);assert G['same'](r['actual_hit'],h)
for r in G['S0']['protected_lower']['rows']:
 assert G['same'](r['hit'],G['cast']((*r['xy_m'],100),(0,0,-1),100))
O={'camera':A.camera,'actual_camera':G['camera'],'source_CP95_preflight_sha256':sha(PF),'source_CP91_actual_raw_sha256':J['source_raw_camera_hashes'][A.camera]['raw'],'actual_exact_terrain_mesh_uv_material_index_sha256':mesh0,'actual_all_other_bindings_unchanged':len(bind0)-1,'actual_target_before_after':a1,'actual_mapped_parent_material_faces':17793,'actual_original_tint':old.tolist(),'actual_candidate_tint':list(tint.inputs[1].default_value),'source_display_linear_chroma_base':base.tolist(),'source_same_image_chroma_train_median':target.tolist(),'luma_normalized_60pct_chroma_factor':factor.tolist(),'actual_wear_noise':{'uv_scale_2m':True,'scale_per_uv_unit':.75,'detail':2.,'roughness':.6,'distortion':.15,'neutral_multiplier_clamp':[.90,1.10]},'actual_scan_images_preserved':[q[0]for q in tex0],'actual_normal_roughness_links_preserved':[normal0,rough0],'actual_prior_geometry_controls':[417,912,692,154,74,2,9,160,876],'limits':'Source-relative chroma from one documentary photo and current render, not calibrated illumination or measured reflectance. Existing CC0 scan and original generic broad wear; selected mapped path material only. No geometry, walking access, source material composition or full realism claim. Actual fixed and translated pair required.'}
(F/f'palace_path_{A.camera}_candidate_audit_cp95.json').write_text(json.dumps(O,indent=2)+'\n')
print('PASS CP95 exact material-only source scan/UV, geometry, 796 target, prior controls',factor.tolist(),flush=True)
if A.render:
 S.render.filepath=str(F/f'palace_path_{A.camera}_candidate_day_raw_cp95.png');bpy.ops.render.render(write_still=True)
