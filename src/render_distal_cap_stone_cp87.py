"""CP87 inactive source-proportioned stone cap joints, material-only.
Original procedural mineral mottle and physical bump scale, no photo reuse,
no basin geometry/level, light, route or source floor change.
"""
import sys,pathlib,runpy,json,gzip,hashlib,argparse,math,numpy as np
from mathutils import Vector
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof';P=argparse.ArgumentParser();P.add_argument('--render',action='store_true');P.add_argument('--camera',choices=('distal_basin','distal_basin_translate2m'),default='distal_basin');A=P.parse_args(sys.argv[sys.argv.index('--')+1:]if '--'in sys.argv else [])
sys.argv=[sys.argv[0],'--','--camera',A.camera];G=runpy.run_path(str(R/'src/render_main_water_interface_cp84.py'))
import bpy,terrace_cp2 as T
S=bpy.context.scene;bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get();J=json.load(open(D/'distal_cap_stone_source_cp87.json'));B=json.load(open(D/'distal_basin_fit_cp62.json'));C=json.load(gzip.open(D/'distal_basin_cut_cp62.json.gz'));assert J['source_preflight_pass']
for k,h in J['source_CP62_hashes'].items():assert hashlib.sha256((D/k).read_bytes()).hexdigest()==h
center=B['center_sc_m'];R0,R1,R2,R3=C['source_plan_radii_m'];s0=C['source_plan_cut_station_m'];crest=B['municipal_source']['main_side_return_crest_z_m'];waterz=B['candidate_inferred_catch_water_z_m'];zmain=B['existing_inferred_main_water_z_m'];lowz=B['actual_ground_floor_source']['fit_floor_z_m'];profile=[(R0-.08,zmain),(R0,crest-.12),(R0+.13,crest-.025),(R0+.28,crest),(R0+.55,crest),(R0+.74,crest-.035),(R1,crest-.19),(R1,waterz),(R1,lowz)]
N=160;ob=bpy.data.objects['cp62_rounded_inner_lip'];m=ob.data;assert len(m.polygons)==1288 and len(m.materials)==1 and m.materials[0].name=='Warm limestone approximation'
# Last source floor height from CP62 actual geometry is inferred rounded low
# floor, not a new level; recover its original emitted value exactly and
# validate all source plan radii and upper z before binding materials.
lo=[float(v.co.z)for p in m.polygons[7*N:8*N]for v in [m.vertices[i]for i in p.vertices]];zlow=min(lo);assert abs(zlow-lowz)<.06;profile[-1]=(R1,zlow)
def point(rad,z,j):
 th=math.acos((s0-center[0])/rad);a=-th+2*th*j/N
 return (*T.xy(center[0]+rad*math.cos(a),center[1]+rad*math.sin(a)),z)
max_res=0.
for row in range(8):
 for j in range(N):
  p=m.polygons[row*N+j];expected=[point(*profile[row],j),point(*profile[row+1],j),point(*profile[row+1],j+1),point(*profile[row],j+1)]
  actual=np.array([list(ob.matrix_world@m.vertices[i].co)for i in p.vertices]);d=np.max(np.abs(actual-np.array(expected)));max_res=max(max_res,float(d));assert d<.001,(row,j,d)
def cast(o,d,dist=3000):
 h,p,n,i,ob,M=S.ray_cast(dg,Vector(o),Vector(d),distance=dist);return {'object':ob.original.name,'face':int(i),'xyz_m':list(p),'normal':list(n)}if h else None
def same(a,b):
 return bool(a)==bool(b)and(not a or(a['object']==b['object']and a['face']==b['face']and np.linalg.norm(np.array(a['xyz_m'])-np.array(b['xyz_m']))<.001 and np.linalg.norm(np.array(a['normal'])-np.array(b['normal']))<.001))
raw=[(r,cast(G['origin'],r['direction']))for r,h in G['old']];assert len(raw)==692
pr=[(r,cast(r['origin_m'],r['direction']))for r,h in G['protected']];assert len(pr)==912
phys=[(p,cast((*p[:2],p[2]if len(p)>2 else 18),(0,0,-1),50))for p,h in G['phys']];assert len(phys)==154
route=G['route'];support=G['G']['support'];route0=[support(*p)for p in route];assert len(route)==417
fence=[(p,cast(p,(0,0,-1),50))for p,h in G['fence']];anchors=[(p,cast((p.x,p.y,p.z+.5),(0,0,-1),50))for p,h in G['anchors']]
assert len(fence)==74 and len(anchors)==2
verts=[tuple(v.co)for v in m.vertices];faces=[tuple(p.vertices)for p in m.polygons];norms=[tuple(p.normal)for p in m.polygons];smooth=[p.use_smooth for p in m.polygons];uvs={u.name:[tuple(q.uv)for q in u.data]for u in m.uv_layers};other={o.name:(o.data.name,len(o.data.vertices),len(o.data.polygons),tuple(k.name for k in o.data.materials))for o in S.objects if o.type=='MESH'and o!=ob}
# Metric angular coordinate in original physical world; cap seam spacing from
# observed frontal central arc, explicit approximate scale and phase.
centerxy=T.xy(*center);cfg=J['material_model'];spacing=cfg['cap_joint_spacing_m'];radius=cfg['reference_cap_radius_m']
def mat(name,colors,joint_spacing,phase,joint_width,bump_depth,grain,rough):
 q=bpy.data.materials.new(name);q.use_nodes=True;n=q.node_tree.nodes;l=q.node_tree.links;bs=n.get('Principled BSDF');bs.inputs['Roughness'].default_value=rough
 def mathnode(op,a,b=None):
  x=n.new('ShaderNodeMath');x.operation=op
  for i,v in enumerate((a,b)):
   if v is None:continue
   if isinstance(v,(float,int)):x.inputs[i].default_value=v
   else:l.new(v,x.inputs[i])
  return x.outputs[0]
 geo=n.new('ShaderNodeNewGeometry');pos=geo.outputs['Position'];sub=n.new('ShaderNodeVectorMath');sub.operation='SUBTRACT';l.new(pos,sub.inputs[0]);sub.inputs[1].default_value=(*centerxy,0.)
 def dot(vec):
  x=n.new('ShaderNodeVectorMath');x.operation='DOT_PRODUCT';l.new(sub.outputs['Vector'],x.inputs[0]);x.inputs[1].default_value=(*vec,0.);return x.outputs['Value']
 angle=mathnode('ARCTAN2',dot(T.V),dot(T.U));arc=mathnode('MULTIPLY',angle,radius)
 phaseval=mathnode('ADD',mathnode('DIVIDE',arc,joint_spacing),.5+phase);f=mathnode('FRACT',phaseval)
 dist=mathnode('MULTIPLY',mathnode('ABSOLUTE',mathnode('SUBTRACT',f,.5)),joint_spacing)
 # Half-width is an inferred 1–2cm surface joint, full crest stays source.
 joint=n.new('ShaderNodeMapRange');joint.clamp=True;joint.interpolation_type='SMOOTHSTEP';joint.inputs['From Min'].default_value=0.;joint.inputs['From Max'].default_value=joint_width/2;l.new(dist,joint.inputs['Value'])
 def noise(scale,detail):
  a=n.new('ShaderNodeTexNoise');a.inputs['Scale'].default_value=scale;a.inputs['Detail'].default_value=detail;a.inputs['Roughness'].default_value=.70;l.new(pos,a.inputs['Vector']);return a.outputs['Fac']
 broad=noise(5.0,4);fine=noise(62.,3)
 def mix(f,a,b):
  x=n.new('ShaderNodeMixRGB');x.blend_type='MIX';l.new(f,x.inputs[0])
  for i,v in enumerate((a,b),1):
   if isinstance(v,(tuple,list)):x.inputs[i].default_value=(*v,1)
   else:l.new(v,x.inputs[i])
  return x.outputs[0]
 stone=mix(broad,colors[0],colors[1]);stone=mix(fine,stone,colors[2]);base=mix(joint.outputs['Result'],colors[3],stone);l.new(base,bs.inputs['Base Color'])
 j=n.new('ShaderNodeBump');j.inputs['Strength'].default_value=.8;j.inputs['Distance'].default_value=bump_depth;l.new(joint.outputs['Result'],j.inputs['Height'])
 g=n.new('ShaderNodeBump');g.inputs['Strength'].default_value=.55;g.inputs['Distance'].default_value=grain;l.new(noise(190.,2),g.inputs['Height']);l.new(j.outputs['Normal'],g.inputs['Normal']);l.new(g.outputs['Normal'],bs.inputs['Normal'])
 return q
cap=mat('CP87 source-proportioned jointed ochre mineral cap (inferred dry analog)',cfg['cap_linear_rgb'],spacing,0.,cfg['cap_joint_width_m'],cfg['cap_joint_bump_m'],cfg['surface_grain_bump_m'],.79)
# Distinct masonry below curved cap. Photo shows separate block joints; use
# same approximate pitch alternate phase, not precise photographed alignment.
fascia=mat('CP87 source-proportioned jointed gray spillway stone (inferred dry analog)',cfg['fascia_linear_rgb'],spacing,.5,cfg['fascia_joint_width_m'],cfg['fascia_joint_bump_m'],cfg['surface_grain_bump_m'],.82)
m.materials.append(cap);m.materials.append(fascia)
for i,p in enumerate(m.polygons):
 if i<6*N:p.material_index=1
 elif i<8*N:p.material_index=2
 else:assert p.material_index==0
bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get()
assert verts==[tuple(v.co)for v in m.vertices]and faces==[tuple(p.vertices)for p in m.polygons]and norms==[tuple(p.normal)for p in m.polygons]and smooth==[p.use_smooth for p in m.polygons]and uvs=={u.name:[tuple(q.uv)for q in u.data]for u in m.uv_layers}
assert all((bpy.data.objects[n].data.name,len(bpy.data.objects[n].data.vertices),len(bpy.data.objects[n].data.polygons),tuple(k.name for k in bpy.data.objects[n].data.materials))==v for n,v in other.items())
for r,a in raw:assert same(a,cast(G['origin'],r['direction']))
for r,a in pr:assert same(a,cast(r['origin_m'],r['direction']))
for p,a in phys:assert same(a,cast((*p[:2],p[2]if len(p)>2 else 18),(0,0,-1),50))
for p,a in fence:assert same(a,cast(p,(0,0,-1),50))
for p,a in anchors:assert same(a,cast((p.x,p.y,p.z+.5),(0,0,-1),50))
route1=[support(*p)for p in route];assert all(bool(a)==bool(b)and(not a or a[1]==b[1]and abs(a[0]-b[0])<.001)for a,b in zip(route0,route1))
O={'camera':A.camera,'source_geometry_max_vertex_residual_m':max_res,'source_arc_cap_material_faces':6*N,'source_arc_fascia_material_faces':2*N,'source_transition_faces_retained':8,'actual_other_mesh_bindings_exact':len(other),'actual_original_lip_vertices_unchanged':len(verts),'actual_all_lip_topology_uv_normals_unchanged':True,'actual_692_source_rays':len(raw),'actual_912_foreground_rays':len(pr),'actual_154_basin':len(phys),'actual_417_route':len(route),'actual_74_fence':len(fence),'actual_2_eyes':len(anchors),'source_material_parameters':cfg,'limits':'Original material-only surface-scale analog of physically separated jointed ochre cap and gray lower blocks seen in historical reference photos. Not exact modern color/reflectance, joint registration or scanned local stone. Source CP62 geometry and all water/route unchanged; CP85/86 rejected states excluded. Photo pixels not embedded.'}
(F/f'scene_audit_{A.camera}_cp87.json').write_text(json.dumps(O,separators=(',',':'))+'\n');print(O,flush=True)
if A.render:S.render.filepath=str(F/f'{A.camera}_day_raw_cp87.png');bpy.ops.render.render(write_still=True)
