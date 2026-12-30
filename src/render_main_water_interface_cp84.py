"""CP84 exact main-basin water interface winding correction only.
Physical orientation: eye/sky above water, air-to-water interface normal +Z.
No geometry position, water level, material, lighting, or other face change.
"""
import sys,pathlib,runpy,json,gzip,hashlib,argparse,collections,math,numpy as np
from mathutils import Vector
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof';P=argparse.ArgumentParser();P.add_argument('--render',action='store_true');P.add_argument('--camera',choices=('distal_basin','distal_basin_translate2m'),default='distal_basin');A=P.parse_args(sys.argv[sys.argv.index('--')+1:]if '--'in sys.argv else [])
sys.argv=[sys.argv[0],'--','--camera',A.camera];G=runpy.run_path(str(R/'src/render_top8_source_trees_cp80.py'))
import bpy
S=bpy.context.scene;bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get()
CP=F/'distal_basin_surface_identity_cp82.json.gz';assert hashlib.sha256(CP.read_bytes()).hexdigest()=='b77c9a5b8f9bc146fa6b528d3b7c2829147f1c6b02987dd7b49b84e3abdfe62a';Q=json.load(gzip.open(CP));origin=Q['actual_camera_xyz_m'];sun=Q['actual_source_sun_direction'];source=json.load(open(D/'main_water_shape_cp8.json'));z=float(source['inferred_water_surface_rel_m']);assert abs(z-3.42)<.00001
ob=bpy.data.objects['basin'];m=ob.data;assert not m.has_custom_normals and len(m.uv_layers)==0 and ob.matrix_world.translation.length<.001
v=[tuple(q.co)for q in m.vertices];faces=[tuple(p.vertices)for p in m.polygons];mi=[p.material_index for p in m.polygons];sm=[p.use_smooth for p in m.polygons];normals=[tuple(p.normal)for p in m.polygons];verts=np.array(v);assert len(faces)>1000
target=[r for r in Q['records']if r['region']=='pale_raised_surface'and r['actual_first']and r['actual_first']['object']=='basin'];assert len(target)==106;hitfaces={r['actual_first']['face']for r in target};assert len(hitfaces)==9
# Connected source main polygon only, not all unrelated water objects.
adj=collections.defaultdict(list)
for i,f in enumerate(faces):
 for j in f:adj[j].append(i)
sel=set();todo=[next(iter(hitfaces))]
while todo:
 i=todo.pop()
 if i in sel:continue
 sel.add(i)
 for j in faces[i]:
  todo.extend(q for q in adj[j]if q not in sel)
assert hitfaces<=sel
ring=np.array(source['ring_xy_m']);selected_vertices=sorted({j for i in sel for j in faces[i]});xy=verts[selected_vertices,:2];assert len(sel)<=len(ring) and len(selected_vertices)<=len(ring)
assert np.max(np.min(np.linalg.norm(xy[:,None,:]-ring[None,:,:],axis=2),axis=1))<.001
assert abs(sum(m.polygons[i].area for i in sel)-source['area_m2'])<.1
for i in sel:
 f=m.polygons[i];assert len(f.vertices)==3 and f.normal.z<-.999999 and max(abs(m.vertices[j].co.z-z)for j in f.vertices)<.0001 and m.materials[f.material_index].name=='Fountain basin water, inactive jets, inferred optical material'
mat=m.materials[m.polygons[next(iter(sel))].material_index];bs=mat.node_tree.nodes.get('Principled BSDF');ior=float(bs.inputs['IOR'].default_value);trans=float(bs.inputs['Transmission Weight'].default_value);rough=float(bs.inputs['Roughness'].default_value);assert abs(ior-1.333)<.001 and abs(trans-.66)<.001
def cast(o,d,dist=3000):
 h,p,n,i,ob,M=S.ray_cast(dg,Vector(o),Vector(d),distance=dist)
 return {'object':ob.original.name,'face':int(i),'xyz_m':list(p),'normal':list(n)}if h else None
def same(a,b,face=True):
 return bool(a)==bool(b)and(not a or(a['object']==b['object']and(not face or a['face']==b['face'])and np.linalg.norm(np.array(a['xyz_m'])-np.array(b['xyz_m']))<.002))
old=[]
for r in Q['records']:
 a=cast(origin,r['direction']);b=r['actual_first'];assert same(a,b),(r['pixel_xy'],a,b)
 if b:assert np.linalg.norm(np.array(a['normal'])-np.array(b['normal']))<.002
 old.append((r,a))
sky=[];inc=[]
for r in target:
 p=Vector(r['actual_first']['xyz_m']);up=p+Vector((0,0,.03));sd=cast(up,sun);ud=cast(up,(0,0,1));top=cast((p.x,p.y,25),(0,0,-1),50);assert top and top['object']=='basin'and top['face']in sel and top['normal'][2]<-.999
 sky.append((up,sd,ud,top));inc.append(float(math.degrees(math.acos(max(-1.,min(1.,-Vector(r['direction']).dot(Vector((0,0,1)))))))))
# Prior CP80 protected geometry/foreground/support gates repeated.
route=G['route'];route_before=[G['support'](*q)for q in route];assert len(route)==417
protected=[(r,cast(r['origin_m'],r['direction']))for r,h in G['old912']];assert len(protected)==912
phys=[(p,cast((*p[:2],p[2]if len(p)>2 else 18),(0,0,-1),50))for p,h in G['physical']];assert len(phys)==154
fence=[(p,cast(p,(0,0,-1),50))for p,h in G['fence']];assert len(fence)==74
anchors=[(p,cast((p.x,p.y,p.z+.5),(0,0,-1),50))for p,h in G['anchors']];assert len(anchors)==2
bindings={o.name:(o.data.name,len(o.data.vertices),len(o.data.polygons),tuple(k.name for k in o.data.materials))for o in S.objects if o.type=='MESH'and o!=ob}
# Exact vertex list, face order/index, material, smooth flags and edge
# connectivity preserved, except selected connected component winding.
newfaces=[tuple(reversed(f))if i in sel else f for i,f in enumerate(faces)];m2=bpy.data.meshes.new(m.name+'_CP84_water_interface');m2.from_pydata(v,[],newfaces);m2.update()
for k in m.materials:m2.materials.append(k)
assert len(m2.vertices)==len(v)and len(m2.polygons)==len(faces)and all(tuple(m2.vertices[i].co)==v[i]for i in range(len(v)))
for i,f in enumerate(m2.polygons):
 assert tuple(f.vertices)==newfaces[i];f.material_index=mi[i];f.use_smooth=sm[i]
 assert np.linalg.norm(np.array(f.normal)-(np.array(normals[i])*(-1 if i in sel else 1)))<.00001
assert {tuple(sorted(e.vertices))for e in m.edges}=={tuple(sorted(e.vertices))for e in m2.edges};assert tuple(k.name for k in m2.materials)==tuple(k.name for k in m.materials)
ob.data=m2;bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get()
assert all((bpy.data.objects[n].data.name,len(bpy.data.objects[n].data.vertices),len(bpy.data.objects[n].data.polygons),tuple(k.name for k in bpy.data.objects[n].data.materials))==q for n,q in bindings.items())
rows=[];flip=0
for r,a in old:
 b=cast(origin,r['direction']);assert same(a,b)
 if a:
  rev=a['object']=='basin'and a['face']in sel;assert np.linalg.norm(np.array(b['normal'])-np.array(a['normal'])*(-1 if rev else 1))<.00001
  if rev:flip+=1;assert b['normal'][2]>.999 and -Vector(r['direction']).dot(Vector(b['normal']))>0
 rows.append({'pixel_xy':r['pixel_xy'],'region':r['region'],'actual_before':a,'actual_after':b})
assert flip==106
for up,sd,ud,top in sky:
 assert same(sd,cast(up,sun))and same(ud,cast(up,(0,0,1)))
 p=top['xyz_m'];b=cast((p[0],p[1],25),(0,0,-1),50);assert same(top,b)and b['normal'][2]>.999
for r,a in protected:assert same(a,cast(r['origin_m'],r['direction']))
for p,a in phys:assert same(a,cast((*p[:2],p[2]if len(p)>2 else 18),(0,0,-1),50))
for p,a in fence:assert same(a,cast(p,(0,0,-1),50))
for p,a in anchors:assert same(a,cast((p.x,p.y,p.z+.5),(0,0,-1),50))
route_after=[G['support'](*q)for q in route];assert all(bool(a)==bool(b)and(not a or a[1]==b[1]and abs(a[0]-b[0])<.001)for a,b in zip(route_before,route_after))
O={'camera':A.camera,'source_CP82_actual_audit_sha256':hashlib.sha256(CP.read_bytes()).hexdigest(),'source_main_water_polygon_area_m2':source['area_m2'],'source_main_water_level_inferred_m':z,'actual_source_component_faces_reversed':sorted(sel),'actual_component_vertices_preserved':len(selected_vertices),'actual_other_basin_faces_preserved':len(faces)-len(sel),'actual_all_basin_vertices_exact':len(v),'actual_edge_incidence_exact':True,'actual_other_mesh_bindings_exact':len(bindings),'actual_water_material_unchanged':mat.name,'material_ior':ior,'material_transmission_weight':trans,'material_roughness':rough,'actual_692_hits_positions_and_face_IDs_unchanged':len(rows),'actual_106_incorrect_visible_main_water_normals_now_upward':flip,'actual_upward_sun_visibility_offset_m':.03,'actual_source_106_offset_up_open':sum(not q[2]for q in sky),'actual_source_106_offset_sun_open':sum(not q[1]for q in sky),'actual_top_down_positions_exact_normal_up_count':len(sky),'actual_air_incidence_angle_min_median_max_deg':np.quantile(inc,[0,.5,1]).tolist(),'hypothetical_water_to_air_critical_angle_deg':math.degrees(math.asin(1/ior)),'limits':'Exact source main water polygon winding only. Existing CP82 upward/sun self-hits at near-zero distance arose from canceled +/-0.015m offset with downward normal; here physical +0.03m above plane. No duplicate-water claim or change. IOR/transmission unchanged; angle metric describes physical interface orientation, not observed photometric effect. Source level remains inferred, no new operation or stone material.', 'actual_all_target_rows':rows,'actual_417_route':len(route),'actual_154_basin':len(phys),'actual_74_fence':len(fence),'actual_2_eyes':len(anchors),'actual_912_foreground':len(protected)}
(F/f'scene_audit_{A.camera}_cp84.json').write_text(json.dumps(O,separators=(',',':'))+'\n');print({k:v for k,v in O.items()if k!='actual_all_target_rows'},flush=True)
if A.render:S.render.filepath=str(F/f'{A.camera}_day_raw_cp84.png');bpy.ops.render.render(write_still=True)
