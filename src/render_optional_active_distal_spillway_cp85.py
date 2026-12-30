"""CP85 optional historically documented active distal spillway appearance.
Run CP84 normal-qualified inactive baseline first. Preserve all measured
stone/terrain/route. Only existing main water plane and thin connected film,
source cap connector and narrow foam patches. Explicitly inferred historical
appearance, not current state/flow or precise hydraulics.
"""
import sys,pathlib,runpy,json,gzip,hashlib,argparse,collections,math,numpy as np
from mathutils import Vector
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof';P=argparse.ArgumentParser();P.add_argument('--render',action='store_true');P.add_argument('--camera',choices=('distal_basin','distal_basin_translate2m'),default='distal_basin');A=P.parse_args(sys.argv[sys.argv.index('--')+1:]if '--'in sys.argv else [])
sys.argv=[sys.argv[0],'--','--camera',A.camera];G=runpy.run_path(str(R/'src/render_main_water_interface_cp84.py'))
import bpy,terrace_cp2 as T
S=bpy.context.scene;bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get();J=json.load(open(D/'active_distal_spillway_source_cp85.json'));assert J['source_geometry_gate'];B=json.load(open(D/'distal_basin_fit_cp62.json'));C=json.load(gzip.open(D/'distal_basin_cut_cp62.json.gz'));assert hashlib.sha256((D/'distal_basin_fit_cp62.json').read_bytes()).hexdigest()==J['source_CP62_fit_sha256'];assert hashlib.sha256((D/'distal_basin_cut_cp62.json.gz').read_bytes()).hexdigest()==J['source_CP62_cut_sha256']
level=J['optional_historical_active_water_z_m'];oldlevel=J['source_inferred_inactive_main_water_z_m'];cz=J['source_geometry_preflight']['existing_catch_water_z_m'];center=B['center_sc_m'];R0,R1,R2,R3=C['source_plan_radii_m'];s0=C['source_plan_cut_station_m'];crest=B['municipal_source']['main_side_return_crest_z_m'];N=160
assert abs(level-crest-.008)<.000001 and abs(oldlevel-3.42)<.000001
def row(rad,z):
 th=math.acos((s0-center[0])/rad);return np.array([(*T.xy(center[0]+rad*math.cos(-th+2*th*j/N),center[1]+rad*math.sin(-th+2*th*j/N)),z)for j in range(N+1)])
lip=bpy.data.objects['cp62_rounded_inner_lip'];lv=np.array([list(lip.matrix_world@v.co)for v in lip.data.vertices])
# Actual exact retained source stone support at every relevant film profile.
for rad,z in [(R0+.55,crest),(R0+.74,crest-.035),(R1,crest-.19),(R1,cz)]:
 pts=row(rad,z)
 for a in np.array_split(pts,8):assert np.max(np.min(np.linalg.norm(a[:,None,:]-lv[None,:,:],axis=2),axis=1))<.001
def cast(o,d,dist=3000):
 h,p,n,i,ob,M=S.ray_cast(dg,Vector(o),Vector(d),distance=dist);return {'object':ob.original.name,'face':int(i),'xyz_m':list(p),'normal':list(n)}if h else None
def same(a,b):
 return bool(a)==bool(b)and(not a or(a['object']==b['object']and np.linalg.norm(np.array(a['xyz_m'])-np.array(b['xyz_m']))<.002))
# Actual source catch contact at each interior arc sample. No fake water
# through terrain, stone or proxy. Endpoints checked inside the exact arc.
contacts=[]
for p in row(R1+.05,cz)[1:-1]:
 h=cast((p[0],p[1],20),(0,0,-1),30);assert h and h['object']=='cp62_catch_water_visual'and abs(h['xyz_m'][2]-cz)<.002,(p,h)
 contacts.append(h)
assert len(contacts)==159
route=G['route'];support=G['G']['support'];before_route=[support(*r)for r in route];assert len(route)==417
head=[cast((r[0],r[1],p[0]+.04),(0,0,1),2.16)if p else None for r,p in zip(route,before_route)]
phys=[(p,cast((*p[:2],p[2]if len(p)>2 else 18),(0,0,-1),50))for p,h in G['phys']];assert len(phys)==154
fence=[(p,cast(p,(0,0,-1),50))for p,h in G['fence']];assert len(fence)==74
anchors=[(p,cast((p.x,p.y,p.z+.5),(0,0,-1),50))for p,h in G['anchors']];assert len(anchors)==2
old912=[(r,cast(r['origin_m'],r['direction']))for r,h in G['protected']];assert len(old912)==912
Q=json.load(gzip.open(F/'distal_basin_surface_identity_cp82.json.gz'));origin=Q['actual_camera_xyz_m'];raw=[(r,cast(origin,r['direction']))for r in Q['records']]
main=bpy.data.objects['basin'];extension=bpy.data.objects['cp62_main_missing_distal_water_only'];mi=sorted(G['selected_vertices']);m=main.data;em=extension.data;assert all(abs(m.vertices[i].co.z-oldlevel)<.0001 for i in mi);assert all(abs(v.co.z-oldlevel)<.0001 for v in em.vertices);assert all(p.normal.z>.999 for p in em.polygons)
def meshhash(o):
 m=o.data;h=hashlib.sha256(np.array([tuple(v.co)for v in m.vertices],dtype='<f4').tobytes());h.update(json.dumps([list(p.vertices)for p in m.polygons],separators=(',',':')).encode());h.update(json.dumps([q.name for q in m.materials]).encode());return h.hexdigest()
protected_meshes={n:meshhash(bpy.data.objects[n])for n in ('cp62_rounded_inner_lip','cp62_municipal_outer_crest','cp62_catch_water_visual','cp62_retained_shortened_side_wall','cp62_retained_shortened_side_cap')}
oldV=[tuple(v.co)for v in m.vertices];oldE=[tuple(v.co)for v in em.vertices];other={o.name:(o.data.name,len(o.data.vertices),len(o.data.polygons),tuple(k.name for k in o.data.materials))for o in S.objects if o.type=='MESH'and o not in (main,extension)}
for i in mi:m.vertices[i].co.z=level
for v in em.vertices:v.co.z=level
m.update();em.update()
assert all(tuple(v.co)==oldV[i]for i,v in enumerate(m.vertices)if i not in set(mi))
assert all(tuple(m.vertices[i].co[:2])==tuple(oldV[i][:2])and abs(m.vertices[i].co.z-level)<.0001 for i in mi)
assert all(tuple(v.co[:2])==tuple(oldE[i][:2])and abs(v.co.z-level)<.0001 for i,v in enumerate(em.vertices))
mat=main.data.materials[main.data.polygons[next(iter(G['sel']))].material_index];assert mat.name=='Fountain basin water, inactive jets, inferred optical material'
def make_tris(name,tris,z,mat):
 v=[];f=[]
 for t in tris:
  p=np.array(t);a=len(v);v.extend([(*q,z)for q in t]);f.append((a,a+1,a+2)if np.linalg.det(np.c_[p,np.ones(3)])>0 else(a,a+2,a+1))
 mesh=bpy.data.meshes.new(name);mesh.from_pydata(v,[],f);mesh.update();ob=bpy.data.objects.new(name,mesh);bpy.context.collection.objects.link(ob);mesh.materials.append(mat);assert all(p.normal.z>.999 for p in mesh.polygons);return ob
connector=make_tris('CP85 optional crest-connected active water',J['flat_connector_triangles_xy'],level,mat)
# Original representative air-entrained film shader, physically sized
# arc/world UV. No emission, no opaque color overlay, no copied pixels.
film_mat=bpy.data.materials.new('CP85 optional historic thin moving water sheet (inferred static snapshot)');film_mat.use_nodes=True;n=film_mat.node_tree.nodes;l=film_mat.node_tree.links;bs=n.get('Principled BSDF');bs.inputs['Base Color'].default_value=(.68,.76,.75,1);bs.inputs['IOR'].default_value=1.333;bs.inputs['Transmission Weight'].default_value=.88;bs.inputs['Roughness'].default_value=.18
uv=n.new('ShaderNodeUVMap');uv.uv_map='Metric arc-height';scale=n.new('ShaderNodeVectorMath');scale.operation='MULTIPLY';scale.inputs[1].default_value=(18,1.7,1);l.new(uv.outputs['UV'],scale.inputs[0]);noise=n.new('ShaderNodeTexNoise');noise.inputs['Scale'].default_value=1;noise.inputs['Detail'].default_value=3;noise.inputs['Roughness'].default_value=.67;l.new(scale.outputs['Vector'],noise.inputs['Vector'])
def ramp(out,lo,hi):
 q=n.new('ShaderNodeMapRange');q.inputs['To Min'].default_value=lo;q.inputs['To Max'].default_value=hi;l.new(noise.outputs['Fac'],q.inputs['Value']);l.new(q.outputs['Result'],bs.inputs[out])
ramp('Transmission Weight',.70,.97);ramp('Roughness',.11,.30)
bump=n.new('ShaderNodeBump');bump.inputs['Strength'].default_value=.32;bump.inputs['Distance'].default_value=.004;l.new(noise.outputs['Fac'],bump.inputs['Height']);l.new(bump.outputs['Normal'],bs.inputs['Normal'])
mesh=bpy.data.meshes.new('CP85 water film');mesh.from_pydata(J['sheet_vertices_xyz_m'],[],J['sheet_faces']);mesh.update();film=bpy.data.objects.new('CP85 optional thin active spillway film',mesh);bpy.context.collection.objects.link(film);mesh.materials.append(film_mat);uvl=mesh.uv_layers.new(name='Metric arc-height')
for f in mesh.polygons:
 for li in f.loop_indices:uvl.data[li].uv=J['sheet_uv_metric_arc_height'][mesh.loops[li].vertex_index]
 # Outward/upward orientation from physical lip, never underside.
 p=f.center;sc=T.station(p[:2]);d=np.array([sc[0]-center[0],sc[1]-center[1]]);d/=np.linalg.norm(d);nxy=np.array(T.U)*d[0]+np.array(T.V)*d[1];assert f.normal.z>=-.0001 and np.dot(f.normal[:2],nxy)>=-.0001
foam_mat=bpy.data.materials.new('CP85 sparse representative contact foam (inferred)');foam_mat.use_nodes=True;n=foam_mat.node_tree.nodes;l=foam_mat.node_tree.links;bs=n.get('Principled BSDF');bs.inputs['Base Color'].default_value=(.70,.78,.74,1);bs.inputs['Roughness'].default_value=.55;bs.inputs['Transmission Weight'].default_value=.06
coord=n.new('ShaderNodeTexCoord');noise=n.new('ShaderNodeTexNoise');noise.inputs['Scale'].default_value=22;noise.inputs['Detail'].default_value=2.4;l.new(coord.outputs['Object'],noise.inputs['Vector']);q=n.new('ShaderNodeMapRange');q.inputs['From Min'].default_value=.46;q.inputs['From Max'].default_value=.72;q.inputs['To Min'].default_value=0;q.inputs['To Max'].default_value=.78;l.new(noise.outputs['Fac'],q.inputs['Value']);l.new(q.outputs['Result'],bs.inputs['Alpha'])
foam=make_tris('CP85 optional sparse water contact foam',J['foam_triangles_xy'],J['foam_surface_z_m'],foam_mat)
bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get()
assert all((bpy.data.objects[n].data.name,len(bpy.data.objects[n].data.vertices),len(bpy.data.objects[n].data.polygons),tuple(k.name for k in bpy.data.objects[n].data.materials))==q for n,q in other.items());assert all(meshhash(bpy.data.objects[n])==h for n,h in protected_meshes.items())
newnames={connector.name,film.name,foam.name,main.name,extension.name};changednames={connector.name,film.name,foam.name};waternames={main.name,extension.name,connector.name,film.name,foam.name}
def qualify(a,b):
 if same(a,b):return 'unchanged'
 assert b and b['object']in waternames,(a,b)
 p=b['xyz_m'];s,c=T.station(p[:2]);rr=math.hypot(s-center[0],c-center[1])
 # New distal film/foam geometry strictly in source nonwalkable basin.
 if b['object']in changednames:assert rr<R2 and s>=s0-.003
 return 'source_water_state_requalified'
for r,p,h in zip(route,before_route,head):
 q=support(*r);assert bool(p)==bool(q)and(not p or(p[1]==q[1]and abs(p[0]-q[0])<.001))
 if p:assert same(h,cast((r[0],r[1],p[0]+.04),(0,0,1),2.16))
for p,h in fence:assert same(h,cast(p,(0,0,-1),50))
for p,h in anchors:assert same(h,cast((p.x,p.y,p.z+.5),(0,0,-1),50))
pcounts=collections.Counter(qualify(a,cast((*p[:2],p[2]if len(p)>2 else 18),(0,0,-1),50))for p,a in phys)
r_counts=collections.Counter(qualify(a,cast(r['origin_m'],r['direction']))for r,a in old912)
raw_counts=collections.Counter(qualify(a,cast(origin,r['direction']))for r,a in raw)
# Actual source film crest seam and falling sheet termination; no unsupported span.
crest_hits=[]
for p in row(R0+.55,level)[1:-1]:
 h=cast((p[0],p[1],20),(0,0,-1),30);assert h and h['object']in waternames and abs(h['xyz_m'][2]-level)<.015,(p,h);crest_hits.append(h)
assert len(crest_hits)==159
O={'camera':A.camera,'historical_source':J['historical_documentary_source'],'source_inactive_level_inferred_m':oldlevel,'optional_active_level_inferred_m':level,'actual_main_water_vertices_raised':len(mi),'actual_missing_extension_vertices_raised':len(oldE),'source_catch_level_unchanged_m':cz,'actual_source_lip_profile_points_verified':4*(N+1),'actual_interior_film_catch_contact_probes':len(contacts),'actual_crest_connected_top_down_probes':len(crest_hits),'actual_unchanged_other_mesh_bindings':len(other),'exact_unchanged_source_lip_crest_catch_side_mesh_hashes':protected_meshes,'actual_417_route_support_and_head_clearance':len(route),'actual_74_fence':len(fence),'actual_2_eyes':len(anchors),'actual_154_basin_requalified_state_counts':dict(pcounts),'actual_912_source_ray_state_counts':dict(r_counts),'actual_692_target_ray_state_counts':dict(raw_counts),'new_active_visual_meshes':[{'name':o.name,'vertices':len(o.data.vertices),'faces':len(o.data.polygons)}for o in (connector,film,foam)],'limits':'Optional modeled historical active source-photo appearance only, never current-operation default. Actual source municipal crest/stone geometry unchanged; inferred active level and representative thin water film with approximate air-entrainment/streaks/contact foam, no hydraulics or exact flow claim. No new fixture placement. All route/eye/fence controls unchanged; explicit only source basin/water ray state requalification.'}
(F/f'scene_audit_{A.camera}_cp85.json').write_text(json.dumps(O,separators=(',',':'))+'\n');print(O,flush=True)
if A.render:S.render.filepath=str(F/f'{A.camera}_day_raw_cp85.png');bpy.ops.render.render(write_still=True)
