"""CP80 source-scaled top-eight actual distant foliage candidate.
Selected CP71 geometry baseline, exact old component match; no other edit.
Requires CP80 exact physical preflight and source-qualified data.
Run with --render only after explicit approved renderer slot.
"""
import sys,pathlib,runpy,json,gzip,hashlib,collections,math,argparse,numpy as np
from mathutils import Vector
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
P=argparse.ArgumentParser();P.add_argument('--render',action='store_true');P.add_argument('--camera',choices=('distal_basin','distal_basin_translate2m'),default='distal_basin');A=P.parse_args(sys.argv[sys.argv.index('--')+1:]if '--'in sys.argv else [])
sys.argv=[sys.argv[0],'--','--camera',A.camera];G=runpy.run_path(str(R/'src/render_distal_sidewalk_cp71.py'))
import bpy
import bounded_source_crown_geometry_cp80 as PLANE
import measured_paulownia_geometry_cp34 as PAUL
S=bpy.context.scene;bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get()
J=json.load(open(D/'distal_source_trees_cp80.json'));K=json.load(open(F/'distal_tree_exact_removal_preflight_cp80.json'));Q=json.load(gzip.open(F/'distal_crown_identity_cp79.json.gz'));assert J['source_top8_ids']==K['source_selected_top8_ids'];assert J['source_CP79_association_sha256']==K['source_CP79_association_sha256']
source={r['municipal_id']:r for r in J['records']};old={r['municipal_id']:r for r in K['records']};assert len(source)==len(old)==8
def cast(o,d,dist=3000):
 h,p,n,i,ob,M=S.ray_cast(dg,Vector(o),Vector(d),distance=dist);return (ob.original.name,int(i),list(p))if h else None
def same(a,b):
 return bool(a)==bool(b)and(not a or (a[0]==b[0]and np.linalg.norm(np.array(a[2])-np.array(b[2]))<.002))
def support(x,y):
 a=[]
 for n in G['support_names']:
  ob=bpy.data.objects.get(n)
  if ob:
   h,p,nn,i=ob.ray_cast(Vector((x,y,150)),Vector((0,0,-1)),distance=300)
   if h:a.append((float(p.z),n))
 return max(a)if a else None
route=G['route'];assert len(route)==417
before_route=[support(*p)for p in route];route_up=[cast((p[0],p[1],h[0]+.04),(0,0,1),2.16)if h else None for p,h in zip(route,before_route)]
physical=[(p,cast((*p[:2],p[2] if len(p)>2 else 18),(0,0,-1),50))for p,h in G['physical']];assert len(physical)==154
anchors=[(pos,cast((pos.x,pos.y,pos.z+.5),(0,0,-1),50))for pos,r,h in G['anchors']]
fence=[(p,cast(p,(0,0,-1),50))for p,h in G['fence']]
old912=[(r,cast(r['origin_m'],r['direction']))for r in G['old']];assert len(old912)==912
origin=Q['actual_camera_xyz_m'];raw=[]
for r in Q['records']:
 a=cast(origin,r['direction']);b=r['first'];assert bool(a)==bool(b)
 if b:assert a[0]==b['object'] and a[1]==b['face'] and np.linalg.norm(np.array(a[2])-np.array(b['hit_m']))<.002
 raw.append((r,a))
remove=collections.defaultdict(set);gonefaces=collections.defaultdict(set)
for i,q in old.items():
 for kind in ('leaf','trunk'):
  r=q[kind];ob=bpy.data.objects[r['object']];m=ob.data;vv=np.array([list(ob.matrix_world@m.vertices[k].co)for k in r['vertices']]);assert hashlib.sha256(vv.astype('<f8').tobytes()).hexdigest()==r['geometry_sha256']
  assert np.max(abs(vv-np.array(r['xyz_m'])))<1e-6;assert all(set(m.polygons[j].vertices)<=set(r['vertices'])for j in r['faces'])
  assert not remove[r['object']].intersection(r['vertices']);remove[r['object']].update(r['vertices']);gonefaces[r['object']].update(r['faces'])
assert sum(map(len,remove.values()))==192
existing={o.name:(o.data.name,len(o.data.vertices),len(o.data.polygons),tuple(m.name for m in o.data.materials))for o in S.objects if o.type=='MESH'}
removed=[]
for name,cut in remove.items():
 ob=bpy.data.objects[name];m=ob.data;assert not m.has_custom_normals and ob.data.shape_keys is None
 v=[tuple(q.co)for q in m.vertices];fi=[tuple(p.vertices)for p in m.polygons];mi=[p.material_index for p in m.polygons];sm=[p.use_smooth for p in m.polygons];old_uv={l.name:[tuple(x.uv)for x in l.data]for l in m.uv_layers}
 keepv=[i for i in range(len(v))if i not in cut];keepf=[i for i,f in enumerate(fi)if not any(j in cut for j in f)];assert set(range(len(fi)))-set(keepf)==gonefaces[name];mp={j:i for i,j in enumerate(keepv)}
 vv=[v[i]for i in keepv];ff=[tuple(mp[j]for j in fi[i])for i in keepf];new=bpy.data.meshes.new(m.name+'_cp80_exact');new.from_pydata(vv,[],ff);new.update();assert len(new.vertices)==len(vv)and len(new.polygons)==len(ff)
 for mat in m.materials:new.materials.append(mat)
 for k,i in enumerate(keepf):
  f=new.polygons[k];assert tuple(f.vertices)==ff[k];f.material_index=mi[i];f.use_smooth=sm[i]
 for uname,uv in old_uv.items():
  l=new.uv_layers.new(name=uname)
  for j,i in enumerate(keepf):
   oldf=m.polygons[i];newf=new.polygons[j]
   for a,b in zip(oldf.loop_indices,newf.loop_indices):l.data[b].uv=uv[a]
 assert all(tuple(new.vertices[k].co)==v[i]for k,i in enumerate(keepv))
 ob.data=new;removed.append({'object':name,'vertices_removed':len(cut),'faces_removed':len(gonefaces[name]),'retained_vertices_exact':len(vv),'retained_faces_exact':len(ff),'retained_material_smooth_uv_layers':list(old_uv)})
class Batch:
 def __init__(self):self.v=[];self.f=[]
 def add(self,v,f):
  k=len(self.v);self.v.extend(tuple(x)for x in v);self.f.extend(tuple(k+i for i in a)for a in f)
def makebeam(batches):
 def beam(k,a,b,radius,sides=6,r2=None):
  a=Vector(a);b=Vector(b);d=b-a
  if d.length<.001:return
  d.normalize();u=d.cross(Vector((0,0,1)))
  if u.length<.01:u=d.cross(Vector((0,1,0)))
  u.normalize();v=d.cross(u).normalized();r2=radius if r2 is None else r2
  vs=[p+(u*math.cos(i*math.tau/sides)+v*math.sin(i*math.tau/sides))*r for p,r in ((a,radius),(b,r2))for i in range(sides)];fs=[tuple(range(sides-1,-1,-1)),tuple(range(sides,2*sides))]+[(i,(i+1)%sides,(i+1)%sides+sides,i+sides)for i in range(sides)];batches[k].add(vs,fs)
 return beam
def chestnut_mat(i):
 name=f'CP80 original compound Aesculus leaf spray {i}';m=bpy.data.materials.get(name)
 if m:return m
 base=bpy.data.materials[f'Original lobed plane leaf spray {i}'];m=base.copy();m.name=name;tx=[n for n in m.node_tree.nodes if n.bl_idname=='ShaderNodeTexImage'];assert len(tx)==1
 tx[0].image=bpy.data.images.load(str(R/'materials'/f'original_aesculus_spray_cp79_{i}.png'),check_existing=True);tx[0].image.pack();return m
def bark_mat():
 name='CP80 generic gray brown Aesculus bark original inference';m=bpy.data.materials.get(name)
 if m:return m
 m=bpy.data.materials['London plane mottled bark original modeled material'].copy();m.name=name
 ramp=next(n for n in m.node_tree.nodes if n.bl_idname=='ShaderNodeValToRGB');ramp.color_ramp.elements[0].color=(.105,.086,.065,1);ramp.color_ramp.elements[-1].color=(.23,.205,.18,1);return m
models=[];newnames=set()
for i,q in source.items():
 rec=old[i];x,y=q['osm_xy_m'];g=support(x,y);assert g and abs(g[0]-rec['actual_ground_support_z_m'])<.001;z=g[0];rr=q['modeled_trunk_radius_at_1.3m_m'];gen=q['source_genus'];measured=gen=='Paulownia'
 if measured:
  keys=['paulownia_bark_cp34']+[f'paulownia_spray_cp34_{j}'for j in range(3)];b={k:Batch()for k in keys};beam=makebeam(b);ax=np.array(J['measured_paulownia_anchors_xyz_m'])[q['source_anchor_start']:q['source_anchor_start']+q['source_anchor_count']];result=PAUL.draw_tree(q,ax,z,b,beam);cent=np.array(result['actual_card_centers_m']);held=np.array(q['held_points_xyz_m']);dist=np.concatenate([np.sqrt(np.min(np.sum((z0[:,None,:]-cent[None,:,:])**2,axis=2),axis=1))for z0 in np.array_split(held,10)]);cov=float(np.mean(dist<=.85));assert cov>.84;result['independent_active_anchor_held_fraction_within_.85m']=cov;result['independent_active_anchor_held_p90_m']=float(np.quantile(dist,.9));mats={keys[0]:bpy.data.materials['Original rough gray brown Paulownia bark']};mats.update({k:bpy.data.materials[f'Original cordate Paulownia leaf spray {j}']for j,k in enumerate(keys[1:])})
 else:
  keys=['plane_bark_cp31']+[f'plane_spray_cp31_{j}'for j in range(4)];b={k:Batch()for k in keys};beam=makebeam(b);result=PLANE.draw_tree(q,z,b,beam);mats={keys[0]:bpy.data.materials['London plane mottled bark original modeled material']if gen=='Platanus'else bark_mat()};mats.update({k:(bpy.data.materials[f'Original lobed plane leaf spray {j}']if gen=='Platanus'else chestnut_mat(j))for j,k in enumerate(keys[1:])})
 # Source-genus inferred horizontal crown bound, physical leaf card scale kept.
 if not measured:
  limit=result['modeled_horizontal_crown_limit_m'];leafpts=np.array([v for k,bt in b.items()if k!=keys[0]for v in bt.v]);woodpts=np.array(b[keys[0]].v);lr=float(np.max(np.linalg.norm(leafpts[:,:2]-[x,y],axis=1)));wr=float(np.max(np.linalg.norm(woodpts[:,:2]-[x,y],axis=1)));assert lr<=limit+.0001 and wr<=limit+.25;(result.update({'actual_leaf_vertex_horizontal_radius_m':lr,'actual_wood_vertex_horizontal_radius_m':wr}))
 # Short rooted base collar, source circumference unchanged at +1.3m.
 # Actual terrain footprint preflight ensures physical support around collar.
 foot=min([z]+[r[2]for r in rec['actual_footprint_support']]);beam(keys[0],(x,y,foot-.025),(x,y,z+.025),rr*1.18,10,rr*1.18)
 objects=[]
 for k,bt in b.items():
  if not bt.v:continue
  name=f'CP80 tree {i} '+k;m=bpy.data.meshes.new(name);m.from_pydata(bt.v,[],bt.f);m.update();o=bpy.data.objects.new(name,m);bpy.context.collection.objects.link(o);m.materials.append(mats[k]);newnames.add(name)
  if k!=keys[0]:
   uv=m.uv_layers.new(name='Spray UV')
   for f in m.polygons:
    assert len(f.vertices)==4
    for li,co in zip(f.loop_indices,[(0,0),(1,0),(1,1),(0,1)]):uv.data[li].uv=co
  else:
   for f in m.polygons:f.use_smooth=len(f.vertices)==4
  objects.append({'object':name,'vertices':len(m.vertices),'faces':len(m.polygons)})
 models.append({'municipal_id':i,'source_genus':gen,'source_measured_crown':measured,'actual_ground_support_m':z,'modeled_root_xy_m':[x,y],'physical_root_collar_bottom_m':foot-.025,'model_audit':result,'new_meshes':objects})
bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get()
assert all((bpy.data.objects[n].data.name,len(bpy.data.objects[n].data.vertices),len(bpy.data.objects[n].data.polygons),tuple(m.name for m in bpy.data.objects[n].data.materials))==v for n,v in existing.items()if n not in remove)
for a,b in zip(before_route,[support(*q)for q in route]):assert bool(a)==bool(b)and(not a or (a[1]==b[1]and abs(a[0]-b[0])<.001))
for p,h,b in zip(route,before_route,route_up):
 if h:
  a=cast((p[0],p[1],h[0]+.04),(0,0,1),2.16)
  assert not (a and a[0]in newnames and not same(a,b)),(p,a)
for p,h in physical:assert same(h,cast((*p[:2],p[2] if len(p)>2 else 18),(0,0,-1),50))
for pos,h in anchors:assert same(h,cast((pos.x,pos.y,pos.z+.5),(0,0,-1),50))
for p,h in fence:assert same(h,cast(p,(0,0,-1),50))
for r,h in old912:assert same(h,cast(r['origin_m'],r['direction'])),('old foreground control changed',r['pixel_xy'])
counts=collections.Counter()
for r,h in raw:
 a=cast(origin,r['direction']);selected=bool(h and h[1]in gonefaces.get(h[0],set()));new=bool(a and a[0]in newnames)
 if selected:counts['selected_old_source_trunk_replaced' if h[0]=='trunk'else 'selected_old_source_blob_replaced']+=1
 elif new:counts['new_source_tree_occlusion']+=1
 else:assert same(a,h),(r['pixel_xy'],a,h);counts['unchanged_unselected_raw_hit']+=1
assert counts['selected_old_source_blob_replaced']==68
O={'camera':A.camera,'source_CP79_association_sha256':J['source_CP79_association_sha256'],'source_top8_ids':J['source_top8_ids'],'exact_removed_geometry':removed,'source_trees':models,'unchanged_other_mesh_binding_counts':len(existing)-len(remove),'actual_417_route_support_and_head_clearance':len(route),'actual_154_basin_crest':len(physical),'actual_camera_eye_support_count':len(anchors),'actual_fence_support_count':len(fence),'actual_old_912_foreground_rays_unchanged':len(old912),'actual_frozen_809_green_ray_counts':dict(counts),'limits':'Existing CP71 only; eight exact isolated original visual tree blobs and trunks. Seven species/height/circumference/location source-scaled inferred branch/canopy shapes; one measured occupancy-constrained Paulownia. No ground or other geometry edits. Actual ray occlusion is not photometric alpha evaluation. New tree assets original, source leaf morphology only.'}
(F/f'scene_audit_{A.camera}_cp80.json').write_text(json.dumps(O,separators=(',',':'))+'\n');print({k:v for k,v in O.items()if k not in ('source_trees','exact_removed_geometry')},flush=True)
if A.render:S.render.filepath=str(F/f'{A.camera}_day_raw_cp80.png');bpy.ops.render.render(write_still=True)
