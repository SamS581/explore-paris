"""CP88 representative mapped context crown candidate, CP84 inactive base.
Strict exact prior proxy removal, old source position/envelope, original
generic leaf assets; no municipal identity/height/species claim.
"""
import sys,pathlib,runpy,json,gzip,hashlib,collections,math,argparse,numpy as np
from mathutils import Vector
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof';P=argparse.ArgumentParser();P.add_argument('--render',action='store_true');P.add_argument('--camera',choices=('distal_basin','distal_basin_translate2m'),default='distal_basin');A=P.parse_args(sys.argv[sys.argv.index('--')+1:]if '--'in sys.argv else [])
sys.argv=[sys.argv[0],'--','--camera',A.camera];G=runpy.run_path(str(R/'src/render_main_water_interface_cp84.py'))
import bpy,representative_crown_geometry_cp88 as MODEL
S=bpy.context.scene;bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get();J=json.load(open(D/'representative_osm_context_cp88.json'));P0=F/'representative_osm_context_preflight_cp88.json';K=json.load(open(P0));assert K['physical_gate'] and K['source_preflight_registry_sha256']==hashlib.sha256((D/'representative_osm_context_cp88.json').read_bytes()).hexdigest()
Q=json.load(gzip.open(F/'distal_crown_identity_cp79.json.gz'));assert hashlib.sha256((F/'distal_crown_identity_cp79.json.gz').read_bytes()).hexdigest()==J['source_CP79_actual_ray_sha256'];assert len(Q['records'])==809
sel={r['osm_id']:r for r in K['actual_selected']};assert len(sel)==K['actual_qualified_visible_trees']>=12 and K['actual_current_target_visible_hits']>=150
asset=json.load(open(F/'original_generic_broadleaf_cp88.json'));assert len(asset['assets'])==4
for r in asset['assets']:assert hashlib.sha256((R/'materials'/r['file']).read_bytes()).hexdigest()==r['sha256'] and r['leaf_count']==11
def cast(o,d,dist=3000):
 h,p,n,i,ob,M=S.ray_cast(dg,Vector(o),Vector(d),distance=dist);return {'object':ob.original.name,'face':int(i),'xyz_m':list(p),'normal':list(n)}if h else None
def same(a,b):
 return bool(a)==bool(b)and(not a or(a['object']==b['object']and np.linalg.norm(np.array(a['xyz_m'])-np.array(b['xyz_m']))<.002 and np.linalg.norm(np.array(a['normal'])-np.array(b['normal']))<.002))
support=G['G']['support'];route=G['route'];r0=[support(*p)for p in route];head=[cast((*p,g[0]+.04),(0,0,1),2.16)if g else None for p,g in zip(route,r0)];assert len(route)==417
phys=[(p,cast((*p[:2],p[2]if len(p)>2 else 18),(0,0,-1),50))for p,h in G['phys']];assert len(phys)==154
fence=[(p,cast(p,(0,0,-1),50))for p,h in G['fence']];anchors=[(p,cast((p.x,p.y,p.z+.5),(0,0,-1),50))for p,h in G['anchors']];assert len(fence)==74 and len(anchors)==2
old912=[(r,cast(r['origin_m'],r['direction']))for r,h in G['protected']];assert len(old912)==912
old692=[(r,cast(G['origin'],r['direction']))for r,h in G['old']];assert len(old692)==692
remove=collections.defaultdict(set);gone=collections.defaultdict(set);which={}
for oid,r in sel.items():
 g=support(*r['osm_xy_m']);assert g and g[1]==r['actual_ground_object']and abs(g[0]-r['actual_ground_support_z_m'])<.001
 for k in ('leaf','trunk'):
  v=r[k];o=bpy.data.objects[v['object']];m=o.data;xyz=np.array([list(o.matrix_world@m.vertices[i].co)for i in v['vertices']]);assert hashlib.sha256(xyz.astype('<f8').tobytes()).hexdigest()==v['geometry_sha256'];assert np.max(abs(xyz-np.array(v['xyz_m'])))<1e-6
  assert all(set(m.polygons[i].vertices)<=set(v['vertices'])for i in v['faces']);assert not remove[o.name].intersection(v['vertices'])
  remove[o.name].update(v['vertices']);gone[o.name].update(v['faces'])
  for i in v['faces']:which[(o.name,i)]=oid
assert sum(map(len,remove.values()))==24*len(sel)
raw=[(r,cast(Q['actual_camera_xyz_m'],r['direction']))for r in Q['records']]
before_hits=collections.Counter(which[(a['object'],a['face'])]for r,a in raw if a and (a['object'],a['face'])in which)
assert all(before_hits[k]==q['actual_current_visible_hit_count']for k,q in sel.items());assert sum(before_hits.values())==K['actual_current_target_visible_hits']
other={o.name:(o.data.name,len(o.data.vertices),len(o.data.polygons),tuple(k.name for k in o.data.materials))for o in S.objects if o.type=='MESH'and o.name not in remove}
removed=[]
for name,cut in remove.items():
 o=bpy.data.objects[name];m=o.data;assert not m.has_custom_normals and m.shape_keys is None
 v=[tuple(q.co)for q in m.vertices];faces=[tuple(p.vertices)for p in m.polygons];keepv=[i for i in range(len(v))if i not in cut];keepf=[i for i,f in enumerate(faces)if not any(j in cut for j in f)];assert set(range(len(faces)))-set(keepf)==gone[name]
 mp={j:i for i,j in enumerate(keepv)};nv=[v[i]for i in keepv];nf=[tuple(mp[j]for j in faces[i])for i in keepf];n=bpy.data.meshes.new(m.name+'_CP88_exact_proxy_clip');n.from_pydata(nv,[],nf);n.update()
 for k in m.materials:n.materials.append(k)
 for j,i in enumerate(keepf):
  p=n.polygons[j];q=m.polygons[i];assert tuple(p.vertices)==nf[j];p.material_index=q.material_index;p.use_smooth=q.use_smooth
 for lay in m.uv_layers:
  u=n.uv_layers.new(name=lay.name)
  for j,i in enumerate(keepf):
   for a,b in zip(n.polygons[j].loop_indices,m.polygons[i].loop_indices):u.data[a].uv=lay.data[b].uv
 assert all(tuple(n.vertices[j].co)==v[i]for j,i in enumerate(keepv));o.data=n;removed.append({'object':name,'vertices_removed':len(cut),'faces_removed':len(gone[name]),'retained_vertices_exact':len(nv),'retained_faces_exact':len(nf)})
class Batch:
 def __init__(self):self.v=[];self.f=[]
 def add(self,v,f):
  k=len(self.v);self.v.extend(tuple(x)for x in v);self.f.extend(tuple(i+k for i in a)for a in f)
def makebeam(b):
 def beam(k,a,z,r,n=6,r2=None):
  a=Vector(a);z=Vector(z);d=z-a
  if d.length<.001:return
  d.normalize();u=d.cross(Vector((0,0,1)))
  if u.length<.01:u=d.cross(Vector((0,1,0)))
  u.normalize();v=d.cross(u).normalized();r2=r if r2 is None else r2
  vs=[p+(u*math.cos(i*math.tau/n)+v*math.sin(i*math.tau/n))*rr for p,rr in((a,r),(z,r2))for i in range(n)];fs=[tuple(range(n-1,-1,-1)),tuple(range(n,2*n))]+[(i,(i+1)%n,(i+1)%n+n,i+n)for i in range(n)];b[k].add(vs,fs)
 return beam
mats={}
for i,r in enumerate(asset['assets']):
 base=bpy.data.materials[f'Original lobed plane leaf spray {i}'];m=base.copy();m.name=f'CP88 original generic broadleaf twig {i}';tx=[n for n in m.node_tree.nodes if n.bl_idname=='ShaderNodeTexImage'];assert len(tx)==1;tx[0].image=bpy.data.images.load(str(R/'materials'/r['file']),check_existing=True);tx[0].image.pack();mats['spray'+str(i)]=m
bark=bpy.data.materials['London plane mottled bark original modeled material'].copy();bark.name='CP88 generic modeled broadleaf bark';ramp=next(n for n in bark.node_tree.nodes if n.bl_idname=='ShaderNodeValToRGB');ramp.color_ramp.elements[0].color=(.092,.071,.046,1);ramp.color_ramp.elements[-1].color=(.20,.178,.145,1);mats['bark']=bark
models=[];newnames={}
for oid,r in sel.items():
 b={k:Batch()for k in mats};result=MODEL.draw(r,b,makebeam(b));models.append(result)
 for k,bt in b.items():
  if not bt.f:continue
  name=f'CP88 context {oid.split("/")[-1]} {k}';m=bpy.data.meshes.new(name);m.from_pydata(bt.v,[],bt.f);m.update();o=bpy.data.objects.new(name,m);bpy.context.collection.objects.link(o);m.materials.append(mats[k]);newnames[name]=oid
  if k.startswith('spray'):
   uv=m.uv_layers.new(name='UVMap');coords=((0,0),(1,0),(1,1),(0,1))
   for p in m.polygons:
    assert len(p.loop_indices)==4
    for j,c in zip(p.loop_indices,coords):uv.data[j].uv=c
  else:
   for p in m.polygons:p.use_smooth=len(p.vertices)==4
bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get()
assert all((bpy.data.objects[n].data.name,len(bpy.data.objects[n].data.vertices),len(bpy.data.objects[n].data.polygons),tuple(k.name for k in bpy.data.objects[n].data.materials))==v for n,v in other.items())
for p,g,z in zip(route,r0,head):
 a=support(*p);assert bool(a)==bool(g)and(not a or(a[1]==g[1]and abs(a[0]-g[0])<.001))
 if g:assert same(z,cast((*p,a[0]+.04),(0,0,1),2.16))
for p,a in phys:assert same(a,cast((*p[:2],p[2]if len(p)>2 else 18),(0,0,-1),50))
for p,a in fence:assert same(a,cast(p,(0,0,-1),50))
for p,a in anchors:assert same(a,cast((p.x,p.y,p.z+.5),(0,0,-1),50))
for r,a in old912:assert same(a,cast(r['origin_m'],r['direction']))
for r,a in old692:assert same(a,cast(G['origin'],r['direction']))
# Geometric first-hit audit only: card opacity is not resolved by ray_cast;
# actual beauty proof is required before visual selection.
counts=collections.Counter();rows=[]
for r,a in raw:
 b=cast(Q['actual_camera_xyz_m'],r['direction']);target=which.get((a['object'],a['face']))if a else None;new=newnames.get(b['object'])if b else None
 if target:
  counts['target_old_proxy']+=1
  if new:counts['target_now_representative']+=1
  else:counts['target_reveals_existing_scene']+=1
 elif same(a,b):counts['unrelated_unchanged']+=1
 else:
  assert new,(r['pixel_xy'],a,b)
  z=np.array(b['xyz_m']);rr=sel[new];lo,hi=np.array(rr['original_crown_bounds_m']);assert (z>=lo-.002).all()and(z<=hi+.002).all(),(r['pixel_xy'],new,z)
  counts['new_bounded_crown_occlusion']+=1
 rows.append({'pixel_xy':r['pixel_xy'],'old_target':target,'new_target':new,'state':('target'if target else 'other')})
assert counts['target_old_proxy']==K['actual_current_target_visible_hits']
assert counts['target_now_representative']>=.70*counts['target_old_proxy'],counts
assert counts['new_bounded_crown_occlusion']<=.05*(809-counts['target_old_proxy']),counts
O={'camera':A.camera,'source_preflight_sha256':hashlib.sha256(P0.read_bytes()).hexdigest(),'source_prior_proxy_only':True,'actual_tree_count':len(sel),'actual_exact_removed_geometry':removed,'actual_other_mesh_bindings_exact':len(other),'actual_representative_models':models,'actual_total_card_count':sum(q['cards']for q in models),'actual_frozen_809_green_ray_counts':dict(counts),'actual_692_nonfoliage_controls':len(old692),'actual_912_foreground_controls':len(old912),'actual_417_route_and_head':len(route),'actual_154_basin':len(phys),'actual_74_fence':len(fence),'actual_2_eyes':len(anchors),'limits':'Representative original broadleaf geometry only for exact previously inferred OSM fallback proxies. Existing old world crown bounds/height and actual ground contacts retained, no municipal species/height or LiDAR crown claim. Alpha-transparent card coverage ray_cast is geometric diagnostic, not photometric accuracy. Actual visual pair required.'}
(F/f'scene_audit_{A.camera}_cp88.json').write_text(json.dumps(O,separators=(',',':'))+'\n');print(O,flush=True)
if A.render:S.render.filepath=str(F/f'{A.camera}_day_raw_cp88.png');bpy.ops.render.render(write_still=True)
