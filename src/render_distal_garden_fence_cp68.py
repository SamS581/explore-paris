"""CP68 actual mapped low single-bar garden fence, supported posts only.
Physical existing CP67 lawn/terrain/basin/path unchanged. No unsupported span.
"""
import sys,pathlib,runpy,json,gzip,hashlib,math,argparse,collections,numpy as np
from mathutils import Vector
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof';P=argparse.ArgumentParser();P.add_argument('--render',action='store_true');P.add_argument('--camera',choices=('distal_basin','distal_basin_translate2m'),default='distal_basin');A=P.parse_args(sys.argv[sys.argv.index('--')+1:]if '--'in sys.argv else [])
sys.argv=[sys.argv[0],'--','--camera',A.camera];G=runpy.run_path(str(R/'src/render_corrected_lawn_cp67.py'))
import bpy
S=bpy.context.scene;dg=bpy.context.evaluated_depsgraph_get();J=json.load(open(D/'distal_garden_fence_cp68.json'));assert hashlib.sha256((D/J['municipal_source_file']).read_bytes()).hexdigest()==J['municipal_source_sha256']
name='IGN terrain, 25 m grid, ground datum at tower';posts={p['id']:p for p in J['qualified_posts']};links=J['qualified_mapped_links'];assert len(posts)==9 and len(links)==7
def cast(x,y,z=18):
 h,p,n,i,ob,M=S.ray_cast(dg,Vector((x,y,z)),Vector((0,0,-1)),distance=50)
 return {'object':ob.original.name,'z_m':float(p.z),'face':i}if h else None
def same(a,b):return bool(a)==bool(b)and(not a or a['object']==b['object']and abs(a['z_m']-b['z_m'])<.002)
# Record all physical pre-existing controls. No grade or path changes.
physical=[(p,cast(*p))for p,h in G['physical']];assert len(physical)==154
route=G['route'];support_names=G['support_names']
def support(x,y):
 a=[]
 for n in support_names:
  ob=bpy.data.objects.get(n)
  if ob:
   h,p,nn,i=ob.ray_cast(Vector((x,y,150)),Vector((0,0,-1)),distance=300)
   if h:a.append((float(p.z),n))
 return max(a)if a else None
before_route=[support(*q)for q in route];assert len(route)==417
anchors=[]
for pos,r,h in G['anchors']:
 a=cast(pos.x,pos.y,pos.z+.5);assert a and a['object']==r['support_object']and abs(a['z_m']-r['support_z_m'])<.002;anchors.append((pos,r,a))
# All actual frozen pre-existing material/geometry hits recorded before add.
K=json.load(gzip.open(F/'distal_exterior_identity_cp63.json.gz','rt'));oldrays=[]
for key,c in K['cameras'].items():
 for r in c['records']:
  h,p,n,i,ob,M=S.ray_cast(dg,Vector(r['origin_m']),Vector(r['direction']),distance=3000);assert h
  oldrays.append({'camera':key,'label':r['label'],'pixel_xy':r['pixel_xy'],'origin_m':r['origin_m'],'direction':r['direction'],'actual_pre_object':ob.original.name,'actual_pre_face':i,'actual_pre_xyz':list(p)})
assert len(oldrays)==912
existing={o.name:(len(o.data.vertices),len(o.data.polygons),tuple(k.name for k in o.data.materials),o.data.name)for o in S.objects if o.type=='MESH'}
# Verify actual support before building. Footprint ground around measured
# 0.1m-radius source circle must exist without old fence/obstacle.
base_actual={};foot=[]
for id,p in posts.items():
 x,y=p['xy_m'];z=p['ground_test']['actual_CP66_ground_z_m'];hit=cast(x,y,z+1.1);assert hit and hit['object']==name and abs(hit['z_m']-z)<.002,(id,hit,z);base_actual[id]=hit['z_m'];samples=[hit['z_m']]
 for j in range(8):
  t=j*math.tau/8;rad=.88*p['mapped_radius_m'];h=cast(x+rad*math.cos(t),y+rad*math.sin(t),z+1.1);assert h and h['object']==name,(id,j,h);samples.append(h['z_m'])
 assert max(samples)-min(samples)<.11,(id,samples)
 foot.append({'id':id,'xy_m':[x,y],'actual_center_z_m':hit['z_m'],'actual_footprint_9_ground_support':samples,'base_bottom_m':min(samples)-.035,'base_top_m':max(samples)+.012})
segment_pre=[]
for ln in links:
 for t in ln['segment_ground_probes']:
  x,y=t['xy_m'];z=t['actual_CP66_ground_z_m'];h=cast(x,y,t['rail_center_z_m']+.20)
  assert h and h['object']==name and abs(h['z_m']-z)<.002,(ln['id'],h,t)
  segment_pre.append({'source_line_id':ln['id'],'xy_m':[x,y],'ground_z_m':h['z_m'],'rail_center_z_m':t['rail_center_z_m'],'pre_actual_clearance_m':t['rail_center_z_m']-h['z_m']})
# Generic physically based painted metal; documentary dark coating (no
# reflectance measurement). No texture from copyrighted images.
mat=bpy.data.materials.new('CP68 dark painted garden metal, generic physical analogue');mat.use_nodes=True;bs=mat.node_tree.nodes.get('Principled BSDF');bs.inputs['Base Color'].default_value=(.025,.032,.027,1);bs.inputs['Roughness'].default_value=.48;bs.inputs['Metallic'].default_value=.12
class Batch:
 def __init__(self,n):self.name=n;self.v=[];self.f=[]
 def tube(self,a,b,r,n=12,extra=0.):
  a=Vector(a);b=Vector(b);d=b-a;assert d.length>.002;d.normalize();a-=d*extra;b+=d*extra;u=d.cross(Vector((0,0,1)))
  if u.length<.001:u=d.cross(Vector((1,0,0)))
  u.normalize();v=d.cross(u).normalized();off=len(self.v);self.v += [tuple(p+r*(math.cos(i*math.tau/n)*u+math.sin(i*math.tau/n)*v))for p in(a,b)for i in range(n)];self.f.extend([tuple(off+i for i in reversed(range(n))),tuple(off+n+i for i in range(n))]);self.f.extend((off+i,off+(i+1)%n,off+n+(i+1)%n,off+n+i)for i in range(n))
 def build(self):
  m=bpy.data.meshes.new(self.name);m.from_pydata(self.v,[],self.f);m.update();o=bpy.data.objects.new(self.name,m);bpy.context.collection.objects.link(o);m.materials.append(mat)
  for p in m.polygons:p.use_smooth=len(p.vertices)==4
  return o
stem=Batch('cp68_low_garden_fence_posts');bases=Batch('cp68_low_garden_post_footings');rail=Batch('cp68_low_garden_single_bar')
fp={f['id']:f for f in foot}
for id,p in posts.items():
 f=fp[id];x,y=p['xy_m'];z=base_actual[id];bases.tube((x,y,f['base_bottom_m']),(x,y,f['base_top_m']),p['mapped_radius_m'],16);stem.tube((x,y,z-.025),(x,y,z+J['candidate_post_top_height_m']),J['candidate_post_diameter_m']/2,12)
for ln in links:
 xy=ln['path_xy_m'];z=ln['path_z_center_m']
 for p,q,h,k in zip(xy,xy[1:],z,z[1:]):rail.tube((*p,h),(*q,k),J['candidate_single_rail_diameter_m']/2,10,extra=.006)
new=[bases.build(),stem.build(),rail.build()];allowed={ob.name for ob in new};bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get()
# Actual vertical bar and post alignment at all planned probes.
posthits=[]
for id,p in posts.items():
 x,y=p['xy_m'];z=base_actual[id];h=cast(x,y,z+1.1);assert h and h['object']in allowed and abs(h['z_m']-(z+.42))<.035,(id,h,z);posthits.append({'id':id,'actual_top':h,'actual_ground_z_m':z})
railhits=[]
for r in segment_pre:
 h=cast(*r['xy_m'],r['rail_center_z_m']+.10);assert h and h['object']in allowed and abs(h['z_m']-r['rail_center_z_m']-.0225)<.032,(r,h);railhits.append({**r,'actual_new_top':h})
assert len(posthits)==9 and len(railhits)==sum(len(k['segment_ground_probes'])for k in links)
assert all(same(h,cast(*p))for p,h in physical)
afterroute=[support(*q)for q in route];assert all(bool(a)==bool(b)and(not a or a[1]==b[1]and abs(a[0]-b[0])<.001)for a,b in zip(before_route,afterroute))
for pos,r,h in anchors:
 assert same(h,cast(pos.x,pos.y,pos.z+.5))
 for z in(.25,.85,1.4):
  for j in range(8):
   t=j*math.tau/8;ok,*rest=S.ray_cast(dg,Vector((pos.x,pos.y,r['support_z_m']+z)),Vector((math.cos(t),math.sin(t),0)),distance=.24);assert not ok
assert all(existing[o.name]==(len(o.data.vertices),len(o.data.polygons),tuple(k.name for k in o.data.materials),o.data.name)for o in S.objects if o.type=='MESH'and o.name not in allowed)
# New physical occlusion is permitted where true mapped fence crosses view.
# Every surviving old hit remains exactly the same object/face/position.
rays=[];cnt=collections.Counter()
for r in oldrays:
 h,p,n,i,ob,M=S.ray_cast(dg,Vector(r['origin_m']),Vector(r['direction']),distance=3000);assert h
 if ob.original.name in allowed:
  assert (p-Vector(r['origin_m'])).length<(Vector(r['actual_pre_xyz'])-Vector(r['origin_m'])).length+.001
  status='mapped_new_fence_occlusion'
 else:
  assert ob.original.name==r['actual_pre_object']and i==r['actual_pre_face']and(p-Vector(r['actual_pre_xyz'])).length<.002
  status='unchanged'
 cnt[(r['camera'],r['label'],status)]+=1;rays.append({'camera':r['camera'],'pixel_xy':r['pixel_xy'],'label':r['label'],'status':status,'actual_object':ob.original.name,'actual_xyz':list(p)})
O={'actual_camera':A.camera,'actual_source_post_count':len(posts),'actual_source_line_count':len(links),'actual_footprint_ground_contact_rays':sum(len(f['actual_footprint_9_ground_support'])for f in foot),'actual_footings':foot,'actual_post_top_rays':posthits,'actual_bar_ground_clearance_and_top_rays':railhits,'actual_old_154_basin_crest_controls_unchanged':len(physical),'actual_old_417_route_unchanged':len(route),'actual_2_camera_clearance_unchanged':len(anchors),'actual_all_prior_mesh_bindings_counts_unchanged':len(existing),'actual_new_meshes':[{'name':x.name,'vertices':len(x.data.vertices),'faces':len(x.data.polygons)}for x in new],'actual_912_old_rays_rechecked':len(rays),'actual_ray_counts':[{'key':list(k),'count':v}for k,v in cnt.most_common()],'actual_ray_records':rays,'limits':J['limits']}
(F/f'scene_audit_{A.camera}_cp68.json').write_text(json.dumps(O,indent=2)+'\n');print({k:v for k,v in O.items()if k not in('actual_footings','actual_post_top_rays','actual_bar_ground_clearance_and_top_rays','actual_ray_records')},flush=True)
if A.render:S.render.filepath=str(F/f'{A.camera}_day_raw_cp68.png');bpy.ops.render.render(write_still=True)
