"""Actual CP32 first-hit source-object audit of blocky close tree regions.
No rendering or scene changes. Exact connected component geometry for a hit
on original leaf/branch batches assists association; not a source ID proof."""
import bpy,math,pathlib,json,collections
from mathutils import Vector
R=pathlib.Path(__file__).resolve().parents[1];P=R/'proof';S=bpy.context.scene;dg=bpy.context.evaluated_depsgraph_get()
assert S.render.resolution_x==640 and S.render.resolution_y==360
component_cache={};adj={}
def component(obj,face):
 name=obj.name;mesh=obj.data;p=mesh.polygons[face];start=p.vertices[0];key=(name,start)
 if key in component_cache:return component_cache[key]
 if name not in adj:
  A=collections.defaultdict(list)
  for e in mesh.edges:
   a,b=e.vertices;A[a].append(b);A[b].append(a)
  adj[name]=A
 A=adj[name];todo=[start];done={start}
 while todo:
  i=todo.pop()
  for j in A[i]:
   if j not in done:done.add(j);todo.append(j)
 if len(done)>10000:return {'vertex_count':len(done),'component_bounds_m':None}
 V=[obj.matrix_world@mesh.vertices[i].co for i in done];lo=[min(p[j]for p in V)for j in range(3)];hi=[max(p[j]for p in V)for j in range(3)]
 q={'vertex_count':len(done),'component_bounds_m':[lo,hi],'component_center_m':[(a+b)/2 for a,b in zip(lo,hi)],'component_extent_m':[b-a for a,b in zip(lo,hi)]}
 for i in done:component_cache[(name,i)]=q
 return q
def view(name,boxes):
 cam=bpy.data.objects['AUDIT '+name];frame=cam.data.view_frame(scene=S);xmin=min(q.x/(-q.z)for q in frame);xmax=max(q.x/(-q.z)for q in frame);ymin=min(q.y/(-q.z)for q in frame);ymax=max(q.y/(-q.z)for q in frame);o=cam.matrix_world.translation;rotation=cam.matrix_world.to_quaternion()
 records=[]
 for label,(x0,y0,x1,y1) in boxes:
  for y in range(y0,y1,9):
   for x in range(x0,x1,9):
    v=rotation@Vector((xmin+(x+.5)/640*(xmax-xmin),ymax-(y+.5)/360*(ymax-ymin),-1));v.normalize()
    h,loc,normal,face,obj,M=S.ray_cast(dg,o,v,distance=3000)
    hit=None
    if h:
     obj=obj.original if obj.is_evaluated else obj;p=obj.data.polygons[face];mat=obj.data.materials[p.material_index]
     hit={'object':obj.name,'material':mat.name,'face':face,'hit_m':list(loc),'depth_m':(loc-o).length}
     if obj.name.startswith(('leaf','detail_leaf','plane_spray','trunk','plane_bark','mapped_yew')):hit['connected_component']=component(obj,face)
    records.append({'source_view':name,'region':label,'pixel_xy':[x,y],'first':hit})
 return records
records=view('trocadero',[('near_left', (0,268,145,332)),('near_right',(487,268,640,332))])+view('lower_a_translate2m',[('near_left',(0,177,145,263)),('near_right',(487,177,640,263))])
counts=collections.Counter((q['source_view'],q['region'],q['first']['object']if q['first']else 'miss')for q in records)
j={'scene':'actual saved CP32','sample_count':len(records),'category_counts':[{'view':v,'region':r,'object':o,'count':n}for (v,r,o),n in counts.most_common()],'records':records,'limits':'Actual camera pixel-center first intersections (alpha-leaf cards may be translucent in final path traced image). Connected islands of aggregated leaf geometry identify actual blobs/card extents, not directly surveyed individual identity. No rendering.'}
(P/'near_crown_identity_cp33.json').write_text(json.dumps(j,indent=2)+'\n');print(json.dumps(j['category_counts'][:20],indent=2));print('PASS ',len(records))
