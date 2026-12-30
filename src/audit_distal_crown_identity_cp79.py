"""CP79 actual selected CP71 foliage identity audit (no beauty rendering).
Frozen real raw green pixels; actual ray hit and connected component bounds,
not source ID proof until mutual geometric association.
"""
import sys,pathlib,runpy,hashlib,json,gzip,collections
from mathutils import Vector
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof';D=R/'data';Q=json.load(open(D/'distal_visible_crown_sample_cp79.json'));assert hashlib.sha256((F/'distal_basin_day_raw_cp71.png').read_bytes()).hexdigest()==Q['raw_sha256']
sys.argv=[sys.argv[0],'--','--camera','distal_basin'];G=runpy.run_path(str(R/'src/render_distal_sidewalk_cp71.py'))
import bpy
S=bpy.context.scene;bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get();cam=S.camera
assert S.render.resolution_x==640 and S.render.resolution_y==360
frame=cam.data.view_frame(scene=S);xmin=min(q.x/-q.z for q in frame);xmax=max(q.x/-q.z for q in frame);ymin=min(q.y/-q.z for q in frame);ymax=max(q.y/-q.z for q in frame);o=cam.matrix_world.translation;rot=cam.matrix_world.to_quaternion()
cache={};adj={}
def component(ob,face):
 name=ob.name;mesh=ob.data;p=mesh.polygons[face];start=p.vertices[0];key=(name,start)
 if key in cache:return cache[key]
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
 V=[ob.matrix_world@mesh.vertices[i].co for i in done];lo=[min(p[j]for p in V)for j in range(3)];hi=[max(p[j]for p in V)for j in range(3)]
 q={'vertex_count':len(done),'component_bounds_m':[lo,hi],'component_center_m':[(a+b)/2 for a,b in zip(lo,hi)],'component_extent_m':[b-a for a,b in zip(lo,hi)]}
 for i in done:cache[(name,i)]=q
 return q
rows=[];counts=collections.Counter()
for r in Q['records']:
 x,y=r['pixel_xy'];d=(rot@Vector((xmin+(x+.5)/640*(xmax-xmin),ymax-(y+.5)/360*(ymax-ymin),-1))).normalized();h,p,n,i,obj,M=S.ray_cast(dg,o,d,distance=3000);hit=None
 if h:
  ob=obj.original;f=ob.data.polygons[i];mat=ob.data.materials[f.material_index];hit={'object':ob.name,'face':int(i),'material':mat.name,'hit_m':list(p),'distance_m':(p-o).length,'normal':list(n)}
  if ob.name.startswith(('leaf','detail_leaf','plane_spray','trunk','plane_bark','mapped_yew','cp34')):hit['connected_component']=component(ob,i)
 counts[(r['region'],hit['object']if hit else'miss')]+=1;rows.append({**r,'direction':list(d),'first':hit})
assert len(rows)==Q['sample_count']==809
O={'source_actual_CP71_raw_sha256':Q['raw_sha256'],'actual_camera_xyz_m':list(o),'actual_camera_rotation':list(cam.rotation_euler),'sample_count':len(rows),'actual_counts':[{'key':list(k),'count':v}for k,v in counts.most_common()],'records':rows,'limits':'Actual selected CP71 first hits and old connected components. Green pixel mask only preselection. No source tree identity until mutual source association; no geometry/render.'}
(F/'distal_crown_identity_cp79.json.gz').write_bytes(gzip.compress(json.dumps(O,separators=(',',':')).encode(),mtime=0));print(O['actual_counts'],flush=True)
