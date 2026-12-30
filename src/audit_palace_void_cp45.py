"""Actual saved CP42 source scene object/triangle audit of dark terrace gaps.
No renderer or modifications; first-hit identity not path-traced causality.
Run only approved cache-only Blender slot."""
import bpy,math,json,pathlib,collections
from mathutils import Vector
R=pathlib.Path(__file__).resolve().parents[1];P=R/'proof';S=bpy.context.scene;D=R/'data'
Q=json.load(open(D/'palace_void_pixels_cp45.json'));cam=bpy.data.objects['AUDIT '+Q['camera']];dg=bpy.context.evaluated_depsgraph_get()
assert S.render.resolution_x==640 and S.render.resolution_y==360 and cam.data.type=='PERSP'
frame=cam.data.view_frame(scene=S);xmin=min(q.x/(-q.z)for q in frame);xmax=max(q.x/(-q.z)for q in frame);ymin=min(q.y/(-q.z)for q in frame);ymax=max(q.y/(-q.z)for q in frame)
o=cam.matrix_world.translation;rotation=cam.matrix_world.to_quaternion()
audit=json.load(open(P/'scene_audit_cp42.json'));sourcecam=next(r for r in audit['camera_checks']if r['name']==Q['camera']);assert (o-Vector(sourcecam['position_m'])).length<1e-5
terrain=bpy.data.objects['IGN terrain, 25 m grid, ground datum at tower'];start=len(terrain.data.polygons)-audit['measured_patch']['source_mesh_triangles']
def one(r):
 h,p,n,i,obj,M=S.ray_cast(dg,o,r,distance=3000)
 if not h:return None
 z=obj.original if obj.is_evaluated else obj;mesh=z.data;f=mesh.polygons[i];verts=[list(M@mesh.vertices[j].co)for j in f.vertices];mat=mesh.materials[f.material_index]
 return {'object':z.name,'material':mat.name,'face':i,'hit_m':list(p),'normal':list(n),'depth_m':(p-o).length,'vertices_m':verts,'source_class':'source terrain/adaptive' if z.name==terrain.name and i>=start else 'prior coarse terrain'if z.name==terrain.name else 'modeled object'}
rows=[]
for p in Q['records']:
 x,y=p['pixel_xy'];r=rotation@Vector((xmin+(x+.5)/640*(xmax-xmin),ymax-(y+.5)/360*(ymax-ymin),-1));r.normalize()
 rows.append({**p,'actual_first':one(r)})
count=collections.Counter((q['label'],q['actual_first']['object']if q['actual_first']else 'miss',q['actual_first']['material']if q['actual_first']else '-')for q in rows)
out={'actual_scene':'CP42 saved exact scene, wider walking source view','camera':sourcecam,'actual_raw_roi_count':len(rows),'counts':[{'roi':x[0],'object':x[1],'material':x[2],'count':v}for x,v in count.most_common()],'records':rows,'limits':'Actual first intersection identities of dark raw pixels, not material or path tracing causal contribution. No scene change or render.'}
(P/'palace_void_actual_identity_cp45.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out['counts'],indent=2))
