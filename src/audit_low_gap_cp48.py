"""Actual CP47 same-scene first-hit residual low-gap audit, no render.
Rebuild exact verified CP47 source walls before casting raw-pixel rays.
"""
import sys,runpy,pathlib,json,collections
from mathutils import Vector
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof'
# Existing exact source wall material, geometry, physical ray gates.
sys.argv=[sys.argv[0],'--','--camera','palace_glazing_center']
g=runpy.run_path(str(R/'src/render_upper_flank_walls_cp47.py'))
import bpy
S=bpy.context.scene;dg=bpy.context.evaluated_depsgraph_get()
q=json.load(open(R/'data/low_gap_pixels_cp48.json'));result={}
for key,source in q['cameras'].items():
 cam=bpy.data.objects['AUDIT '+key];frame=cam.data.view_frame(scene=S)
 xmin=min(p.x/-p.z for p in frame);xmax=max(p.x/-p.z for p in frame);ymin=min(p.y/-p.z for p in frame);ymax=max(p.y/-p.z for p in frame)
 origin=cam.matrix_world.translation;rot=cam.matrix_world.to_quaternion();rows=[]
 for r in source['records']:
  x,y=r['pixel_xy'];v=rot@Vector((xmin+(x+.5)/640*(xmax-xmin),ymax-(y+.5)/360*(ymax-ymin),-1));v.normalize()
  h,p,n,i,ob,M=S.ray_cast(dg,origin,v,distance=3000)
  a=None
  if h:
   ob=ob.original;face=ob.data.polygons[i];mat=ob.data.materials[face.material_index];a={'object':ob.name,'material':mat.name,'face':i,'depth_m':(p-origin).length,'hit_m':list(p),'normal':list(n),'vertices_m':[list(M@ob.data.vertices[j].co)for j in face.vertices]}
  rows.append({**r,'origin_m':list(origin),'direction':list(v),'actual_first':a})
 C=collections.Counter((r['label'],r['actual_first']['object']if r['actual_first']else'miss',r['actual_first']['material']if r['actual_first']else'-')for r in rows)
 result[key]={'records':rows,'counts':[{'roi':k[0],'object':k[1],'material':k[2],'count':v}for k,v in C.most_common()]}
 print(key,result[key]['counts'],flush=True)
(F/'low_gap_actual_identity_cp48.json').write_text(json.dumps({'source_scene':'CP42 saved with exact selected CP47 walls; same camera/exposure; prior CP47 physical gates executed first','cameras':result,'limits':'Actual first-hit identities; dark appearance can also result from shadow or sampling. No render and no new candidate geometry.'},indent=2)+'\n')
