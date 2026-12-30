"""Actual CP62 exact raw exterior first hits/illumination. No mutation or render."""
import sys,pathlib,runpy,json,gzip,math,collections
from mathutils import Vector,Euler
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof';D=R/'data'
sys.argv=[sys.argv[0],'--','--camera','distal_basin'];runpy.run_path(str(R/'src/render_distal_basin_crescent_cp62.py'))
import bpy,terrace_cp2 as T
S=bpy.context.scene;dg=bpy.context.evaluated_depsgraph_get();q=json.load(open(D/'distal_exterior_pixels_cp63.json'));B=json.load(open(F/'scene_audit_cp42.json'));sun=Vector(B['isolated_native_daylight']['source_sun']['scene_vector_toward_sun_east_north_up']).normalized()
frame=S.camera.data.view_frame(scene=S);xmin=min(p.x/-p.z for p in frame);xmax=max(p.x/-p.z for p in frame);ymin=min(p.y/-p.z for p in frame);ymax=max(p.y/-p.z for p in frame)
def cast(o,v,distance=3000):
 h,p,n,i,ob,M=S.ray_cast(dg,o,v,distance=distance)
 if not h:return None
 ob=ob.original;f=ob.data.polygons[i];mat=ob.data.materials[f.material_index];return {'object':ob.name,'material':mat.name,'face':i,'hit_m':list(p),'station_cross_m':list(T.station((p.x,p.y))),'normal':list(n),'depth_m':(p-o).length,'vertices_world_m':[list(M@ob.data.vertices[j].co)for j in f.vertices]}
result={}
for k,source in q['cameras'].items():
 A=json.load(open(F/f'scene_audit_{k}_candidate_cp62.json'));origin=Vector(A['actual_camera_xyz_m']);rot=Euler(A['actual_camera_rotation'],'XYZ').to_quaternion()
 if k=='distal_basin':assert (S.camera.location-origin).length<.001 and abs(rot.dot(S.camera.matrix_world.to_quaternion()))>.999999
 rows=[]
 for r in source['records']:
  x,y=r['pixel_xy'];v=rot@Vector((xmin+(x+.5)/640*(xmax-xmin),ymax-(y+.5)/360*(ymax-ymin),-1));v.normalize()
  a=cast(origin,v);extra=[]
  if a:
   p=Vector(a['hit_m']);N=Vector(a['normal']).normalized();o=p+Vector((0,0,.025))+N*.015
   extra=[cast(o,sun),cast(o,Vector((0,0,1))),cast(Vector((p.x,p.y,25)),Vector((0,0,-1)),distance=50)]
  rows.append({**r,'origin_m':list(origin),'direction':list(v),'actual_first':a,'sun_obstruction':extra[0]if a else None,'up_obstruction':extra[1]if a else None,'top_down_first':extra[2]if a else None})
 counts=collections.Counter((r['label'],r['actual_first']['object']if r['actual_first']else'miss',r['actual_first']['material']if r['actual_first']else'-',r['sun_obstruction']['object']if r['sun_obstruction']else'open')for r in rows)
 result[k]={'actual_camera_xyz_m':list(origin),'actual_camera_rotation':A['actual_camera_rotation'],'counts':[{'roi':t[0],'object':t[1],'material':t[2],'sun_obstructor':t[3],'count':n}for t,n in counts.most_common()],'records':rows}
 print(k,result[k]['counts'],flush=True)
with gzip.open(F/'distal_exterior_identity_cp63.json.gz','wt')as f:json.dump({'source_scene':'Exact CP62 source crescent reconstructed with all original physical gates; no edits or render','source_sun':list(sun),'cameras':result,'limits':'Geometric visibility rays not radiometric irradiance or Cycles transparency; threshold dark pixels not automatically holes.'},f,separators=(',',':'))
