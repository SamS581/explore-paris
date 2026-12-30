"""Read-only CP68 exact ray audit for CP69 source north asphalt scope.
Both frozen eye-height camera positions; no render, no scene edit.
"""
import sys,pathlib,runpy,json,gzip,collections,math,numpy as np
from mathutils import Vector,Euler
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof';D=R/'data'
sys.argv=[sys.argv[0],'--','--camera','distal_basin'];G=runpy.run_path(str(R/'src/render_distal_garden_fence_cp68.py'))
import bpy,terrace_cp2 as T
S=bpy.context.scene;dg=bpy.context.evaluated_depsgraph_get();J=json.load(open(D/'distal_north_road_source_cp69.json'));ring=np.asarray(J['source_north_road_roi_sc_m'])
# Deterministic winding test; no shapely dependency in Blender.
def inside(x,y):
 a=ring[:-1];b=ring[1:];k=(a[:,1]>y)!=(b[:,1]>y);aa=a[k];bb=b[k]
 return bool(np.sum(x<(bb[:,0]-aa[:,0])*(y-aa[:,1])/(bb[:,1]-aa[:,1])+aa[:,0])%2)
frame=S.camera.data.view_frame(scene=S);xmin=min(p.x/-p.z for p in frame);xmax=max(p.x/-p.z for p in frame);ymin=min(p.y/-p.z for p in frame);ymax=max(p.y/-p.z for p in frame)
O={}
for camera in ('distal_basin','distal_basin_translate2m'):
 a=json.load(open(F/f'scene_audit_{camera}_candidate_cp62.json'));pos=Vector(a['actual_camera_xyz_m']);q=Euler(a['actual_camera_rotation'],'XYZ').to_quaternion();rows=[]
 if camera=='distal_basin':assert (pos-S.camera.location).length<.001 and abs(q.dot(S.camera.matrix_world.to_quaternion()))>.999999
 for x,y in J['fixed_new_actual_pixel_audit_grid_xy']:
  direction=(q@Vector((xmin+(x+.5)/640*(xmax-xmin),ymax-(y+.5)/360*(ymax-ymin),-1))).normalized()
  h,p,n,i,ob,M=S.ray_cast(dg,pos,direction,distance=3000);r={'pixel_xy':[x,y],'origin_m':list(pos),'direction':list(direction)}
  if h:
   ob=ob.original;f=ob.data.polygons[i];mat=ob.data.materials[f.material_index];sc=T.station(p[:2]);r.update({'object':ob.name,'material_name':mat.name,'face':i,'hit_m':list(p),'station_cross_m':list(sc),'normal':list(n),'view_front':float(n.dot(-direction))>0,'source_north_road':inside(*sc)})
  else:r['object']=None
  rows.append(r)
 cnt=collections.Counter((r['object'],r.get('material_name'),r.get('source_north_road'),r.get('view_front'))for r in rows)
 O[camera]={'count':len(rows),'pixels':rows,'counts':[{'key':list(k),'count':n}for k,n in cnt.most_common()]}
 print(camera,O[camera]['counts'],flush=True)
with gzip.open(F/'distal_road_identity_cp69.json.gz','wt')as f:json.dump({'baseline_cp68':J['baseline_cp68'],'source_predeclared_region_sha256':__import__('hashlib').sha256((D/'distal_north_road_source_cp69.json').read_bytes()).hexdigest(),'cameras':O,'limits':'Actual source region classification and geometric first hits only, not render/visual improvement. All original CP68 tests repeated before audit. No edits.'},f,separators=(',',':'))
