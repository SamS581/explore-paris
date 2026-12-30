"""CP82 actual selected CP80 near basin/pale surface source identity audit.
Frozen raw pixels. No new geometry, material, or beauty render.
"""
import sys,pathlib,runpy,json,gzip,hashlib,collections,math
from mathutils import Vector
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof';D=R/'data'
Q=json.load(open(D/'distal_basin_surface_sample_cp82.json'));assert hashlib.sha256((F/'distal_basin_day_raw_cp80.png').read_bytes()).hexdigest()==Q['raw_sha256']
sys.argv=[sys.argv[0],'--','--camera','distal_basin'];G=runpy.run_path(str(R/'src/render_top8_source_trees_cp80.py'))
import bpy,terrace_cp2 as T
S=bpy.context.scene;bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get();cam=S.camera
assert S.render.resolution_x==640 and S.render.resolution_y==360
source=json.load(open(D/'distal_basin_fit_cp62.json'));B=json.load(open(F/'scene_audit_cp42.json'));sun=Vector(B['isolated_native_daylight']['source_sun']['scene_vector_toward_sun_east_north_up']).normalized()
frame=cam.data.view_frame(scene=S);xmin=min(q.x/-q.z for q in frame);xmax=max(q.x/-q.z for q in frame);ymin=min(q.y/-q.z for q in frame);ymax=max(q.y/-q.z for q in frame);o=cam.matrix_world.translation;rot=cam.matrix_world.to_quaternion()
def cast(origin,direction,distance=3000):
 d=Vector(direction);h,p,n,i,obj,M=S.ray_cast(dg,Vector(origin),d,distance=distance)
 if not h:return None
 ob=obj.original;f=ob.data.polygons[i];mat=ob.data.materials[f.material_index];sc=T.station(p[:2]);return {'object':ob.name,'face':int(i),'material':mat.name,'xyz_m':list(p),'station_cross_m':list(sc),'radial_m_from_distal_basin_center':math.hypot(sc[0]-source['center_sc_m'][0],sc[1]-source['center_sc_m'][1]),'normal':list(n),'front_facing':n.dot(-d)>0,'distance_m':(p-Vector(origin)).length,'vertices_xyz_m':[list(M@ob.data.vertices[j].co)for j in f.vertices],'material_pbr_scale_m':mat.get('pbr_scale_m'),'mesh_uv_names':[l.name for l in ob.data.uv_layers]}
rows=[];count=collections.Counter()
for r in Q['records']:
 x,y=r['pixel_xy'];d=(rot@Vector((xmin+(x+.5)/640*(xmax-xmin),ymax-(y+.5)/360*(ymax-ymin),-1))).normalized();a=cast(o,d);extra=[]
 if a:
  p=Vector(a['xyz_m']);n=Vector(a['normal']).normalized();s=p+n*.015+Vector((0,0,.015));extra=[cast(s,sun),cast(s,(0,0,1)),cast((p.x,p.y,25),(0,0,-1),50)]
 rows.append({**r,'direction':list(d),'actual_first':a,'actual_sun_obstruction':extra[0]if a else None,'actual_up_obstruction':extra[1]if a else None,'actual_top_down':extra[2]if a else None});count[(r['region'],a['object']if a else'miss',a['material']if a else'-',a['front_facing']if a else None,extra[0]['object']if extra and extra[0]else'open')]+=1
assert len(rows)==Q['sample_count']==692
O={'source_actual_raw_sha256':Q['raw_sha256'],'actual_camera_xyz_m':list(o),'actual_camera_rotation':list(cam.rotation_euler),'actual_source_sun_direction':list(sun),'actual_sample_count':len(rows),'actual_counts':[{'key':list(k),'count':v}for k,v in count.most_common()],'records':rows,'limits':'Actual CP80 nearfield identity, plan radial relation, geometric normal and sun/up/top-down occlusion. No new scene/material/beauty. Raw color masks only used for source-target preselection; no photometric error claim. Distinguish measured source basin geometry versus generic materials and inferred old terrain.'}
(F/'distal_basin_surface_identity_cp82.json.gz').write_bytes(gzip.compress(json.dumps(O,separators=(',',':')).encode(),mtime=0));print(O['actual_counts'],flush=True)
