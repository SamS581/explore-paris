"""Read-only exact actual CP74 far-exit seam first hit, source parent,
shading/normal, direct sun/up obstruction. No geometry edit/render.
"""
import sys,pathlib,runpy,json,gzip,hashlib,collections
from mathutils import Vector
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof';D=R/'data'
sys.argv=[sys.argv[0],'--','--camera','distal_basin'];G=runpy.run_path(str(R/'src/render_outer_crosswalk_cp74.py'))
import bpy,terrace_cp2 as T
S=bpy.context.scene;bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get();Q=json.load(gzip.open(D/'crosswalk_exit_offline_cp76.json.gz','rt'));B=json.load(open(F/'scene_audit_cp42.json'));sun=Vector(B['isolated_native_daylight']['source_sun']['scene_vector_toward_sun_east_north_up']).normalized()
assert hashlib.sha256((F/'distal_basin_crosswalk_day_raw_cp74.png').read_bytes()).hexdigest()==Q['source_candidate_raw_sha256']
assert (S.camera.location-Vector(Q['records'][0]['origin_m'])).length<.001
frame=S.camera.data.view_frame(scene=S);xmin=min(p.x/-p.z for p in frame);xmax=max(p.x/-p.z for p in frame);ymin=min(p.y/-p.z for p in frame);ymax=max(p.y/-p.z for p in frame);rot=S.camera.matrix_world.to_quaternion()
def cast(origin,direction,distance=3000):
 h,p,n,i,ob,M=S.ray_cast(dg,Vector(origin),Vector(direction),distance=distance)
 if not h:return None
 ob=ob.original;f=ob.data.polygons[i];mat=ob.data.materials[f.material_index];parent=int(G['MAP'][i])if ob.name.startswith('IGN terrain')else int(G['proxy_maps'][ob.name][i])if ob.name in G['proxy_maps']else int(i)
 return {'object':ob.name,'face':int(i),'prior_cp73_face_id':parent,'material':mat.name,'xyz_m':list(p),'station_cross_m':list(T.station(p[:2])),'normal':list(n),'front_facing':n.dot(-Vector(direction))>0,'distance_m':(p-Vector(origin)).length,'vertices_xyz_m':[list(M@ob.data.vertices[j].co)for j in f.vertices]}
rows=[];cnt=collections.Counter()
for r in Q['records']:
 x,y=r['pixel_xy'];v=(rot@Vector((xmin+(x+.5)/640*(xmax-xmin),ymax-(y+.5)/360*(ymax-ymin),-1))).normalized();assert (v-Vector(r['direction'])).length<.00002
 a=cast(S.camera.location,v);extra=[]
 if a:
  p=Vector(a['xyz_m']);n=Vector(a['normal']).normalized();o=p+n*.015+Vector((0,0,.015));extra=[cast(o,sun),cast(o,Vector((0,0,1))),cast((p.x,p.y,12),(0,0,-1),distance=20)]
 rows.append({**r,'actual_first':a,'actual_sun_obstruction':extra[0]if a else None,'actual_up_obstruction':extra[1]if a else None,'actual_top_down':extra[2]if a else None})
 cnt[(r['label'],a['object']if a else'miss',a['prior_cp73_face_id']if a else -1,a['material']if a else '-',(extra[0]['object']if extra and extra[0]else'open'))]+=1
O={'source_candidate_raw_sha256':Q['source_candidate_raw_sha256'],'actual_camera_xyz_m':list(S.camera.location),'actual_source_sun_direction':list(sun),'actual_counts':[{'key':list(k),'count':v}for k,v in cnt.most_common()],'actual_records':rows,'limits':'Actual CP74 exact source reconstruction and frozen raw new dark/bright pixels. Geometric visibility and material identity, not radiometric illumination; source physical curb shadow may be correct, never hide without source evidence. No geometry edit/render.'}
(F/'crosswalk_exit_actual_identity_cp76.json.gz').write_bytes(gzip.compress(json.dumps(O,separators=(',',':')).encode(),mtime=0));print(O['actual_counts'],flush=True)
