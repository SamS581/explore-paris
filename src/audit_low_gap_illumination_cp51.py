"""CP51 actual source-normal/light obstruction audit of frozen CP48 hit points.
Rebuild exact verified CP47 from saved CP42. No render or material/geometry edit.
Sun vector from original source sky; geometric visibility proxies, not radiance.
"""
import sys,pathlib,json,gzip,runpy,math,collections
from mathutils import Vector
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof';D=R/'data'
sys.argv=[sys.argv[0],'--','--camera','palace_glazing_center'];runpy.run_path(str(R/'src/render_upper_flank_walls_cp47.py'))
import bpy
S=bpy.context.scene;dg=bpy.context.evaluated_depsgraph_get();J=json.load(gzip.open(F/'low_gap_actual_identity_cp48.json.gz','rt'));B=json.load(open(F/'scene_audit_cp42.json'))
sun=Vector(B['isolated_native_daylight']['source_sun']['scene_vector_toward_sun_east_north_up']).normalized();assert sun.z>.5
directions=[]
for el,az in [(45,list(range(0,360,45))),(20,[0,90,180,270]),(70,[0,90,180,270])]:
 for a in az:
  ee=math.radians(el);aa=math.radians(a);directions.append((el,a,Vector((math.cos(ee)*math.cos(aa),math.cos(ee)*math.sin(aa),math.sin(ee)))))
def cast(o,d,maxd=3000):
 h,p,n,i,ob,M=S.ray_cast(dg,o,d,distance=maxd)
 if not h:return None
 return {'object':ob.original.name,'face':i,'point':list(p),'distance_m':(p-o).length,'normal':list(n)}
def normal_at(a):
 ob=bpy.data.objects[a['object']];f=ob.data.polygons[a['face']];return ob.matrix_world.to_3x3()@f.normal
out={}
for camera,cam in J['cameras'].items():
 G=collections.defaultdict(list)
 for r in cam['records']:
  a=r['actual_first']
  if a:G[(r['label'],a['material'])].append(r)
 rows=[]
 for k,recs in G.items():
  # Every stratum retained, capped 35 points each, deterministic order.
  step=max(1,math.ceil(len(recs)/35))
  for r in recs[::step]:
   a=r['actual_first'];p=Vector(a['hit_m']);N=normal_at(a).normalized()
   # Offset along geometric normal toward open upper side; source terrain
   # actual primary normals recorded separately; no assumption of shading normal.
   n=Vector(a['normal']).normalized();o=p+Vector((0,0,.025))+n*.015
   s=cast(o,sun);up=cast(o,Vector((0,0,1)))
   top=cast(Vector((p.x,p.y,p.z+100)),Vector((0,0,-1)),200)
   sky=[{'elevation_deg':e,'azimuth_from_east_deg':a0,'obstruction':cast(o,d)}for e,a0,d in directions]
   rows.append({'label':r['label'],'control':r['control'],'pixel_xy':r['pixel_xy'],'first':a,'mesh_polygon_normal':list(N),'sun_incidence_cosine':float(N.dot(sun)),'actual_sun_obstruction':s,'actual_up_obstruction':up,'actual_top_down':top,'actual_sky_samples':sky,'open_sky_count':sum(q['obstruction']is None for q in sky),'origin_offset_m':list(o-p)})
 out[camera]=rows
summary=[]
G=collections.defaultdict(list)
for camera,rows in out.items():
 for r in rows:G[(camera,r['label'],r['first']['material'])].append(r)
for k,g in G.items():
 s=collections.Counter(r['actual_sun_obstruction']['object']if r['actual_sun_obstruction']else'open'for r in g);u=collections.Counter(r['actual_up_obstruction']['object']if r['actual_up_obstruction']else'open'for r in g)
 summary.append({'camera':k[0],'roi':k[1],'material':k[2],'sample_count':len(g),'sun_obstructors':dict(s),'up_obstructors':dict(u),'open_sky_mean_of_16':sum(r['open_sky_count']for r in g)/len(g),'mesh_normal_z_mean':sum(r['mesh_polygon_normal'][2]for r in g)/len(g),'top_down_delta_median':sorted((r['actual_top_down']['point'][2]-r['first']['hit_m'][2])for r in g if r['actual_top_down'])[len(g)//2] if all(r['actual_top_down']for r in g)else None})
O={'actual_scene':'Exact CP47 source walls; CP49 and CP50 rejected materials excluded','sun_direction_scene':list(sun),'probe_directions':[[e,a,list(d)]for e,a,d in directions],'sample_count':sum(len(v)for v in out.values()),'summary':summary,'records':out,'limits':'Geometric visibility proxy for exact actual raw first-hit points, not radiometric irradiance or Cycles transparency/shader treatment. Transparent foliage cards may occlude geometric rays despite material alpha. No lighting or geometry edits.'}
(F/'low_gap_illumination_cp51.json').write_text(json.dumps(O,indent=2)+'\n');print(json.dumps(summary,indent=2),flush=True)
