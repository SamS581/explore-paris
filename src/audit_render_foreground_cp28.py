"""Actual CP25 saved-scene ray/object identity audit; no render or edits.
Run blender -b proof/paris_pilot_static_cp25.blend -t 1 -P this script.
Perspective pixel center rays match the frozen raw 640x360 27mm camera.
First opaque/intersection identity; water transmission second hit diagnostic
is not a path-traced material contribution or causal visual error metric."""
import bpy,math,json,pathlib,collections
from mathutils import Vector
R=pathlib.Path(__file__).resolve().parents[1];P=R/'proof';S=bpy.context.scene
cam=bpy.data.objects['AUDIT lower_a_translate2m'];dg=bpy.context.evaluated_depsgraph_get()
assert S.render.resolution_x==640 and S.render.resolution_y==360 and cam.data.type=='PERSP'
# Camera local corners follow Blender's actual sensor-fit / aspect settings.
frame=cam.data.view_frame(scene=S);xmin=min(q.x/(-q.z)for q in frame);xmax=max(q.x/(-q.z)for q in frame);ymin=min(q.y/(-q.z)for q in frame);ymax=max(q.y/(-q.z)for q in frame)
o=cam.matrix_world.translation;rotation=cam.matrix_world.to_quaternion()
baseline=json.load(open(P/'scene_audit_cp25.json'));assert abs(cam.location.z-baseline['camera_checks'][-1]['position_m'][2])<.001
terrain=bpy.data.objects['IGN terrain, 25 m grid, ground datum at tower'];source_start=len(terrain.data.polygons)-baseline['measured_patch']['source_mesh_triangles'];assert source_start>0
def one(orig,r):
 h,loc,normal,face,obj,M=S.ray_cast(dg,orig,r,distance=3000)
 if not h:return None
 obj0=obj.original if obj.is_evaluated else obj
 mesh=obj0.data;poly=mesh.polygons[face]
 v=[M@mesh.vertices[i].co for i in poly.vertices]
 mat=mesh.materials[poly.material_index] if len(mesh.materials)>poly.material_index else None
 return {'object':obj0.name,'material':mat.name if mat else None,'face':face,'source_geometry_class':('source-derived measured terrain/adaptive gap mesh' if face>=source_start else 'prior coarse/interpolated terrain') if obj0.name==terrain.name else 'other modeled object','hit_m':list(loc),'depth_m':(loc-o).length,'normal':list(normal),'geometric_face_normal':list(M.to_3x3()@poly.normal),'face_slope_deg':math.degrees(math.atan2((normal.x**2+normal.y**2)**.5,abs(normal.z))),'smooth':poly.use_smooth,'vertices_m':[list(p)for p in v],'maximum_edge_m':max((a-b).length for a,b in zip(v,v[1:]+v[:1])),'face_area_m2':poly.area}
records=[]
# Prespecified regular-grid foreground and middle band, plus specific locations
# of the dark pyramid/faceted regions visually identified from CP25 raw.
pixels=[(x,y)for y in range(236,360,8)for x in range(12,640,24)]
pixels +=[(x,y)for x,y in [(18,281),(42,279),(71,279),(110,282),(133,286),(145,284),(190,276),(205,282),(220,280),(244,283),(265,278),(288,299),(320,289),(345,302),(387,287),(397,294),(425,298),(456,292),(480,296),(510,286),(535,302),(562,298),(600,299)] if (x,y)not in pixels]
for x,y in pixels:
 ray=rotation@Vector((xmin+(x+.5)/640*(xmax-xmin),ymax-(y+.5)/360*(ymax-ymin),-1));ray.normalize()
 a=one(o,ray);second=None
 if a and a['material'] and ('water' in a['material'].lower() or 'basin' in a['material'].lower()):
  second=one(Vector(a['hit_m'])+.005*ray,ray)
 records.append({'pixel_xy':[x,y],'first':a,'behind_water_diagnostic':second})
categories=collections.Counter((r['first']['source_geometry_class'],r['first']['object'],r['first']['material'])if r['first']else ('miss',None,None)for r in records)
j={'scene':'CP25 saved actual scene','camera':'lower_a_translate2m','resolution':[640,360],'source_face_start':source_start,'sample_count':len(records),'category_counts':[{'classification':k[0],'object':k[1],'material':k[2],'sample_count':n}for k,n in categories.most_common()],'records':records,'limits':'Actual first-hit scene ray identity for selected pixel centers, not path traced lighting contribution. Surface source category inherited from saved scene construction; source-adaptive ground includes validated inference. No image alterations or render.'}
(P/'foreground_actual_identity_cp28.json').write_text(json.dumps(j,indent=2)+'\n')
print(json.dumps(j['category_counts'],indent=2));print('PASS exact actual ray identities',len(records))
