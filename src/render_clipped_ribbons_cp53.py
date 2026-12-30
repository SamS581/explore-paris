"""CP53 exact lower duplicate-ribbon clipping; preserve original terrain grade.
Geometry-only controlled result, no CP49/50 shader material change.
"""
import sys,pathlib,json,gzip,runpy,math,argparse,collections
from mathutils import Vector
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof';D=R/'data';P=argparse.ArgumentParser();P.add_argument('--render',action='store_true');P.add_argument('--camera',choices=('right_palace_roof_translate2m','palace_glazing_center'),default='right_palace_roof_translate2m');A=P.parse_args(sys.argv[sys.argv.index('--')+1:]if '--'in sys.argv else [])
sys.argv=[sys.argv[0],'--','--camera','palace_glazing_center'];runpy.run_path(str(R/'src/render_upper_flank_walls_cp47.py'))
import bpy,terrace_cp2 as T
S=bpy.context.scene;dg=bpy.context.evaluated_depsgraph_get();Q=json.load(open(D/'clipped_duplicate_ribbons_cp53.json'));L=json.load(gzip.open(F/'low_gap_illumination_cp51.json.gz','rt'))
obj=bpy.data.objects['paving'];old=obj.data;terrain=bpy.data.objects['IGN terrain, 25 m grid, ground datum at tower'];cut={q['face']:q for q in Q['faces']};V=[tuple(v.co)for v in old.vertices]
oldP=len(old.polygons);origV=len(V);mat=list(old.materials);uvnames=[u.name for u in old.uv_layers];assert uvnames==['World UV']
def top_support(x,y):
 out=[]
 for name in ('IGN terrain, 25 m grid, ground datum at tower','paving','terrace_treads','terrace_stair_foundations'):
  o=bpy.data.objects.get(name)
  if not o:continue
  h,p,n,i=o.ray_cast(Vector((x,y,150)),Vector((0,0,-1)),distance=300)
  if h:out.append((p.z,name))
 return max(out)if out else None
r=T.DATA['connector']['points_m'];xy=[]
for a,b in zip(r,r[1:]):
 n=max(1,math.ceil(math.dist(a,b)/.5))
 for k in range(n):xy.append(tuple(a[i]+(b[i]-a[i])*k/n for i in range(2)))
prior=[top_support(*p)for p in xy]
base=json.load(open(F/'scene_audit_cp42.json'))
def full_ray(o,d,length=3000):
 h,p,n,i,ob,M=S.ray_cast(dg,Vector(o),Vector(d).normalized(),distance=length)
 return {'object':ob.original.name,'face':i,'point':list(p),'distance_m':(p-Vector(o)).length}if h else None
F0=[];origin=[]
for p in old.polygons:
 if p.index in cut:
  q=cut[p.index];v=[V[j]for j in p.vertices];assert max(abs(x-y)for a,b in zip(v,q['original_vertices'])for x,y in zip(a,b))<.0001
  continue
 F0.append(tuple(p.vertices));origin.append(p.index)
for i,q in cut.items():
 N=old.polygons[i].normal
 for vv in q['exact_original_plane_residual_triangles']:
  v=[Vector(x)for x in vv]
  if (v[1]-v[0]).cross(v[2]-v[0]).dot(N)<0:v[1],v[2]=v[2],v[1]
  k=len(V);V.extend(tuple(x)for x in v);F0.append((k,k+1,k+2));origin.append(None)
m=bpy.data.meshes.new(old.name+' CP53 exact clipped');m.from_pydata(V,[],F0);m.update()
for a in mat:m.materials.append(a)
uv=m.uv_layers.new(name='World UV');prev=old.uv_layers['World UV']
for p,i in zip(m.polygons,origin):
 if i is not None:
  q=old.polygons[i];assert list(p.vertices)==list(q.vertices);p.material_index=q.material_index;p.use_smooth=q.use_smooth
  for a,b in zip(p.loop_indices,q.loop_indices):uv.data[a].uv=prev.data[b].uv
 else:
  p.material_index=0;p.use_smooth=False
  # Original paving batch uses exact scale 1.5m world XY for these horizontal faces.
  for j in p.loop_indices:
   x,y,z=m.vertices[m.loops[j].vertex_index].co;uv.data[j].uv=(x/1.5,y/1.5)
assert len(m.polygons)==len(F0)and all(tuple(m.vertices[i].co)==tuple(old.vertices[i].co)for i in range(origV))
obj.data=m;bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get()
# Verify no lost support along actual mapped connector and no step grade flip.
post=[top_support(*p)for p in xy];changed=[];lost=[]
for i,(a,b)in enumerate(zip(prior,post)):
 if a and not b:lost.append(i)
 if a and b and abs(a[0]-b[0])>1e-4:changed.append({'index':i,'xy':xy[i],'before':a,'after':b,'delta_m':b[0]-a[0]})
assert not lost and all(abs(q['delta_m'])<=.201 for q in changed),(lost,changed)
# Preserve the prior eleven supported eyes and 24cm clearance exactly.
cams=[]
for q in base['camera_checks']:
 if 'actual_support_m'not in q:continue
 p=Vector(q['position_m']);hit=full_ray(p,(0,0,-1),6);assert hit and abs(hit['point'][2]-q['actual_support_m'])<.001
 obstacle=[]
 for z0 in [.35,1.10,1.60]:
  o=Vector((p.x,p.y,hit['point'][2]+z0))
  for i in range(16):
   ang=i*math.tau/16;x=full_ray(o,(math.cos(ang),math.sin(ang),0),.24)
   if x:obstacle.append(x['object'])
 assert not obstacle;cams.append(q['name'])
# Actual old obstruction point rays recomputed after modification. Prior
# retained geometry outside cut is untouched; some unresolved gaps remain.
pred={(q['camera'],tuple(q['pixel_xy'])):q for q in Q['prior_actual_overhead_samples']if q['source_clip_removes_obstruction']}
results=[]
for camera,rows in L['records'].items():
 for q in rows:
  k=(camera,tuple(q['pixel_xy']))
  if k not in pred:continue
  p=Vector(q['first']['hit_m']);o=p+Vector(q['origin_offset_m']);up=full_ray(o,(0,0,1));sun=full_ray(o,L['sun_direction_scene'])
  sky=sum(full_ray(o,d[2]) is None for d in L['probe_directions']);results.append({'camera':camera,'pixel_xy':q['pixel_xy'],'label':q['label'],'prior_sky_open':q['open_sky_count'],'actual_sky_open':sky,'prior_up':q['actual_up_obstruction'],'actual_up':up,'actual_sun':sun,'old_overhead_removed':not up or up['distance_m']>.21})
removed=sum(x['old_overhead_removed']for x in results);assert removed>=len(results)-3,(removed,len(results))
O={'source_geometry':Q,'actual_old_paving_faces':oldP,'actual_unchanged_paving_faces':oldP-len(cut),'actual_removed_original_face_ids':sorted(cut),'actual_residual_faces':sum(i is None for i in origin),'actual_original_vertices_unchanged':origV,'actual_route_support_samples':len(xy),'actual_route_lost_support':lost,'actual_route_support_changes':changed,'actual_supported_eye_checks':cams,'actual_predicted_overhead_checks':len(results),'actual_overheads_removed':removed,'actual_overhead_visibility':results,'limits':'Geometry-only removal of exact redundant ribbons over existing source-constrained ground support. No terrain geometry/grade, source material, real stair or lighting modifications. Some unsupported ribbon fragments retained. Sky ray openness is geometric, not radiometry.'}
(F/f'scene_audit_{A.camera}_cp53.json').write_text(json.dumps(O,indent=2)+'\n');print(json.dumps({'actual_overheads_removed':removed,'actual_predicted_checks':len(results),'prior_mean_sky_open':sum(x['prior_sky_open']for x in results)/len(results),'after_mean_sky_open':sum(x['actual_sky_open']for x in results)/len(results),'actual_route_support_n':len(xy),'route_lost':len(lost),'route_changed':len(changed),'supported_eyes':len(cams),'old_unchanged_paving_faces':oldP-len(cut),'new_residual_faces':sum(i is None for i in origin)},indent=2),flush=True)
S.camera=bpy.data.objects['AUDIT '+A.camera]
if A.render:S.render.filepath=str(F/f'{A.camera}_day_raw_cp53.png');bpy.ops.render.render(write_still=True)
