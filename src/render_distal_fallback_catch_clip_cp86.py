"""CP86 inactive physical cleanup of exact old inferred fallback overlapping
later source-qualified catch. No historical operation, water level, material,
route or measured terrain changes. Actual strict contact/controls before render.
"""
import sys,pathlib,runpy,json,gzip,hashlib,argparse,collections,math,numpy as np
from mathutils import Vector
from shapely.geometry import Point,Polygon
from shapely.ops import unary_union
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof';P=argparse.ArgumentParser();P.add_argument('--render',action='store_true');P.add_argument('--camera',choices=('distal_basin','distal_basin_translate2m'),default='distal_basin');A=P.parse_args(sys.argv[sys.argv.index('--')+1:]if '--'in sys.argv else [])
sys.argv=[sys.argv[0],'--','--camera',A.camera];G=runpy.run_path(str(R/'src/render_main_water_interface_cp84.py'))
import bpy
S=bpy.context.scene;bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get();J=json.load(open(D/'distal_fallback_catch_clip_cp86.json'));assert J['source_gate'] and len(J['actual_old_fallback_faces'])==70
for k,h in J['source_hashes'].items():assert hashlib.sha256((D/k).read_bytes()).hexdigest()==h
K=json.load(gzip.open(D/'distal_basin_cut_cp62.json.gz'));water=unary_union([Polygon(t)for t in K['water_triangles_xy']]);level=J['source_catch_contact_level_inferred_m']
obj=bpy.data.objects['paving'];old=obj.data;V=[tuple(v.co)for v in old.vertices];oldV=list(V);all_old_faces=[tuple(p.vertices)for p in old.polygons];assert [x.name for x in old.uv_layers]==['World UV'] and not old.has_custom_normals
cut={q['actual_old']['face_id']:q for q in J['actual_old_fallback_faces']};assert len(cut)==70
for i,q in cut.items():
 o=q['actual_old'];p=old.polygons[i]
 assert tuple(p.vertices)==tuple(o['vertex_ids'])
 assert np.array_equal(np.array([V[j]for j in p.vertices],dtype='f4'),np.array(o['xyz'],dtype='f4'))
 assert p.material_index==o['material_index'] and p.use_smooth==o['use_smooth']
 assert np.max(np.abs(np.array([old.uv_layers['World UV'].data[j].uv for j in p.loop_indices])-np.array(o['uv']['World UV'])))<.000001
 assert min(V[j][2]for j in p.vertices)>level+.03
 for r in q['exact_plane_residuals']:
  t=np.array(r['xyz_m']);pv=np.array(o['xyz']);n=np.cross(pv[1]-pv[0],pv[2]-pv[0]);n/=np.linalg.norm(n);assert np.max(abs((t-pv[0])@n))<.000001
low=[q['face_id']for q in J['low_mixed_fallback_faces_preserved']];assert not set(low)&set(cut)
def cast(o,d,dist=3000):
 h,p,n,i,ob,M=S.ray_cast(dg,Vector(o),Vector(d),distance=dist);return {'object':ob.original.name,'face':int(i),'xyz_m':list(p),'normal':list(n)}if h else None
def eq(a,b):
 return bool(a)==bool(b)and(not a or(a['object']==b['object']and np.linalg.norm(np.array(a['xyz_m'])-np.array(b['xyz_m']))<.002 and np.linalg.norm(np.array(a['normal'])-np.array(b['normal']))<.002))
before_contact=[]
for r in J['source_arc_probes']:
 p=r['xy_m'];a=cast((*p,20),(0,0,-1),30);expected=r['exact_old_high_fallback_hit_faces']
 if expected:assert a and a['object']=='paving'and a['face']in expected,(p,a,expected)
 else:assert a and a['object']=='cp62_catch_water_visual'and abs(a['xyz_m'][2]-level)<.002,(p,a)
 before_contact.append(a)
route=G['route'];support=G['G']['support'];r0=[support(*p)for p in route];head=[cast((*p,z[0]+.04),(0,0,1),2.16)if z else None for p,z in zip(route,r0)];assert len(route)==417
fence=[(p,cast(p,(0,0,-1),50))for p,h in G['fence']];anchors=[(p,cast((p.x,p.y,p.z+.5),(0,0,-1),50))for p,h in G['anchors']];assert len(fence)==74 and len(anchors)==2
phys=[(p,cast((*p[:2],p[2]if len(p)>2 else 18),(0,0,-1),50))for p,h in G['phys']];assert len(phys)==154
raw=[(r,cast(G['origin'],r['direction']))for r,a in G['old']];assert len(raw)==692
pr=[(r,cast(r['origin_m'],r['direction']))for r,h in G['protected']];assert len(pr)==912
other={o.name:(o.data.name,len(o.data.vertices),len(o.data.polygons),tuple(k.name for k in o.data.materials))for o in S.objects if o.type=='MESH'and o!=obj}
faces=[];parents=[];res_uv={}
for p in old.polygons:
 if p.index in cut:continue
 faces.append(tuple(p.vertices));parents.append(p.index)
for i,q in cut.items():
 for t in q['exact_plane_residuals']:
  k=len(V);V.extend(tuple(v)for v in t['xyz_m']);j=len(faces);faces.append((k,k+1,k+2));parents.append(i);res_uv[j]=t['uv']
m=bpy.data.meshes.new(old.name+'_CP86_exact_old_fallback_clip');m.from_pydata(V,[],faces);m.update()
for k in old.materials:m.materials.append(k)
uv=m.uv_layers.new(name='World UV');old_uv=old.uv_layers['World UV']
for p,i in zip(m.polygons,parents):
 q=old.polygons[i];p.material_index=q.material_index;p.use_smooth=q.use_smooth
 if p.index not in res_uv:
  assert tuple(p.vertices)==tuple(q.vertices)
  for a,b in zip(p.loop_indices,q.loop_indices):uv.data[a].uv=old_uv.data[b].uv
 else:
  assert np.linalg.norm(np.array(p.normal)-np.array(q.normal))<.01
  for a,b in zip(p.loop_indices,res_uv[p.index]):uv.data[a].uv=b
assert all(tuple(m.vertices[i].co)==v for i,v in enumerate(oldV))
assert len(m.polygons)==len(old.polygons)-70+J['new_residual_triangles']
obj.data=m;bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get()
assert all((bpy.data.objects[n].data.name,len(bpy.data.objects[n].data.vertices),len(bpy.data.objects[n].data.polygons),tuple(k.name for k in bpy.data.objects[n].data.materials))==v for n,v in other.items())
for r in J['source_arc_probes']:
 p=r['xy_m'];a=cast((*p,20),(0,0,-1),30);assert a and a['object']=='cp62_catch_water_visual'and abs(a['xyz_m'][2]-level)<.002,(p,a)
r1=[support(*p)for p in route]
for i,(p,a,b,o)in enumerate(zip(route,r0,r1,head)):
 assert bool(a)==bool(b)and(not a or(a[1]==b[1]and abs(a[0]-b[0])<.001)),(i,a,b)
 if a:assert eq(o,cast((*p,b[0]+.04),(0,0,1),2.16))
for p,h in fence:assert eq(h,cast(p,(0,0,-1),50))
for p,h in anchors:assert eq(h,cast((p.x,p.y,p.z+.5),(0,0,-1),50))
eligible={'cp62_catch_water_visual','cp62_rounded_inner_lip','cp62_municipal_outer_crest','cp62_retained_shortened_side_wall','cp62_retained_shortened_side_cap'}
def check(a,b):
 if eq(a,b):return 'unchanged'
 assert a and a['object']=='paving'and a['face']in cut and water.buffer(.002).covers(Point(a['xyz_m'][:2])),(a,b)
 assert b and b['object']in eligible,(a,b)
 return 'old_inferred_fallback_occlusion_removed'
pcs=collections.Counter(check(a,cast((*p[:2],p[2]if len(p)>2 else 18),(0,0,-1),50))for p,a in phys)
rcs=collections.Counter(check(a,cast(r['origin_m'],r['direction']))for r,a in pr)
rows=[]
for r,a in raw:
 b=cast(G['origin'],r['direction']);rows.append({'pixel_xy':r['pixel_xy'],'region':r['region'],'before':a,'after':b,'state':check(a,b)})
O={'camera':A.camera,'source_geometry':{k:J[k]for k in ('source_hashes','source_overlap_area_m2','sum_overlap_area_m2','retained_residual_area_m2','new_residual_triangles','source_route_separation_m','source_residual_overlap_m2')},'actual_old_high_faces_clipped':sorted(cut),'actual_all_other_paving_faces_unchanged':len(old.polygons)-70,'actual_all_original_paving_vertices_unchanged':len(oldV),'actual_other_mesh_bindings_exact':len(other),'actual_159_source_catch_contacts_verified':len(before_contact),'actual_prior_fallback_contact_count':sum(a['object']=='paving'for a in before_contact),'actual_417_route_and_head_unchanged':len(route),'actual_74_fence_unchanged':len(fence),'actual_2_eyes_unchanged':len(anchors),'actual_154_basin_controls':dict(pcs),'actual_912_foreground_controls':dict(rcs),'actual_692_source_ray_classification':dict(collections.Counter(r['state']for r in rows)),'actual_692_ray_rows':rows,'limits':'Exact CP8 inferred high dry-strip fallback triangle clipping within later CP62 source-qualified catch water footprint. No measured terrain, route, material, rim, water level, or operation changes. Other low and mixed fallback triangles retained. Only prior inferred overlap rays independently requalified and source catch contact checks. Historical active CP85 remains rejected until separate test.'}
(F/f'scene_audit_{A.camera}_cp86.json').write_text(json.dumps(O,separators=(',',':'))+'\n');print({k:v for k,v in O.items()if k!='actual_692_ray_rows'},flush=True)
if A.render:S.render.filepath=str(F/f'{A.camera}_day_raw_cp86.png');bpy.ops.render.render(write_still=True)
