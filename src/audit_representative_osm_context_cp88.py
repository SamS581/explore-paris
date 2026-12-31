"""CP88 read-only exact current CP84 synthetic context preflight.
New objective: original OSM mapping and existing provisional crown extent;
never re-qualify CP79/81 rejected municipal identity/height/geometry.
"""
import sys,pathlib,runpy,json,gzip,hashlib,collections,math,numpy as np
from mathutils import Vector
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
sys.argv=[sys.argv[0],'--','--camera','distal_basin'];G=runpy.run_path(str(R/'src/render_main_water_interface_cp84.py'))
import bpy
S=bpy.context.scene;bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get();J=json.load(open(D/'representative_osm_context_cp88.json'));A=F/'distal_crown_source_association_cp79.json';B=F/'distal_crown_identity_cp79.json.gz';assert hashlib.sha256(A.read_bytes()).hexdigest()==J['source_CP79_association_sha256'];assert hashlib.sha256(B.read_bytes()).hexdigest()==J['source_CP79_actual_ray_sha256'];Q=json.load(gzip.open(B));assert len(Q['records'])==809
assert len(J['candidate_records'])==22 and sum(q['CP79_original_actual_visible_hit_count']for q in J['candidate_records'])==261
adj={};fadj={};world={}
def coords(ob):
 if ob.name not in world:world[ob.name]=np.array([list(ob.matrix_world@v.co)for v in ob.data.vertices])
 return world[ob.name]
def comp(ob,start):
 m=ob.data
 if ob.name not in adj:
  a=collections.defaultdict(list);b=collections.defaultdict(list)
  for e in m.edges:
   i,j=e.vertices;a[i].append(j);a[j].append(i)
  for p in m.polygons:
   for i in p.vertices:b[i].append(p.index)
  adj[ob.name]=a;fadj[ob.name]=b
 a=adj[ob.name];b=fadj[ob.name];done={int(start)};todo=[int(start)]
 while todo:
  i=todo.pop()
  for j in a[i]:
   if j not in done:done.add(j);todo.append(j)
 ids=sorted(done);faces=sorted({f for i in ids for f in b[i]});assert all(set(m.polygons[i].vertices)<=done for i in faces)
 xyz=coords(ob)[ids];return {'object':ob.name,'vertices':ids,'faces':faces,'xyz_m':xyz.tolist(),'bounds_m':[xyz.min(0).tolist(),xyz.max(0).tolist()],'geometry_sha256':hashlib.sha256(xyz.astype('<f8').tobytes()).hexdigest()}
def ringcenter(xyz,z):return np.mean(xyz[abs(xyz[:,2]-z)<.0001,:2],axis=0)
def cast(o,d,dist=3000):
 h,p,n,i,ob,M=S.ray_cast(dg,Vector(o),Vector(d),distance=dist);return {'object':ob.original.name,'face':int(i),'xyz_m':list(p),'normal':list(n)}if h else None
support=G['G']['support'];route=np.array(G['route']);assert len(route)==417
tr=bpy.data.objects['trunk'];tv=coords(tr);used=set();records=[];rejected=[];face_map={}
prior_replaced=set(r['osm_id']for r in json.load(open(D/'distal_source_trees_cp80.json'))['records'])
for q in J['candidate_records']:
 oid=q['osm_id'];x,y=q['osm_xy_m'];c=q['CP79_exact_component'];assert oid not in prior_replaced and c['component_vertices']==14 and c['component_to_osm_m']<.35 and c['next_osm_margin_m']>1.5
 ob=bpy.data.objects[c['actual_object']];vv=coords(ob);lo,hi=np.array(c['component_bounds_m']);near=np.flatnonzero((np.linalg.norm(vv[:,:2]-[x,y],axis=1)<.003)&(abs(vv[:,2]-lo[2])<.003));ls=[];seen=set()
 for i in near:
  if int(i)in seen:continue
  l=comp(ob,i);seen.update(l['vertices'])
  if len(l['vertices'])==14 and np.max(abs(np.array(l['bounds_m'])-np.array(c['component_bounds_m'])))<.00005:ls.append(l)
 if len(ls)!=1:rejected.append({'osm_id':oid,'reason':'exact current leaf component not unique','matches':len(ls)});continue
 leaf=ls[0];lv=np.array(leaf['xyz_m']);loz=lv[:,2].min();hiz=lv[:,2].max();assert np.linalg.norm(ringcenter(lv,loz)-[x,y])<.002 and np.linalg.norm(ringcenter(lv,hiz)-[x,y])<.002
 h=(hiz-loz)/(2*.24*1.17);og=(hiz+loz)/2-h*.71
 near=np.flatnonzero((np.linalg.norm(tv[:,:2]-[x,y],axis=1)<max(.8,h*.04))&(tv[:,2]>og-.05)&(tv[:,2]<og+h*.68+.05));ts=[];seen=set()
 for i in near:
  if int(i)in seen:continue
  t=comp(tr,i);seen.update(t['vertices']);v=np.array(t['xyz_m'])
  if len(t['vertices'])!=10 or len(t['faces'])!=7:continue
  a,b=v[:,2].min(),v[:,2].max()
  if abs(a-og)>.003 or abs(b-a-h*.68)>.003:continue
  if np.linalg.norm(ringcenter(v,a)-[x,y])>.002 or np.linalg.norm(ringcenter(v,b)-[x,y])>.002:continue
  ts.append(t)
 if len(ts)!=1:rejected.append({'osm_id':oid,'reason':'exact original trunk not unique','matches':len(ts)});continue
 trunk=ts[0];g=support(x,y)
 if not g or abs(g[0]-og)>.40:rejected.append({'osm_id':oid,'reason':'actual ground unavailable or >.40m different from old inferred ground','old_ground':og,'actual_ground':g});continue
 rr=max(.12,h*.026);foot=[]
 for k in range(8):
  a=k*math.tau/8;p=(x+rr*1.12*math.cos(a),y+rr*1.12*math.sin(a));gg=support(*p)
  if gg:foot.append([*p,*gg])
 rd=float(np.min(np.linalg.norm(route-[x,y],axis=1)))
 if len(foot)!=8 or max(r[2]for r in foot)-min(r[2]for r in foot)>.30 or rd<=rr+1:rejected.append({'osm_id':oid,'reason':'actual footprint or route support failed','source_route_nearest_m':rd});continue
 assert not any((leaf['object'],i)in used for i in leaf['vertices'])and not any(('trunk',i)in used for i in trunk['vertices'])
 used.update((leaf['object'],i)for i in leaf['vertices']);used.update(('trunk',i)for i in trunk['vertices'])
 rec={'osm_id':oid,'osm_xy_m':[x,y],'original_inferred_height_m':h,'original_inferred_ground_z_m':og,'actual_ground_support_z_m':g[0],'actual_ground_object':g[1],'actual_footprint_support':foot,'actual_route_nearest_m':rd,'old_trunk_radius_m':rr,'original_crown_center_m':[x,y,(loz+hiz)/2],'original_crown_bounds_m':leaf['bounds_m'],'original_crown_semiaxes_m':[h*.24,h*.24*.86,h*.24*1.17],'leaf':leaf,'trunk':trunk,'CP79_original_actual_visible_hit_count':q['CP79_original_actual_visible_hit_count'],'actual_current_visible_hit_count':0}
 records.append(rec)
 for i in leaf['faces']:face_map[(leaf['object'],i)]=oid
for r in Q['records']:
 a=cast(Q['actual_camera_xyz_m'],r['direction'])
 if a and (a['object'],a['face'])in face_map:
  oid=face_map[(a['object'],a['face'])];next(x for x in records if x['osm_id']==oid)['actual_current_visible_hit_count']+=1
sel=[q for q in records if q['actual_current_visible_hit_count']>0]
rejected += [{'osm_id':q['osm_id'],'reason':'not currently first-hit visible after CP80'}for q in records if not q['actual_current_visible_hit_count']]
n=len(sel);hits=sum(q['actual_current_visible_hit_count']for q in sel);gate=n>=12 and hits>=150
O={'source_preflight_registry_sha256':hashlib.sha256((D/'representative_osm_context_cp88.json').read_bytes()).hexdigest(),'actual_candidate_count':22,'actual_qualified_visible_trees':n,'actual_current_target_visible_hits':hits,'actual_frozen_green_ray_count':809,'actual_old_vertices_to_remove':n*24,'actual_selected':sel,'rejected':rejected,'physical_gate':gate,'limits':'Exact current CP84 old fallback geometry and OSM identity only; old crown envelope/world height retained. No municipal identity/height/species or measured new crown claim, prior source-qualified trees excluded. No geometry mutation or beauty render.'}
(F/'representative_osm_context_preflight_cp88.json').write_text(json.dumps(O,separators=(',',':'))+'\n');print({'actual_qualified':n,'hits':hits,'gate':gate,'rejected':rejected,'selected':[(q['osm_id'],q['actual_current_visible_hit_count'])for q in sel]},flush=True)
assert gate,'CP88 frozen actual relevance/ground gate failed'
