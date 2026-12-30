"""CP80 exact original synthetic leaf/trunk identity and ground support audit.
Selected CP79 top8 only. No new tree, mesh removal, or beauty rendering.
"""
import sys,pathlib,runpy,json,gzip,hashlib,collections,math,numpy as np
from mathutils import Vector
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof';D=R/'data'
sys.argv=[sys.argv[0],'--','--camera','distal_basin'];G=runpy.run_path(str(R/'src/render_distal_sidewalk_cp71.py'))
import bpy
S=bpy.context.scene;bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get()
src=F/'distal_crown_source_association_cp79.json';Q=json.load(open(src));U=json.load(gzip.open(F/'distal_crown_identity_cp79.json.gz'));assert hashlib.sha256(src.read_bytes()).hexdigest()=='3f22e436d866b3d3ea6c0edc045dea42a135a2f6339d59b8a540593291255df6';assert hashlib.sha256((F/'distal_crown_identity_cp79.json.gz').read_bytes()).hexdigest()=='710129afd23e53f3a2b5c7ad73ce38f85d6461f5b0f62f526a8cdbb71a788747'
sel=Q['qualified_visible_source_trees'][:8];assert sum(r['actual_visible_hit_count']for r in sel)==68
adj={};faceadj={}
def comp(ob,start):
 m=ob.data
 if ob.name not in adj:
  A=collections.defaultdict(list);B=collections.defaultdict(list)
  for e in m.edges:
   a,b=e.vertices;A[a].append(b);A[b].append(a)
  for f in m.polygons:
   for v in f.vertices:B[v].append(f.index)
  adj[ob.name]=A;faceadj[ob.name]=B
 A=adj[ob.name];B=faceadj[ob.name];todo=[start];done={start}
 while todo:
  i=todo.pop()
  for j in A[i]:
   if j not in done:done.add(j);todo.append(j)
 ids=sorted(done);faces=sorted({f for v in ids for f in B[v]});assert all(set(m.polygons[i].vertices)<=done for i in faces)
 xyz=np.array([list(ob.matrix_world@m.vertices[i].co)for i in ids]);return {'object':ob.name,'vertices':ids,'faces':faces,'xyz_m':xyz.tolist(),'bounds_m':[xyz.min(0).tolist(),xyz.max(0).tolist()],'geometry_sha256':hashlib.sha256(xyz.astype('<f8').tobytes()).hexdigest()}
def center_ring(xyz,z):
 return np.mean(xyz[abs(xyz[:,2]-z)<.0001,:2],axis=0)
def support(x,y):
 a=[]
 for n in G['support_names']:
  ob=bpy.data.objects.get(n)
  if ob:
   h,p,nn,i=ob.ray_cast(Vector((x,y,150)),Vector((0,0,-1)),distance=300)
   if h:a.append((float(p.z),n))
 return max(a)if a else None
tr=bpy.data.objects['trunk'];tv=np.array([list(tr.matrix_world@v.co)for v in tr.data.vertices]);RTE=np.array(G['route']);crows=[];used=set()
for q in sel:
 x,y=q['osm_xy_m'];assert len(q['actual_components'])==1;c=q['actual_components'][0];ob=bpy.data.objects[c['actual_object']];assert c['component_vertices']==14
 candidates=[r['first']for r in U['records']if r['first']and r['first']['object']==ob.name and r['first'].get('connected_component',{}).get('component_center_m')==c['component_center_m']];assert len(candidates)==q['actual_visible_hit_count']
 leaf=comp(ob,ob.data.polygons[candidates[0]['face']].vertices[0]);assert len(leaf['vertices'])==14 and np.max(abs(np.array(leaf['bounds_m'])-np.array(c['component_bounds_m'])))<.00005
 lv=np.array(leaf['xyz_m']);lo=lv[:,2].min();hi=lv[:,2].max();assert np.linalg.norm(center_ring(lv,lo)-[x,y])<.002 and np.linalg.norm(center_ring(lv,hi)-[x,y])<.002
 h=(hi-lo)/(2*.24*1.17);oldground=(hi+lo)/2-h*.71
 # Far original tree LOD has exactly one five-sided vertical trunk beam.
 near=np.flatnonzero((np.linalg.norm(tv[:,:2]-[x,y],axis=1)<max(.8,h*.04))&(tv[:,2]>oldground-.05)&(tv[:,2]<oldground+h*.68+.05));seen=set();tc=[]
 for i in near:
  if int(i)in seen:continue
  t=comp(tr,int(i));seen.update(t['vertices']);vv=np.array(t['xyz_m'])
  if len(t['vertices'])!=10 or len(t['faces'])!=7:continue
  a,b=vv[:,2].min(),vv[:,2].max()
  if abs(a-oldground)>.003 or abs(b-a-h*.68)>.003:continue
  if np.linalg.norm(center_ring(vv,a)-[x,y])>.002 or np.linalg.norm(center_ring(vv,b)-[x,y])>.002:continue
  tc.append(t)
 assert len(tc)==1,(q['municipal_id'],h,oldground,len(tc));trunk=tc[0];assert not any((leaf['object'],i)in used for i in leaf['vertices'])and not any(('trunk',i)in used for i in trunk['vertices'])
 used.update((leaf['object'],i)for i in leaf['vertices']);used.update(('trunk',i)for i in trunk['vertices'])
 g=support(x,y);assert g and abs(g[0]-oldground)<.65,(q['municipal_id'],g,oldground)
 rad=q['source_circumference_cm']/(200*math.pi);foot=[]
 for k in range(8):
  a=k*math.tau/8;p=(x+rad*1.12*math.cos(a),y+rad*1.12*math.sin(a));gg=support(*p);assert gg;foot.append([*p,*gg])
 assert max(r[2]for r in foot)-min(r[2]for r in foot)<.30
 rd=float(np.min(np.linalg.norm(RTE-[x,y],axis=1)));assert rd>rad+1.0
 measured=[r for r in q['source_lidar_crown_diagnostic']if r['qualified']]
 if measured:assert abs(g[0]-measured[0]['source_ground_z_m'])<.35
 crows.append({'municipal_id':q['municipal_id'],'osm_id':q['osm_id'],'source_genus':q['source_genus'],'source_height_m':q['source_height_m'],'source_circumference_cm':q['source_circumference_cm'],'actual_original_height_m':h,'actual_original_ground_z_m':oldground,'actual_ground_support_z_m':g[0],'actual_ground_object':g[1],'actual_footprint_support':foot,'actual_route_nearest_m':rd,'leaf':leaf,'trunk':trunk,'source_visible_hit_count':q['actual_visible_hit_count']})
O={'source_CP79_association_sha256':hashlib.sha256(src.read_bytes()).hexdigest(),'source_selected_top8_ids':[q['municipal_id']for q in sel],'actual_original_leaf_components':8,'actual_original_trunk_components':8,'actual_original_vertices_total':len(used),'actual_all_prior_CP71_gates_passed':True,'records':crows,'limits':'Exact far LOD leaf 14 vertices and trunk 10 vertices, actual source XY poles/centroids and modeled original height relation. Actual ground support under source tree, route clearance. No mesh mutation or beauty rendering. New branching/leaves will be source-scaled inferred, measured occupancy only for qualified Paulownia.'}
(F/'distal_tree_exact_removal_preflight_cp80.json').write_text(json.dumps(O,separators=(',',':'))+'\n');print([(r['municipal_id'],r['source_genus'],r['actual_original_height_m'],r['actual_ground_support_z_m'],r['actual_route_nearest_m'])for r in crows],flush=True)
