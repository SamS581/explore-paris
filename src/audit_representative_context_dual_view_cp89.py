"""CP89 exact current CP88 dual-view visibility/identity preflight, no render.
Fresh actual raw pixel mask, exact old mapped far LOD only, no new source
botanical identity or inferred envelope expansion.
"""
import sys,pathlib,runpy,json,gzip,hashlib,collections,math,numpy as np
from mathutils import Vector,Euler
from PIL import Image
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
save_source_cache='--save-cp88-cache' in sys.argv
J=json.load(open(D/'representative_context_dual_view_cp89.json'));M=J['mask'];T=J['source_gate']
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
# Freeze actual raw source masks before actual scene replay. Pixel colors only
# preselection; actual geometry/OSM pole verification follows.
samples={};poses={}
for camera,h in J['source_raw_shas'].items():
 p=F/f'{camera}_day_raw_cp88.png';assert sha(p)==h
 img=np.asarray(Image.open(p).convert('RGB'),float);assert img.shape==(360,640,3)
 y,x=np.indices((360,640));r,g,b=img.transpose(2,0,1)
 m=(y>=30)&(y<=150)&(x%3==0)&(y%3==0)&(g>=r*1.02)&(g-b>=8)&(g>=30)&(r<235)
 yy,xx=np.where(m);assert len(xx)==M['expected_counts'][camera]
 samples[camera]=[(int(a),int(b))for a,b in zip(xx,yy)]
 cp=F/f'scene_audit_{camera}_candidate_cp62.json';assert sha(cp)==J['source_camera_audit_shas'][camera];poses[camera]=json.load(open(cp))
assert sum(map(len,samples.values()))==4636
sys.argv=[sys.argv[0],'--','--camera','distal_basin'];G=runpy.run_path(str(R/'src/render_representative_osm_context_cp88.py'))
if save_source_cache:
 from export_cp88_selected_cache_cp89 import export_cache
 export_cache(G,poses)
import bpy
S=bpy.context.scene;bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get();cam=S.camera
assert S.render.resolution_x==640 and S.render.resolution_y==360
assert (cam.matrix_world.translation-Vector(poses['distal_basin']['actual_camera_xyz_m'])).length<.001
assert np.linalg.norm(np.array(cam.rotation_euler)-np.array(poses['distal_basin']['actual_camera_rotation']))<.0001
frame=cam.data.view_frame(scene=S);xmin=min(q.x/-q.z for q in frame);xmax=max(q.x/-q.z for q in frame);ymin=min(q.y/-q.z for q in frame);ymax=max(q.y/-q.z for q in frame)
for name in ('osm_extract_odbl.json.gz',):assert sha(D/name)==J['source_OSM_sha256']
assert sha(F/'distal_crown_source_association_cp79.json')==J['source_CP79_assoc_sha256'];assert sha(F/'representative_osm_context_preflight_cp88.json')==J['source_CP88_preflight_sha256']
O=json.load(gzip.open(D/'osm_extract_odbl.json.gz'))['trees'];xy=np.array([r['xy_m']for r in O]);exclude=set()
prior=json.load(open(F/'distal_crown_source_association_cp79.json'))
exclude.update(r['osm_id']for r in prior['rejected']if 'already source-replaced or measured'in r['rejections']or 'unsupported broadleaf analogue'in r['rejections'])
exclude.update(r['osm_id']for r in json.load(open(D/'distal_source_trees_cp80.json'))['records'])
exclude.update(r['osm_id']for r in json.load(open(D/'representative_osm_context_cp88.json'))['candidate_records'])
exclude.update(r['source']for r in json.load(open(D/'mapped_fountain_yews_cp15.json'))['trees'])
for p,k in[(F/'plane_context_selection_cp31.json','records'),(F/'actual_crown_association_cp33.json','selected')]:
 exclude.update(r['osm_id']for r in json.load(open(p))[k]if r.get('osm_id'))
adj={};fadj={};world={};cache={};lookup={}
def coords(ob):
 if ob.name not in world:world[ob.name]=np.array([list(ob.matrix_world@v.co)for v in ob.data.vertices])
 return world[ob.name]
def comp(ob,start):
 k=(ob.name,int(start))
 if k in cache:return cache[k]
 m=ob.data
 if ob.name not in adj:
  a=collections.defaultdict(list);b=collections.defaultdict(list)
  for e in m.edges:
   i,j=e.vertices;a[i].append(j);a[j].append(i)
  for p in m.polygons:
   for i in p.vertices:b[i].append(p.index)
  adj[ob.name]=a;fadj[ob.name]=b
 a=adj[ob.name];b=fadj[ob.name];seen={int(start)};todo=[int(start)]
 while todo:
  i=todo.pop()
  for j in a[i]:
   if j not in seen:seen.add(j);todo.append(j)
 ids=sorted(seen);faces=sorted({f for i in ids for f in b[i]});assert all(set(m.polygons[i].vertices)<=seen for i in faces)
 xyz=coords(ob)[ids];out={'object':ob.name,'vertices':ids,'faces':faces,'xyz_m':xyz.tolist(),'bounds_m':[xyz.min(0).tolist(),xyz.max(0).tolist()],'geometry_sha256':hashlib.sha256(xyz.astype('<f8').tobytes()).hexdigest()}
 for i in ids:cache[(ob.name,i)]=out
 return out
def ringcenter(v,z):return np.mean(v[abs(v[:,2]-z)<.0001,:2],axis=0)
def association(ob,face):
 p=ob.data.polygons[face];k=(ob.name,p.vertices[0])
 if k in lookup:return lookup[k]
 leaf=comp(ob,p.vertices[0]);a=np.array(leaf['xyz_m']);result=None
 if len(a)==14:
  lo,hi=a[:,2].min(),a[:,2].max();c=ringcenter(a,lo);d=ringcenter(a,hi);ds=np.linalg.norm(xy-c,axis=1);idx=np.argsort(ds)[:2];q=O[int(idx[0])]
  if np.linalg.norm(c-d)<.002 and ds[idx[0]]<.002 and ds[idx[1]]-ds[idx[0]]>1.5 and q['source']not in exclude:
   h=(hi-lo)/(2*.24*1.17);og=(hi+lo)/2-h*.71
   result={'osm_id':q['source'],'osm_xy_m':q['xy_m'],'old_height_basis':q['height_basis'],'original_inferred_height_m':h,'original_inferred_ground_z_m':og,'original_crown_center_m':[*q['xy_m'],(lo+hi)/2],'original_crown_bounds_m':leaf['bounds_m'],'original_crown_semiaxes_m':[h*.24,h*.24*.86,h*.24*1.17],'old_trunk_radius_m':max(.12,h*.026),'leaf':leaf,'exact_pole_osm_residual_m':float(ds[idx[0]]),'next_OSM_margin_m':float(ds[idx[1]]-ds[idx[0]])}
 for v in leaf['vertices']:lookup[(ob.name,v)]=result
 return result
hits=collections.defaultdict(collections.Counter);candidates={};duplicates=set();counts=collections.Counter();rows=[]
for name,pix in samples.items():
 p=poses[name];origin=Vector(p['actual_camera_xyz_m']);rot=Euler(p['actual_camera_rotation']).to_quaternion()
 for x,y in pix:
  d=(rot@Vector((xmin+(x+.5)/640*(xmax-xmin),ymax-(y+.5)/360*(ymax-ymin),-1))).normalized()
  h,z,n,i,o,Mtx=S.ray_cast(dg,origin,d,distance=3000);hit=None;oid=None
  if h:
   ob=o.original;hit={'object':ob.name,'face':int(i),'xyz_m':list(z),'normal':list(n)}
   if ob.name in ('leaf0','leaf1','leaf2','leaf3'):
    c=association(ob,int(i))
    if c:
     oid=c['osm_id'];hits[oid][name]+=1
     if oid in candidates and candidates[oid]['leaf']['geometry_sha256']!=c['leaf']['geometry_sha256']:duplicates.add(oid)
     else:candidates[oid]=c
  counts[(name,hit['object']if hit else'miss')]+=1
  rows.append({'camera':name,'pixel_xy':[x,y],'direction':list(d),'hit':hit,'candidate_osm_id':oid})
assert len(rows)==4636
ranked=[];reject=[]
for oid,c in candidates.items():
 hh=hits[oid];d=max(math.dist(c['osm_xy_m'],p['actual_camera_xyz_m'][:2])for p in poses.values());c['actual_camera_distance_max_m']=d;c['actual_current_hits_by_view']=dict(hh)
 if oid in duplicates:reject.append({'osm_id':oid,'reason':'multiple exact components for mapped OSM identity','hits':dict(hh)});continue
 if d>T['max_distance_m'] or min(hh.get(n,0)for n in samples)<T['min_each_view_hits']or sum(hh.values())<T['min_combined_hits_per_tree']:reject.append({'osm_id':oid,'reason':'frozen current two-view visibility/distance gate','hits':dict(hh),'distance_m':d});continue
 ranked.append(c)
ranked.sort(key=lambda q:(-sum(q['actual_current_hits_by_view'].values()),q['actual_camera_distance_max_m'],q['osm_id']))
support=G['support'];route=np.array(G['route']);assert len(route)==417;tr=bpy.data.objects['trunk'];tv=coords(tr);selected=[];used=set()
for q in ranked:
 oid=q['osm_id'];x,y=q['osm_xy_m'];g=support(x,y);og=q['original_inferred_ground_z_m'];h=q['original_inferred_height_m'];rr=q['old_trunk_radius_m']
 if len(selected)>=T['max_selected_trees']:reject.append({'osm_id':oid,'reason':'deterministic complexity cap','hits':q['actual_current_hits_by_view']});continue
 near=np.flatnonzero((np.linalg.norm(tv[:,:2]-[x,y],axis=1)<max(.8,h*.04))&(tv[:,2]>og-.05)&(tv[:,2]<og+h*.68+.05));ts=[];seen=set()
 for i in near:
  if int(i)in seen:continue
  t=comp(tr,i);seen.update(t['vertices']);v=np.array(t['xyz_m'])
  if len(t['vertices'])!=10 or len(t['faces'])!=7:continue
  a,b=v[:,2].min(),v[:,2].max()
  if abs(a-og)>.003 or abs(b-a-h*.68)>.003:continue
  if np.linalg.norm(ringcenter(v,a)-[x,y])>.002 or np.linalg.norm(ringcenter(v,b)-[x,y])>.002:continue
  ts.append(t)
 if len(ts)!=1:reject.append({'osm_id':oid,'reason':'exact old trunk component not unique','matches':len(ts)});continue
 if not g or abs(g[0]-og)>.40:reject.append({'osm_id':oid,'reason':'unsupported actual ground','old_ground':og,'actual_ground':g});continue
 foot=[]
 for k in range(8):
  a=k*math.tau/8;p=(x+rr*1.12*math.cos(a),y+rr*1.12*math.sin(a));gg=support(*p)
  if gg:foot.append([*p,*gg])
 rd=float(np.min(np.linalg.norm(route-[x,y],axis=1)))
 if len(foot)!=8 or max(r[2]for r in foot)-min(r[2]for r in foot)>.30 or rd<=rr+1:reject.append({'osm_id':oid,'reason':'actual footprint/route support failed','route_nearest_m':rd});continue
 leaf=q['leaf'];trunk=ts[0];assert not any((leaf['object'],i)in used for i in leaf['vertices'])and not any(('trunk',i)in used for i in trunk['vertices'])
 used.update((leaf['object'],i)for i in leaf['vertices']);used.update(('trunk',i)for i in trunk['vertices'])
 selected.append({**q,'trunk':trunk,'actual_ground_support_z_m':g[0],'actual_ground_object':g[1],'actual_footprint_support':foot,'actual_route_nearest_m':rd})
tot=sum(sum(q['actual_current_hits_by_view'].values())for q in selected);gate=len(selected)>=T['min_qualified_trees']and tot>=T['min_actual_combined_target_hits']
out={'source_registry_sha256':sha(D/'representative_context_dual_view_cp89.json'),'sample_counts':{k:len(v)for k,v in samples.items()},'actual_current_sample_count':len(rows),'actual_first_hit_counts':[{'view':k[0],'object':k[1],'count':v}for k,v in counts.most_common()],'actual_unique_old_mapped_tree_candidates':len(candidates),'actual_visibility_qualified_before_ground':len(ranked),'actual_qualified_selected':len(selected),'actual_combined_target_hits':tot,'actual_selected':selected,'rejected':reject,'physical_gate':gate,'actual_old_vertices_to_remove':len(used),'actual_camera_poses':{k:{'position_m':v['actual_camera_xyz_m'],'rotation':v['actual_camera_rotation']}for k,v in poses.items()},'actual_ray_rows':rows,'limits':'Current CP88 dense fixed+translated actual first hits and exact old OSM far-proxy pole/trunk source identity, existing inferred world crown only, no municipal or measured crown requalification. No new scene geometry or beauty render. New sample is source-qualified current visibility, not photo-accuracy.'}
(F/'representative_context_dual_view_preflight_cp89.json.gz').write_bytes(gzip.compress(json.dumps(out,separators=(',',':')).encode(),mtime=0));print({'actual_candidates':len(candidates),'qualified_visibility':len(ranked),'qualified_selected':len(selected),'target_hits':tot,'gate':gate,'selected':[(q['osm_id'],q['actual_current_hits_by_view'])for q in selected],'rejected':len(reject)},flush=True)
assert gate,'CP89 current visibility/physical support frozen gate failed'
