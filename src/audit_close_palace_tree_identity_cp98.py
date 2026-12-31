"""CP98 exact selected CP97 close-view foliage identity/source preflight.
No new geometry/render/save. Two frozen actual close eye green masks, exact
existing synthetic 14-vertex crowns/10-vertex trunk and OSM pole identity,
actual ground/route, mutual municipal source fields where available.
No precise botanical identity/shape claim absent source.
"""
import sys,pathlib,json,gzip,hashlib,collections,math,numpy as np
from PIL import Image
from mathutils import Vector,Euler
import bpy
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
sys.path.insert(0,str(R/'src'));from acquire_terrain import to_xy
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def gitblob(p):
 q=p.read_bytes();return hashlib.sha1(b'blob '+str(len(q)).encode()+b'\0'+q).hexdigest()
H={'fixed':{'raw':'5e69964bb9cf7624ac0a55c5cf2768b6b8fb9c602afbb83504e4f34c2fbaf8f7','audit':'c66b597d8698428762162214c33df760b1ff94826244a33fc1b291af80104d23','count':940},'translated':{'raw':'04ac0e21b1dd32bb2020c2f0b943f0b0ea0f183357f0f9a4aa72637872f13120','audit':'a1c1459500921c2d04e9182fcc89c2ae5a99c2b47dfdf8d92c5bc24679d782ed','count':917}}
samples={};pose={}
for name,h in H.items():
 p=F/f'left_palace_cornice_{name}_candidate_day_raw_cp97.png';a=F/f'left_palace_cornice_{name}_candidate_audit_cp97.json';assert sha(p)==h['raw']and sha(a)==h['audit'];pose[name]=json.load(open(a))['camera']
 im=np.array(Image.open(p).convert('RGB'),float);r,g,b=im.transpose(2,0,1);y,x=np.indices((360,640));m=(x<=230)&(y>=115)&(y<=294)&(x%3==0)&(y%3==0)&(g>=r*1.03)&(g-b>=10)&(g>35)
 yy,xx=np.where(m);assert len(xx)==h['count'];samples[name]=[(int(a),int(b))for a,b in zip(xx,yy)]
assert sum(map(len,samples.values()))==1857
# Exact source identity archives, never overwrite prior selected trees.
files={'data/osm_extract_odbl.json.gz':'551811f6106441c385aa446c5014da8eee03f435','data/paris_tree_inventory_cp5_odbl.json.gz':'487b62896c64954b222acf7a3fa66001f1ed99b5','data/mapped_fountain_yews_cp15.json':'e62f0c0184fdf1f342c90397364b44bde6a7ad00','proof/plane_context_selection_cp31.json':'33fe0f1370eb1ca4b00541c78c19d278a56e2dd9','proof/actual_crown_association_cp33.json':'664863adab135d36aa50a5e02c7baf61cf509bb1','data/distal_source_trees_cp80.json':'20b7cdcff391f8d5a0fb4d55cf176bb960583240','data/representative_osm_context_cp88.json':'b637690f2ec9912cef2f81e85742d7a6615d0bd3','proof/distal_crown_source_association_cp79.json':'d824b40f3595ee696478108f2bc121df95c14d9e'}
for p,h in files.items():assert gitblob(R/p)==h,p
O=json.load(gzip.open(D/'osm_extract_odbl.json.gz'))['trees'];oxy=np.array([r['xy_m']for r in O]);inv=json.load(gzip.open(D/'paris_tree_inventory_cp5_odbl.json.gz'))['records']
M=[r for r in inv if r.get('geo_point_2d')and 1<=(r.get('hauteurenm')or 0)<=45 and 5<=(r.get('circonferenceencm')or 0)<=800];mxy=np.array([to_xy(r['geo_point_2d']['lon'],r['geo_point_2d']['lat'])for r in M])
exclude=set();prior=json.load(open(F/'distal_crown_source_association_cp79.json'))
exclude.update(r['osm_id']for r in prior['rejected']if 'already source-replaced or measured'in r['rejections']or 'unsupported broadleaf analogue'in r['rejections'])
exclude.update(r['osm_id']for r in json.load(open(D/'distal_source_trees_cp80.json'))['records'])
exclude.update(r['osm_id']for r in json.load(open(D/'representative_osm_context_cp88.json'))['candidate_records'])
exclude.update(r['source']for r in json.load(open(D/'mapped_fountain_yews_cp15.json'))['trees'])
for p,k in [(F/'plane_context_selection_cp31.json','records'),(F/'actual_crown_association_cp33.json','selected')]:exclude.update(r['osm_id']for r in json.load(open(p))[k]if r.get('osm_id'))
rp=R/'src/render_left_palace_cornice_cp97.py';assert sha(rp)=='d2611225280a9a22bee95e0c9a8bfd775e1cfb374cc1a94fb0a76165173da3d5'
s=rp.read_text();marker="(F/f'left_palace_cornice_{A.camera}_{A.mode}_audit_cp97.json').write_text";assert s.count(marker)==1
sys.argv=[sys.argv[0],'--','--mode','candidate','--camera','fixed'];G={'__file__':str(rp),'__name__':'__main__'};exec(compile(s[:s.index(marker)],str(rp),'exec'),G)
S=bpy.context.scene;bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get();assert G['camera']==pose['fixed']and len(G['held'])==31
frame=S.camera.data.view_frame(scene=S);xmin=min(q.x/-q.z for q in frame);xmax=max(q.x/-q.z for q in frame);ymin=min(q.y/-q.z for q in frame);ymax=max(q.y/-q.z for q in frame)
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
def ring(v,z):return np.mean(v[abs(v[:,2]-z)<.0001,:2],axis=0)
def association(ob,face):
 p=ob.data.polygons[face];key=(ob.name,p.vertices[0])
 if key in lookup:return lookup[key]
 leaf=comp(ob,p.vertices[0]);a=np.array(leaf['xyz_m']);result=None
 if len(a)==14:
  lo,hi=a[:,2].min(),a[:,2].max();c=ring(a,lo);d=ring(a,hi);dist=np.linalg.norm(oxy-c,axis=1);idx=np.argsort(dist)[:2];q=O[int(idx[0])]
  if np.linalg.norm(c-d)<.002 and dist[idx[0]]<.002 and dist[idx[1]]-dist[idx[0]]>1.5 and q['source']not in exclude:
   h=(hi-lo)/(2*.24*1.17);og=(hi+lo)/2-h*.71
   result={'osm_id':q['source'],'osm_index':int(idx[0]),'osm_xy_m':q['xy_m'],'old_height_basis':q['height_basis'],'old_source_height_m':q['height_m'],'original_inferred_height_m':h,'original_inferred_ground_z_m':og,'original_crown_center_m':[*q['xy_m'],(lo+hi)/2],'original_crown_bounds_m':leaf['bounds_m'],'original_crown_semiaxes_m':[h*.24,h*.24*.86,h*.24*1.17],'old_trunk_radius_m':max(.12,h*.026),'leaf':leaf,'exact_pole_osm_residual_m':float(dist[idx[0]]),'next_OSM_margin_m':float(dist[idx[1]]-dist[idx[0]])}
 for i in leaf['vertices']:lookup[(ob.name,i)]=result
 return result
hits=collections.defaultdict(collections.Counter);candidates={};duplicates=set();cnt=collections.Counter();rows=[]
for name,pix in samples.items():
 p=pose[name];origin=Vector(p['position_m']);rot=Euler(p['rotation']).to_quaternion()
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
  cnt[(name,hit['object']if hit else'miss')]+=1;rows.append({'camera':name,'pixel_xy':[x,y],'direction':list(d),'hit':hit,'candidate_osm_id':oid})
assert len(rows)==1857
# New close-view relevance objective frozen: enough actual area, no CP89
# threshold relaxation or reuse of distal mask. At most 6 exact candidates.
ranked=[];rejected=[]
for oid,c in candidates.items():
 h=hits[oid];distance=max(math.dist(c['osm_xy_m'],p['position_m'][:2])for p in pose.values())
 c['actual_current_hits_by_view']=dict(h);c['actual_camera_distance_max_m']=distance
 if oid in duplicates or distance>60 or min(h.get(n,0)for n in samples)<20:
  rejected.append({'osm_id':oid,'reason':'exact identity/current close dual-view gate','hits':dict(h),'distance_m':distance});continue
 ranked.append(c)
ranked.sort(key=lambda q:(-sum(q['actual_current_hits_by_view'].values()),q['osm_id']))
support=G['G']['support'];route=np.array(G['G']['J']['source_route_xy_m']);assert len(route)==417
tr=bpy.data.objects['trunk'];tv=coords(tr);selected=[];used=set()
for q in ranked:
 if len(selected)>=6:rejected.append({'osm_id':q['osm_id'],'reason':'six close-tree budget','hits':q['actual_current_hits_by_view']});continue
 x,y=q['osm_xy_m'];g=support(x,y);og=q['original_inferred_ground_z_m'];h=q['original_inferred_height_m'];rr=q['old_trunk_radius_m']
 near=np.flatnonzero((np.linalg.norm(tv[:,:2]-[x,y],axis=1)<max(.8,h*.04))&(tv[:,2]>og-.05)&(tv[:,2]<og+h*.68+.05));ts=[];seen=set()
 for i in near:
  if int(i)in seen:continue
  z=comp(tr,i);seen.update(z['vertices']);v=np.array(z['xyz_m'])
  if len(z['vertices'])!=10 or len(z['faces'])!=7:continue
  a,b=v[:,2].min(),v[:,2].max()
  if abs(a-og)>.003 or abs(b-a-h*.68)>.003:continue
  if np.linalg.norm(ring(v,a)-[x,y])>.002 or np.linalg.norm(ring(v,b)-[x,y])>.002:continue
  ts.append(z)
 if len(ts)!=1 or not g or abs(g[0]-og)>.40:rejected.append({'osm_id':q['osm_id'],'reason':'exact unique trunk or actual base support failed','trunks':len(ts),'old_ground':og,'actual_ground':g});continue
 foot=[]
 for k in range(8):
  a=k*math.tau/8;p=(x+rr*1.12*math.cos(a),y+rr*1.12*math.sin(a));gg=support(*p)
  if gg:foot.append([*p,*gg])
 rd=float(np.min(np.linalg.norm(route-[x,y],axis=1)))
 if len(foot)!=8 or max(r[2]for r in foot)-min(r[2]for r in foot)>.30 or rd<=rr+1:rejected.append({'osm_id':q['osm_id'],'reason':'actual footprint/route support failed','route_nearest_m':rd});continue
 # Mutual municipal location, distinct nearest margins and compatible declared
 # height, no exact species inferred from photo. Unmatched records remain generic only.
 d=np.linalg.norm(mxy-[x,y],axis=1);ii=np.argsort(d)[:2];rec=M[ii[0]];nearosm=np.linalg.norm(oxy-mxy[ii[0]],axis=1);oi=np.argsort(nearosm)[:2]
 mu=None
 if d[ii[0]]<2 and d[ii[1]]-d[ii[0]]>.5 and oi[0]==q['osm_index'] and nearosm[oi[1]]-nearosm[oi[0]]>.5:
  height=float(rec['hauteurenm']);circ=float(rec['circonferenceencm']);genre=rec.get('genre')
  explicit_ok=q['old_height_basis']!='OSM height'or(abs(height-q['old_source_height_m'])<=4 and .5<height/q['old_source_height_m']<2)
  mu={'id':rec.get('idbase'),'xyz_xy_m':mxy[ii[0]].tolist(),'source_distance_m':float(d[ii[0]]),'source_genus':genre,'source_species':rec.get('espece'),'source_height_m':height,'source_circumference_cm':circ,'source_declared_height_compatible':bool(explicit_ok),'source_genus_supported':genre in ('Platanus','Aesculus','Tilia','Styphnolobium','Acer','Prunus','Paulownia','Quercus','Carpinus','Fagus','Celtis')}
 leaf=q['leaf'];trunk=ts[0];assert not any((leaf['object'],i)in used for i in leaf['vertices'])and not any(('trunk',i)in used for i in trunk['vertices'])
 used.update((leaf['object'],i)for i in leaf['vertices']);used.update(('trunk',i)for i in trunk['vertices'])
 selected.append({**q,'trunk':trunk,'actual_ground_support_z_m':g[0],'actual_ground_object':g[1],'actual_footprint_support':foot,'actual_route_nearest_m':rd,'mutual_municipal_source':mu})
tot=sum(sum(q['actual_current_hits_by_view'].values())for q in selected)
gate=len(selected)>=2 and tot>=250
O={'source_CP97_selected':'2cf32e0841b017fa55452a94bc44db6203ecb47d','source_actual_raw_camera_hashes':H,'source_registry_git_blobs':files,'actual_current_sample_count':1857,'actual_first_hit_counts':[{'camera':k[0],'object':k[1],'count':v}for k,v in cnt.most_common()],'actual_old_mapped_candidates':len(candidates),'actual_close_visibility_qualified':len(ranked),'actual_selected':selected,'actual_qualified_tree_count':len(selected),'actual_combined_target_hits':tot,'actual_rejected':rejected,'actual_old_vertices_to_remove':len(used),'source_identity_relevance_gate':bool(gate),'rows':rows,'limits':'New close CP97 fixed and translated view exact old proxy identity/actual ground/route, not CP89 distal test. No tree placement. Municipal registry source height/genus/circumference and positions where mutual unique match, not precise measured crown/species confirmation. Source direct LiDAR canopy check and realistic representative scaled branch/leaf design separate. No existing selected measured/yew/proxy replacement affected.'}
with gzip.open(F/'close_palace_tree_native_identity_cp98.json.gz','wt')as f:json.dump(O,f,separators=(',',':'))
print('CP98 exact source gate',gate,'candidates',len(candidates),'selected',len(selected),'hits',tot,'count',cnt.most_common(15),flush=True)
print('selected',[(q['osm_id'],q['actual_current_hits_by_view'],q['osm_xy_m'],q['mutual_municipal_source'])for q in selected],flush=True)
