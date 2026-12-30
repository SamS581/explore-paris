"""CP74 actual crossing material and bounded obsolete proxy clips.
Source seven held-confirmed paint stripes on existing CP73 terrain, no raised
decals; exact source crossing only. No broader road proxy removal/curb claim.
Actual full-heading preflight and separately matched normal-eye render.
"""
import sys,pathlib,runpy,json,gzip,hashlib,argparse,math,collections,numpy as np
from mathutils import Vector
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof';P=argparse.ArgumentParser();P.add_argument('--render',action='store_true');P.add_argument('--camera',choices=('distal_basin','distal_basin_translate2m'),default='distal_basin');A=P.parse_args(sys.argv[sys.argv.index('--')+1:]if '--'in sys.argv else [])
sys.argv=[sys.argv[0],'--','--camera',A.camera,'--eye','fixed'];G=runpy.run_path(str(R/'src/render_distal_basal_grade_cp73.py'))
import bpy,terrace_cp2 as T
S=bpy.context.scene;dg=bpy.context.evaluated_depsgraph_get();J=json.load(gzip.open(D/'outer_crosswalk_candidate_cp74.json.gz','rt'));Q=json.load(open(D/'outer_crosswalk_stripe_source_cp74.json'));name='IGN terrain, 25 m grid, ground datum at tower';o=bpy.data.objects[name];m=o.data
assert hashlib.sha256((D/'outer_crosswalk_stripe_source_cp74.json').read_bytes()).hexdigest()==J['source_polygon_sha256'];assert hashlib.sha256((D/'distal_root_grade_candidate_cp73.json').read_bytes()).hexdigest()==J['prior_cp73_candidate_sha256']
for f in J['terrain_whole_actual_faces']+J['terrain_split_actual_faces']:
 p=m.polygons[f['actual_cp73_face_id']];assert p.material_index==0;assert np.max(abs(np.array(f['actual_xyz'])-np.array([list(m.vertices[i].co)for i in p.vertices])))<.00005
region=np.array(Q['source_municipal_polygon_sc_m']);stripes=[np.array(r['candidate_source_clipped_band_polygon_sc_m'])for r in Q['training_2016_2020_peaks']if r['held_center_qualified']]
def inring(s,c,ring):
 a=ring[:-1];b=ring[1:];k=(a[:,1]>c)!=(b[:,1]>c);aa=a[k];bb=b[k]
 return bool(np.sum(s<(bb[:,0]-aa[:,0])*(c-aa[:,1])/(bb[:,1]-aa[:,1])+aa[:,0])%2)
def inside(s,c):return inring(s,c,region)
def paint(s,c):return any(inring(s,c,p)for p in stripes)
def edgedist(s,c,r):
 a=r[:-1];d=r[1:]-a;p=np.array([s,c]);t=np.clip(np.sum((p-a)*d,axis=1)/np.maximum(np.sum(d*d,axis=1),1e-12),0,1);return float(np.min(np.linalg.norm(a+t[:,None]*d-p,axis=1)))
def scenehit(origin,direction,distance=3000):
 h,p,n,i,ob,M=S.ray_cast(dg,Vector(origin),Vector(direction),distance=distance)
 if not h:return None
 ob=ob.original;f=ob.data.polygons[i];return {'object':ob.name,'face':int(i),'xyz':list(p),'normal':list(n),'material':ob.data.materials[f.material_index].name}
def ray(x,y,z=18):
 h=scenehit((x,y,z),(0,0,-1),distance=50);return (h['object'],h['xyz'][2])if h else None
def same(a,b):return bool(a)==bool(b)and(not a or a[0]==b[0]and abs(a[1]-b[1])<.002)
physical=[(p,ray(*p))for p,h in G['oldphysical']];assert len(physical)==154
route=G['route'];support_names=G['G']['support_names']
def support(x,y):
 a=[]
 for n in support_names:
  obj=bpy.data.objects.get(n)
  if obj:
   h,p,nn,i=obj.ray_cast(Vector((x,y,150)),Vector((0,0,-1)),distance=300)
   if h:a.append((float(p.z),n))
 return max(a)if a else None
before_route=[support(*q)for q in route];assert len(route)==417
anchors=[]
for r in G['eyes']:
 pos=Vector(r['requalified_1p65m_eye_xyz_m']);a=ray(pos.x,pos.y,pos.z+.5);assert a and a[0]==r['new_support']['object']and abs(a[1]-r['new_support']['z_m'])<.002;anchors.append((pos,r,a))
# Ground probes and complete azimuth observations before proxy clips.
held=[]
for r in J['independent_held_source_grade_records']:
 p=r['held_source_xyz'];h=scenehit((p[0],p[1],p[2]+1.2),(0,0,-1),distance=10);assert h;held.append({**r,'actual_old':h})
grid=[]
for s in np.arange(region[:,0].min()+.07,region[:,0].max(),.20):
 for c in np.arange(region[:,1].min()+.07,region[:,1].max(),.20):
  if not inside(s,c):continue
  q=T.xy(s,c);h=scenehit((*q,12),(0,0,-1),distance=20);assert h
  grid.append({'station_cross_m':[float(s),float(c)],'xy_m':list(q),'actual_old':h,'expected_paint':paint(s,c),'edge_boundary_distance_m':min(edgedist(s,c,region),min(edgedist(s,c,r)for r in stripes))})
rays=[]
for pos,r,h in anchors:
 for heading in range(0,360,15):
  a=math.radians(heading)
  for elevation in (-70,-55,-40,-25,-10,5,20):
   b=math.radians(elevation);d=(math.cos(b)*math.cos(a),math.cos(b)*math.sin(a),math.sin(b));x=scenehit(pos,d)
   rays.append({'camera':r['camera'],'heading_deg':heading,'elevation_deg':elevation,'origin_m':list(pos),'direction':list(d),'actual_old':x})
assert len(rays)==336 and len(held)==20
# Preserve original fixed forward source ray controls for no unrelated edit.
for r in G['oldrays']:
 rays.append({'camera':r['camera'],'old_fixed_source_pixel_xy':r['pixel_xy'],'origin_m':r['origin_m'],'direction':r['direction'],'actual_old':scenehit(r['origin_m'],r['direction'])})
assert len(rays)==336+4432
fence=[]
for r in G['newfoot']:
 x,y=r['xy_m'];z=r['new_actual_ground_z_m'];fence.append(((x,y,z+1.1),ray(x,y,z+1.1)))
for r in G['railprobes']:
 x,y=r['xy_m'];z=r['new_rail_center_m'];fence.append(((x,y,z+.1),ray(x,y,z+.1)))
# Exact old geometry, per-loop normals/UV, and parent material.
nv=len(m.vertices);nf=len(m.polygons);vv=np.empty(nv*3,np.float32);m.vertices.foreach_get('co',vv);V=vv.reshape(-1,3);ll=np.empty(len(m.loops),np.int32);m.loops.foreach_get('vertex_index',ll);assert len(ll)==nf*3;FF=ll.reshape(-1,3);mats=np.empty(nf,np.int32);m.polygons.foreach_get('material_index',mats);smooth=np.empty(nf,np.bool_);m.polygons.foreach_get('use_smooth',smooth);cn=np.empty(nf*9,np.float32);m.corner_normals.foreach_get('vector',cn);CN=cn.reshape(nf,3,3)
# Source normal interpolation retained across a material-only boundary, not
# artificially flattened or reoriented. Exact original per-loop UV preserved.
base=bpy.data.materials['Mapped garden asphalt, scanned generic analogue'];assert base['pbr_scale_m']==2. and base['pbr_uv_name']=='World UV 2m'and m.uv_layers.get('World UV 2m');mat=base.copy();mat.name='CP74 crossing source fine aggregate 2m';paintmat=base.copy();paintmat.name='CP74 source-confirmed weathered stripe paint';idx=len(m.materials);paintidx=idx+1
for x,tint in ((mat,J['candidate_base_scan_tint']),(paintmat,J['candidate_paint_scan_tint'])):
 nodes=[n for n in x.node_tree.nodes if n.bl_idname=='ShaderNodeVectorMath'and n.operation=='MULTIPLY'];assert len(nodes)==1;nodes[0].inputs[1].default_value=tint
whole=np.array([r['actual_cp73_face_id']for r in J['terrain_whole_actual_faces']],np.int32);cut=np.array([r['actual_cp73_face_id']for r in J['terrain_split_actual_faces']],np.int32);assert np.all(mats[whole]==0)and np.all(mats[cut]==0)and len(set(whole)&set(cut))==0
keep=np.ones(nf,bool);keep[cut]=False;oldkeep=np.flatnonzero(keep);near=np.unique(FF[cut]);lookup={tuple(np.round(V[i].astype(float),5)):int(i)for i in near};newverts=[];newfaces=[];parents=[];newmaterials=[];bary=[];maxpos=0.
for r in J['terrain_split_triangles']:
 j=r['actual_cp73_face_id'];a=V[FF[j]].astype(float);assert j in cut
 v=np.array(r['xyz']);w=np.linalg.solve(np.c_[a[:,:2],np.ones(3)].T,np.c_[v[:,:2],np.ones(3)].T).T;err=np.max(abs(w@a-v));maxpos=max(maxpos,float(err));assert err<.00004;assert np.min(w)>-.0001 and np.max(w)<1.0001
 f=[]
 for p in v:
  key=tuple(np.round(p,5));i=lookup.get(key)
  if i is None:i=nv+len(newverts);lookup[key]=i;newverts.append(p.tolist())
  f.append(i)
 assert len(set(f))==3
 newfaces.append(f);parents.append(j);newmaterials.append(paintidx if r['role']=='paint'else idx if r['role']=='fine_aggregate'else mats[j]);bary.append(w)
VV=np.vstack([V,np.array(newverts,np.float32)]);NF=np.vstack([FF[keep],np.asarray(newfaces,np.int32)]);parents=np.array(parents);MAP=np.r_[oldkeep,parents];assert np.array_equal(VV[:nv],V)and np.array_equal(NF[:len(oldkeep)],FF[keep])
MM=mats.copy();
for r in J['terrain_whole_actual_faces']:MM[r['actual_cp73_face_id']]=paintidx if r['role']=='paint'else idx
MM2=np.r_[MM[keep],newmaterials].astype(np.int32);ns=np.r_[smooth[keep],smooth[parents]]
mesh=bpy.data.meshes.new(m.name+' CP74 exact planar crossing paint subdivision');mesh.from_pydata(VV.tolist(),[],NF.tolist());mesh.update()
for q in m.materials:mesh.materials.append(q)
mesh.materials.append(mat);mesh.materials.append(paintmat);mesh.polygons.foreach_set('material_index',MM2);mesh.polygons.foreach_set('use_smooth',ns)
# Copy all exact old polygon UVs and interpolate parent UV to split vertices.
maxuv=0.
for u in m.uv_layers:
 raw=np.empty(nf*6,np.float32);u.data.foreach_get('uv',raw);UV=raw.reshape(nf,3,2);out=np.empty((len(NF),3,2),np.float32);out[:len(oldkeep)]=UV[keep]
 for j,(i,w)in enumerate(zip(parents,bary)):out[len(oldkeep)+j]=w@UV[i]
 layer=mesh.uv_layers.new(name=u.name);layer.data.foreach_set('uv',out.ravel());assert np.array_equal(out[:len(oldkeep)],UV[keep]);maxuv=max(maxuv,float(np.max(abs(out[len(oldkeep):]-np.array([w@UV[i]for i,w in zip(parents,bary)])))))
# For original edges retain old sharp flags; new planar split edges inherit
# original interpolated split normals. Normal encoding validated separately.
edge_attr=m.attributes.get('sharp_edge');oldsharp={}
if edge_attr:
 ev=np.empty(len(m.edges)*2,np.int32);m.edges.foreach_get('vertices',ev);ev=ev.reshape(-1,2);sh=np.empty(len(m.edges),np.bool_);edge_attr.data.foreach_get('value',sh);oldsharp={tuple(sorted(x)):bool(y)for x,y in zip(ev,sh)}
 if oldsharp:
  ev2=np.empty(len(mesh.edges)*2,np.int32);mesh.edges.foreach_get('vertices',ev2);ev2=ev2.reshape(-1,2);arr=np.array([oldsharp.get(tuple(sorted(x)),False)for x in ev2],np.bool_);at=mesh.attributes.get('sharp_edge')or mesh.attributes.new('sharp_edge','BOOLEAN','EDGE');at.data.foreach_set('value',arr)
nout=np.empty((len(NF),3,3),np.float32);nout[:len(oldkeep)]=CN[keep]
for j,(i,w)in enumerate(zip(parents,bary)):
 n=w@CN[i];n/=np.maximum(np.linalg.norm(n,axis=1)[:,None],1e-12);nout[len(oldkeep)+j]=n
try:mesh.normals_split_custom_set(nout.reshape(-1,3))
except TypeError:mesh.normals_split_custom_set(nout.reshape(-1,3).tolist())
mesh.update();actualn=np.empty(nout.size,np.float32);mesh.corner_normals.foreach_get('vector',actualn);actualn=actualn.reshape(-1,3);exp=nout.reshape(-1,3);cos=(actualn*exp).sum(1)/np.maximum(np.linalg.norm(actualn,axis=1)*np.linalg.norm(exp,axis=1),1e-9);angle=np.degrees(np.arccos(np.clip(cos,-1,1)));assert np.quantile(angle,.99)<.4 and np.max(angle)<5.,(np.quantile(angle,.99),np.max(angle))
o.data=mesh;bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get()
# Exact planar removal of qualified source crossing intersection of old
# proxy faces only. Preserve every old outside face and old loop attributes.
proxy_maps={};proxy_summary=[]
for obname in ('paving','road'):
 ob=bpy.data.objects[obname];m0=ob.data;records=[r for r in J['exact_proxy_face_clips']if r['object']==obname];remove={r['face_id']for r in records};assert records
 V0=np.empty(len(m0.vertices)*3,np.float32);m0.vertices.foreach_get('co',V0);V0=V0.reshape(-1,3);faces0=[tuple(p.vertices)for p in m0.polygons];loops0=[list(p.loop_indices)for p in m0.polygons];mat0=[p.material_index for p in m0.polygons];smooth0=[p.use_smooth for p in m0.polygons]
 N0=np.empty(len(m0.loops)*3,np.float32);m0.corner_normals.foreach_get('vector',N0);N0=N0.reshape(-1,3)
 uvs=[]
 for u in m0.uv_layers:
  a=np.empty(len(m0.loops)*2,np.float32);u.data.foreach_get('uv',a);uvs.append((u.name,a.reshape(-1,2)))
 keep=[i for i in range(len(faces0))if i not in remove];VV0=V0.tolist();oldlookup={tuple(np.round(v.astype(float),5)):i for i,v in enumerate(V0)};faces=[faces0[i]for i in keep];maps=list(keep);mm=[mat0[i]for i in keep];ss=[smooth0[i]for i in keep];nn=[v for i in keep for v in N0[loops0[i]]];uvout=[[v for i in keep for v in a[loops0[i]]]for _,a in uvs]
 removedarea=0.;resarea=0.
 for r in records:
  i=r['face_id'];p=np.array(r['old_exact_xyz']);assert tuple(r['old_vertex_ids'])==faces0[i]and np.array_equal(V0[list(faces0[i])],p.astype(np.float32))and mat0[i]==r['old_material_index']
  A0=np.c_[p[:,:2],np.ones(len(p))];cw=np.linalg.lstsq(A0,p[:,2],rcond=None)[0];assert np.max(abs(A0@cw-p[:,2]))<.00005
  # Existing planar quad UV must be affine to preserve exact old UV on
  # arbitrary residual triangulation. Reject non-affine; no guessed UV.
  uvcoef=[]
  for _,a in uvs:
   b=a[loops0[i]].astype(float);coef=np.linalg.lstsq(A0,b,rcond=None)[0];assert np.max(abs(A0@coef-b))<.00005,(obname,i,'non-affine UV');uvcoef.append(coef)
  b=N0[loops0[i]].astype(float);ncoef=np.linalg.lstsq(A0,b,rcond=None)[0];assert np.max(abs(A0@ncoef-b))<.005,(obname,i,'non-affine normals')
  for vv in r['outside_residual_triangles_xyz']:
   v=np.array(vv);A1=np.c_[v[:,:2],np.ones(3)];assert np.max(abs(A1@cw-v[:,2]))<.00005
   f=[]
   for x in v:
    k=tuple(np.round(x,5));j=oldlookup.get(k)
    if j is None:j=len(VV0);oldlookup[k]=j;VV0.append(x.tolist())
    f.append(j)
   assert len(set(f))==3;faces.append(tuple(f));maps.append(i);mm.append(mat0[i]);ss.append(smooth0[i]);n=A1@ncoef;n/=np.maximum(np.linalg.norm(n,axis=1)[:,None],1e-12);nn.extend(n.tolist())
   for a,c in zip(uvout,uvcoef):a.extend((A1@c).tolist())
  removedarea+=r['exact_crossing_area_removed_m2'];resarea+=r['outside_proxy_residual_area_m2']
 new=bpy.data.meshes.new(m0.name+' CP74 exact source crossing proxy clip');new.from_pydata(VV0,[],faces);new.update();assert len(new.polygons)==len(faces)
 for m1 in m0.materials:new.materials.append(m1)
 for i,p in enumerate(new.polygons):assert tuple(p.vertices)==tuple(faces[i]);p.material_index=mm[i];p.use_smooth=ss[i]
 for (n,a),out0 in zip(uvs,uvout):
  u=new.uv_layers.new(name=n);arr=np.asarray(out0,dtype=np.float32);u.data.foreach_set('uv',arr.ravel())
 try:new.normals_split_custom_set(np.asarray(nn,dtype=np.float32))
 except TypeError:new.normals_split_custom_set(np.asarray(nn,dtype=np.float32).tolist())
 new.update();ob.data=new;proxy_maps[obname]=maps;proxy_summary.append({'object':obname,'exact_old_faces_clipped':sorted(remove),'unchanged_old_faces':len(keep),'new_exact_residual_faces':len(faces)-len(keep),'removed_crossing_area_m2':removedarea,'outside_residual_area_m2':resarea})
bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get()
# Actual source grade and all physical supports.
assert all(same(h,ray(*p))for p,h in physical)
after_route=[support(*q)for q in route];assert all(bool(a)==bool(b)and(not a or a[1]==b[1]and abs(a[0]-b[0])<.001)for a,b in zip(before_route,after_route))
assert all(same(h,ray(*p))for p,h in fence)
for pos,r,h in anchors:
 assert same(h,ray(pos.x,pos.y,pos.z+.5))
 for z in(.25,.85,1.4):
  for j in range(8):
   t=j*math.tau/8;hit,*rest=S.ray_cast(dg,Vector((pos.x,pos.y,r['new_support']['z_m']+z)),Vector((math.cos(t),math.sin(t),0)),distance=.24);assert not hit
for r in held:
 p=r['held_source_xyz'];h=scenehit((p[0],p[1],p[2]+1.2),(0,0,-1),distance=10);assert h and h['object']==name;r['actual_new']=h
e0=np.array([abs(r['actual_old']['xyz'][2]-r['held_source_xyz'][2])for r in held]);e1=np.array([abs(r['actual_new']['xyz'][2]-r['held_source_xyz'][2])for r in held]);assert np.median(e1)<np.median(e0)+.02 and np.quantile(e1,.9)<np.quantile(e0,.9)+.02 and max(e1-e0)<.15
# Exact source crossing grid: no residual old proxy first hits or actual
# proxy object rays anywhere within sampled source crossing.
cnt=collections.Counter();nearboundary=0
for r in grid:
 q=r['xy_m'];h=scenehit((*q,12),(0,0,-1),distance=20);assert h and h['object']==name,(r,h)
 r['actual_new']=h
 for n in ('paving','road'):
  ob=bpy.data.objects[n];ph,*rest=ob.ray_cast(Vector((*q,12)),Vector((0,0,-1)),distance=20);assert not ph or r['edge_boundary_distance_m']<.002,(r,n)
 mname=h['material'];ispaint=mname.startswith('CP74 source-confirmed');isbase=mname.startswith('CP74 crossing source')
 if r['edge_boundary_distance_m']>.002:
  assert ispaint==r['expected_paint'] and(ispaint or isbase or mname.startswith('CP71 mapped sidewalk')),(r,h)
 else:nearboundary+=1
 cnt[mname]+=1
# Whole local headings + old fixed source controls. Geometry change allowed
# only from source crossing removal of exact proxy, not arbitrary unrelated.
raycounts=collections.Counter();changed=[]
for r in rays:
 h=scenehit(r['origin_m'],r['direction']);old=r['actual_old'];status='unchanged'
 if not old or not h:assert bool(old)==bool(h),(r,h)
 elif old['object']!=h['object'] or (Vector(old['xyz'])-Vector(h['xyz'])).length>.002:
  sc=T.station(old['xyz'][:2]);assert old['object']in proxy_maps and inside(*sc) and h['object']==name,(r,h);status='qualified_crossing_proxy_removed'
 elif old['material']!=h['material']:
  sc=T.station(h['xyz'][:2]);assert h['object']==name and inside(*sc),(r,h);status='source_crossing_material_only'
 if status!='unchanged':changed.append({**r,'actual_new':h,'status':status})
 raycounts[(r['camera'],'whole_headings'if 'heading_deg'in r else'old_fixed_source_rays',status)]+=1
# Dedicated crossing camera: exact requalified supported eye, gaze along
# source crossing, both baseline and candidate use these same XYZ/rotation.
i=0 if A.camera=='distal_basin'else 1;pos=anchors[i][0];target=Vector((*T.xy(192.2,38.6),4.15));S.camera.location=pos;S.camera.rotation_euler=(target-pos).to_track_quat('-Z','Y').to_euler()
O={'actual_camera':A.camera,'actual_source_crossing_camera_xyz':list(S.camera.location),'actual_source_crossing_camera_rotation':list(S.camera.rotation_euler),'actual_camera_target_xyz':list(target),'actual_new_terrain_vertices':len(newverts),'actual_split_faces':len(cut),'actual_new_planar_triangles':len(newfaces),'actual_max_plane_error_m':maxpos,'actual_uv_roundoff':maxuv,'actual_normal_preserved_p99_deg':float(np.quantile(angle,.99)),'actual_proxy_exact_clips':proxy_summary,'actual_held_source_grade_count':len(held),'actual_held_old_median_p90_m':np.quantile(e0,[.5,.9]).tolist(),'actual_held_new_median_p90_m':np.quantile(e1,[.5,.9]).tolist(),'actual_held_source_records':held,'actual_crossing_grid_count':len(grid),'actual_material_grid_counts':dict(cnt),'actual_grid_near_edge_roundoff_count':nearboundary,'actual_crossing_grid_records':grid,'actual_154_basin_crest_unchanged':len(physical),'actual_417_connector_unchanged':len(route),'actual_fence_probes_unchanged':len(fence),'actual_two_requalified_eye_supports_unchanged':len(anchors),'actual_full_heading_and_old_fixed_ray_counts':[{'key':list(k),'count':v}for k,v in raycounts.items()],'actual_changed_rays':changed,'limits':J['limits']}
(F/f'scene_audit_{A.camera}_crosswalk_cp74.json').write_text(json.dumps(O,separators=(',',':'))+'\n');print({k:v for k,v in O.items()if k not in ('actual_crossing_grid_records','actual_changed_rays','actual_held_source_records')},flush=True)
if A.render:S.render.filepath=str(F/f'{A.camera}_crosswalk_day_raw_cp74.png');bpy.ops.render.render(write_still=True)
