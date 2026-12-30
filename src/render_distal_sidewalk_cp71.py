"""CP71 isolated visible mapped sidewalk mineral, exact existing CP68 planar geometry.
No curb grade, source fence, lighting, southern sett, lawn or path change.
"""
import sys,pathlib,runpy,json,gzip,hashlib,argparse,math,collections,numpy as np
from mathutils import Vector
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof';P=argparse.ArgumentParser();P.add_argument('--render',action='store_true');P.add_argument('--camera',choices=('distal_basin','distal_basin_translate2m'),default='distal_basin');A=P.parse_args(sys.argv[sys.argv.index('--')+1:]if '--'in sys.argv else [])
sys.argv=[sys.argv[0],'--','--camera',A.camera];G=runpy.run_path(str(R/'src/render_distal_garden_fence_cp68.py'))
import bpy,terrace_cp2 as T
S=bpy.context.scene;dg=bpy.context.evaluated_depsgraph_get();J=json.load(gzip.open(D/'distal_sidewalk_clip_cp71.json.gz','rt'));Q=json.load(gzip.open(D/'distal_sidewalk_source_cp71.json.gz','rt'));K=json.load(gzip.open(F/'distal_road_identity_cp69.json.gz','rt'));name='IGN terrain, 25 m grid, ground datum at tower';o=bpy.data.objects[name];m=o.data
assert hashlib.sha256((D/'distal_sidewalk_source_cp71.json.gz').read_bytes()).hexdigest()==J['source_cp71_polygon_sha256'];assert hashlib.sha256((F/'distal_road_identity_cp69.json.gz').read_bytes()).hexdigest()==Q['source_actual_audit_sha256']
assert len(m.polygons)==J['prior_actual_cp68_expected_terrain_faces'];assert m.materials[0].name=='IGN open BD ORTHO aerial surface texture'
for f in J['whole_actual_faces']+J['split_actual_faces']:
 p=m.polygons[f['actual_cp68_face_id']];assert p.material_index==0;assert np.max(abs(np.array(f['xyz'])-np.array([list(m.vertices[i].co)for i in p.vertices])))<.00005
def ray(x,y,z=18):
 h,p,n,i,ob,M=S.ray_cast(dg,Vector((x,y,z)),Vector((0,0,-1)),distance=50);return(ob.original.name,float(p.z))if h else None
def same(a,b):return bool(a)==bool(b)and(not a or a[0]==b[0]and abs(a[1]-b[1])<.002)
physical=[(p,ray(*p))for p,h in G['physical']];assert len(physical)==154
route=G['route'];support_names=G['support_names']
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
for pos,r,h in G['anchors']:
 a=ray(pos.x,pos.y,pos.z+.5);assert a and a[0]==r['support_object'] and abs(a[1]-r['support_z_m'])<.002;anchors.append((pos,r,a))
# All existing fence and basin/path occlusion and frozen 912 old rays.
old=[]
for r in G['oldrays']:
 h,p,n,i,ob,M=S.ray_cast(dg,Vector(r['origin_m']),Vector(r['direction']),distance=3000);assert h
 old.append({**r,'cp68_actual_object':ob.original.name,'cp68_actual_face':i,'cp68_actual_xyz':list(p)})
fence=[]
for f in G['foot']:
 x,y=f['xy_m'];z=f['actual_center_z_m'];fence.append(((x,y,z+1.1),ray(x,y,z+1.1)))
for r in G['segment_pre']:
 x,y=r['xy_m'];z=r['rail_center_z_m'];fence.append(((x,y,z+.1),ray(x,y,z+.1)))
assert len(old)==912 and len(fence)==9+len(G['segment_pre'])
# Exact old geometry, per-loop normals/UV, and parent material.
nv=len(m.vertices);nf=len(m.polygons);vv=np.empty(nv*3,np.float32);m.vertices.foreach_get('co',vv);V=vv.reshape(-1,3);ll=np.empty(len(m.loops),np.int32);m.loops.foreach_get('vertex_index',ll);assert len(ll)==nf*3;FF=ll.reshape(-1,3);mats=np.empty(nf,np.int32);m.polygons.foreach_get('material_index',mats);smooth=np.empty(nf,np.bool_);m.polygons.foreach_get('use_smooth',smooth);cn=np.empty(nf*9,np.float32);m.corner_normals.foreach_get('vector',cn);CN=cn.reshape(nf,3,3)
# Source normal interpolation retained across a material-only boundary, not
# artificially flattened or reoriented. Exact original per-loop UV preserved.
base=bpy.data.materials['Mapped garden asphalt, scanned generic analogue'];assert base['pbr_scale_m']==2. and base['pbr_uv_name']=='World UV 2m'and m.uv_layers.get('World UV 2m');mat=base.copy();mat.name='CP71 mapped sidewalk CC0 fine aggregate 2m source-relative hue';nodes=[n for n in mat.node_tree.nodes if n.bl_idname=='ShaderNodeVectorMath'and n.operation=='MULTIPLY'];assert len(nodes)==1;nodes[0].inputs[1].default_value=J['candidate_scan_tint'];idx=len(m.materials)
whole=np.array([r['actual_cp68_face_id']for r in J['whole_actual_faces']],np.int32);cut=np.array([r['actual_cp68_face_id']for r in J['split_actual_faces']],np.int32);assert np.all(mats[whole]==0)and np.all(mats[cut]==0)and len(set(whole)&set(cut))==0
keep=np.ones(nf,bool);keep[cut]=False;oldkeep=np.flatnonzero(keep);near=np.unique(FF[cut]);lookup={tuple(np.round(V[i].astype(float),5)):int(i)for i in near};newverts=[];newfaces=[];parents=[];newmaterials=[];bary=[];maxpos=0.
for r in J['split_triangles']:
 j=r['actual_cp68_face_id'];a=V[FF[j]].astype(float);assert j in cut
 v=np.array(r['xyz']);w=np.linalg.solve(np.c_[a[:,:2],np.ones(3)].T,np.c_[v[:,:2],np.ones(3)].T).T;err=np.max(abs(w@a-v));maxpos=max(maxpos,float(err));assert err<.00004;assert np.min(w)>-.0001 and np.max(w)<1.0001
 f=[]
 for p in v:
  key=tuple(np.round(p,5));i=lookup.get(key)
  if i is None:i=nv+len(newverts);lookup[key]=i;newverts.append(p.tolist())
  f.append(i)
 assert len(set(f))==3
 newfaces.append(f);parents.append(j);newmaterials.append(idx if r['role']=='sidewalk'else mats[j]);bary.append(w)
VV=np.vstack([V,np.array(newverts,np.float32)]);NF=np.vstack([FF[keep],np.asarray(newfaces,np.int32)]);parents=np.array(parents);MAP=np.r_[oldkeep,parents];assert np.array_equal(VV[:nv],V)and np.array_equal(NF[:len(oldkeep)],FF[keep])
MM=mats.copy();MM[whole]=idx;MM2=np.r_[MM[keep],newmaterials].astype(np.int32);ns=np.r_[smooth[keep],smooth[parents]]
mesh=bpy.data.meshes.new(m.name+' CP71 exact planar mapped sidewalk material cut');mesh.from_pydata(VV.tolist(),[],NF.tolist());mesh.update()
for q in m.materials:mesh.materials.append(q)
mesh.materials.append(mat);mesh.polygons.foreach_set('material_index',MM2);mesh.polygons.foreach_set('use_smooth',ns)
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
assert all(same(h,ray(*p))for p,h in physical)
assert all(same(h,ray(*p))for p,h in fence)
after_route=[support(*q)for q in route];assert all(bool(a)==bool(b)and(not a or a[1]==b[1]and abs(a[0]-b[0])<.001)for a,b in zip(before_route,after_route))
for pos,r,h in anchors:
 assert same(h,ray(pos.x,pos.y,pos.z+.5))
 for z in(.25,.85,1.4):
  for j in range(8):
   t=j*math.tau/8;hit,*rest=S.ray_cast(dg,Vector((pos.x,pos.y,r['support_z_m']+z)),Vector((math.cos(t),math.sin(t),0)),distance=.24);assert not hit
# Exact source polygon classification and previous actual first hits.
ring=np.asarray(Q['source_sidewalk_roi_geojson']['coordinates'][0])
def inside(s,c):
 a=ring[:-1];b=ring[1:];k=(a[:,1]>c)!=(b[:,1]>c);aa=a[k];bb=b[k]
 return bool(np.sum(s<(bb[:,0]-aa[:,0])*(c-aa[:,1])/(bb[:,1]-aa[:,1])+aa[:,0])%2)
targets=set(whole)|set(cut);cnt=collections.Counter();maxerr=0.;rows=[]
for cam,doc in K['cameras'].items():
 for r in doc['pixels']:
  h,p,n,i,ob,M=S.ray_cast(dg,Vector(r['origin_m']),Vector(r['direction']),distance=3000)
  assert bool(h)==bool(r['object']),(cam,r)
  if not h:continue
  assert ob.original.name==r['object'];err=(p-Vector(r['hit_m'])).length;maxerr=max(maxerr,err);assert err<.002
  parent=int(MAP[i])if ob.original==o else i;assert parent==r['face'],(cam,r,parent)
  expected=ob.original==o and parent in targets and inside(*r['station_cross_m'])
  actual=ob.original==o and mesh.polygons[i].material_index==idx
  assert actual==expected,(cam,r,actual,expected)
  if actual:assert r['view_front']
  cnt[(cam,bool(actual))]+=1
  rows.append({'camera':cam,'pixel_xy':r['pixel_xy'],'actual_changed':bool(actual),'actual_parent_face_id':parent,'actual_xyz':list(p)})
oldcounts=collections.Counter()
for r in old:
 h,p,n,i,ob,M=S.ray_cast(dg,Vector(r['origin_m']),Vector(r['direction']),distance=3000);assert h and ob.original.name==r['cp68_actual_object'];err=(p-Vector(r['cp68_actual_xyz'])).length;assert err<.002
 parent=int(MAP[i])if ob.original==o else i;assert parent==r['cp68_actual_face']
 actual=ob.original==o and mesh.polygons[i].material_index==idx
 expected=ob.original==o and parent in targets and inside(*T.station(p[:2]))
 assert actual==expected
 oldcounts[(r['camera'],r['label'],bool(actual))]+=1
assert cnt[('distal_basin',True)]==1139 and cnt[('distal_basin_translate2m',True)]==1451,cnt
O={'actual_camera':A.camera,'actual_source_CP68_geometry_preserved':True,'actual_original_vertices_unchanged':nv,'actual_whole_faces_material_changed':len(whole),'actual_crossing_faces_replaced':len(cut),'actual_new_planar_triangles':len(newfaces),'actual_max_parent_plane_error_m':maxpos,'actual_max_UV_roundoff':maxuv,'actual_normal_preserved_p99_deg':float(np.quantile(angle,.99)),'actual_new_foreground_ray_hit_positions_unchanged_max_m':maxerr,'actual_new_foreground_ray_counts':[{'key':list(k),'count':v}for k,v in cnt.items()],'actual_old_912_first_hits_preserved_material_requalified_counts':[{'key':list(k),'count':v}for k,v in oldcounts.items()],'actual_154_basin_crest_controls':len(physical),'actual_fence_top_and_rail_probes_unchanged':len(fence),'actual_417_connector':len(route),'actual_2_supported_eye_clearance':len(anchors),'actual_foreground_classification':rows,'limits':J['limits']}
(F/f'scene_audit_{A.camera}_cp71.json').write_text(json.dumps(O,separators=(',',':'))+'\n');print({k:v for k,v in O.items()if k!='actual_foreground_classification'},flush=True)
if A.render:S.render.filepath=str(F/f'{A.camera}_day_raw_cp71.png');bpy.ops.render.render(write_still=True)
