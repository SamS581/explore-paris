"""CP67 exact mapped exterior lawn material split on CP66 source grade.
No changes to physical surface, camera, illumination, or unrelated materials.
"""
import sys,pathlib,runpy,json,gzip,hashlib,argparse,math,collections,numpy as np
from mathutils import Vector
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof';P=argparse.ArgumentParser();P.add_argument('--render',action='store_true');P.add_argument('--camera',choices=('distal_basin','distal_basin_translate2m'),default='distal_basin');A=P.parse_args(sys.argv[sys.argv.index('--')+1:]if '--'in sys.argv else [])
sys.argv=[sys.argv[0],'--','--camera',A.camera];G=runpy.run_path(str(R/'src/render_distal_vertex_grade_cp66.py'))
import bpy,terrace_cp2 as T
S=bpy.context.scene;dg=bpy.context.evaluated_depsgraph_get();J=json.load(gzip.open(D/'corrected_lawn_material_clip_cp67.json.gz','rt'));C=json.load(open(D/'distal_vertex_grade_cp66.json'));Q=json.load(gzip.open(D/'actual_distal_exterior_geometry_cp65.json.gz','rt'));K=json.load(gzip.open(F/'distal_exterior_identity_cp63.json.gz','rt'));name='IGN terrain, 25 m grid, ground datum at tower';o=bpy.data.objects[name];m=o.data
assert hashlib.sha256((D/'actual_distal_exterior_geometry_cp65.json.gz').read_bytes()).hexdigest()==J['exact_cp62_mesh_snapshot_sha256']
assert (len(m.vertices),len(m.polygons))==(J['source_total_vertices'],J['source_total_faces'])
assert m.materials[0].name=='IGN open BD ORTHO aerial surface texture'
for f in Q['objects'][name]['local_faces']:
 i=f['face_id'];p=m.polygons[i];assert list(p.vertices)==f['vertex_ids']and p.material_index==f['material_index'];v=np.array(C['candidate_face_xyz'].get(str(i),f['xyz']));assert np.max(abs(v-np.array([list(m.vertices[j].co)for j in p.vertices])))<.00003
# Capture unmodified physical gates. CP66 already validated all these; repeat
# after exact material subdivision. Keep route/eye physical support invariant.
def ray(x,y,z=18):
 h,p,n,i,ob,M=S.ray_cast(dg,Vector((x,y,z)),Vector((0,0,-1)),distance=50);return(ob.original.name,float(p.z))if h else None
def same(a,b):return bool(a)==bool(b)and(not a or a[0]==b[0]and abs(a[1]-b[1])<.002)
physical=[(p,ray(*p))for p,h in G['frozen_physical']];assert len(physical)==154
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
for pos,r,h in G['camera_anchors']:
 a=ray(pos.x,pos.y,pos.z+.5);assert a and a[0]==r['support_object'] and abs(a[1]-r['support_z_m'])<.002;anchors.append((pos,r,a))
# Exact old geometry, per-loop normals/UV, and parent material.
nv=len(m.vertices);nf=len(m.polygons);vv=np.empty(nv*3,np.float32);m.vertices.foreach_get('co',vv);V=vv.reshape(-1,3);ll=np.empty(len(m.loops),np.int32);m.loops.foreach_get('vertex_index',ll);assert len(ll)==nf*3;FF=ll.reshape(-1,3);mats=np.empty(nf,np.int32);m.polygons.foreach_get('material_index',mats);smooth=np.empty(nf,np.bool_);m.polygons.foreach_get('use_smooth',smooth);cn=np.empty(nf*9,np.float32);m.corner_normals.foreach_get('vector',cn);CN=cn.reshape(nf,3,3)
# Source normal interpolation retained across a material-only boundary, not
# artificially flattened or reoriented. Exact original per-loop UV preserved.
grass=bpy.data.materials['Vegetated lawn, plausible diffuse color'];assert grass['pbr_scale_m']==2. and grass['pbr_uv_name']=='World UV 2m'and m.uv_layers.get('World UV 2m');mat=grass.copy();mat.name='CP67 muted source exterior lawn, CC0 2m';nodes=[n for n in mat.node_tree.nodes if n.bl_idname=='ShaderNodeVectorMath'and n.operation=='MULTIPLY'];assert len(nodes)==1;nodes[0].inputs[1].default_value=J['material_source']['frozen_cp64_tint'];idx=len(m.materials)
whole=np.array(J['whole_face_ids'],np.int32);cut=np.array(J['split_face_ids'],np.int32);assert np.all(mats[whole]==0)and np.all(mats[cut]==0)and len(set(whole)&set(cut))==0
keep=np.ones(nf,bool);keep[cut]=False;oldkeep=np.flatnonzero(keep);near=np.unique(FF[cut]);lookup={tuple(np.round(V[i].astype(float),5)):int(i)for i in near};newverts=[];newfaces=[];parents=[];newmaterials=[];bary=[];maxpos=0.
for r in J['split_triangles']:
 j=r['parent_face_id'];a=V[FF[j]].astype(float);assert j in cut
 v=np.array(r['xyz']);w=np.linalg.solve(np.c_[a[:,:2],np.ones(3)].T,np.c_[v[:,:2],np.ones(3)].T).T;err=np.max(abs(w@a-v));maxpos=max(maxpos,float(err));assert err<.00004;assert np.min(w)>-.0001 and np.max(w)<1.0001
 f=[]
 for p in v:
  key=tuple(np.round(p,5));i=lookup.get(key)
  if i is None:i=nv+len(newverts);lookup[key]=i;newverts.append(p.tolist())
  f.append(i)
 assert len(set(f))==3
 newfaces.append(f);parents.append(j);newmaterials.append(idx if r['role']=='lawn'else mats[j]);bary.append(w)
VV=np.vstack([V,np.array(newverts,np.float32)]);NF=np.vstack([FF[keep],np.asarray(newfaces,np.int32)]);parents=np.array(parents);MAP=np.r_[oldkeep,parents];assert np.array_equal(VV[:nv],V)and np.array_equal(NF[:len(oldkeep)],FF[keep])
MM=mats.copy();MM[whole]=idx;MM2=np.r_[MM[keep],newmaterials].astype(np.int32);ns=np.r_[smooth[keep],smooth[parents]]
mesh=bpy.data.meshes.new(m.name+' CP67 exact planar lawn material cut');mesh.from_pydata(VV.tolist(),[],NF.tolist());mesh.update()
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
after_route=[support(*q)for q in route];assert all(bool(a)==bool(b)and(not a or a[1]==b[1]and abs(a[0]-b[0])<.001)for a,b in zip(before_route,after_route))
for pos,r,h in anchors:
 assert same(h,ray(pos.x,pos.y,pos.z+.5))
 for z in(.25,.85,1.4):
  for j in range(8):
   t=j*math.tau/8;hit,*rest=S.ray_cast(dg,Vector((pos.x,pos.y,r['support_z_m']+z)),Vector((math.cos(t),math.sin(t),0)),distance=.24);assert not hit
# Recheck actual all 912 first-hit geometry and requalify material by true
# source region, not previous bright-pixel heuristic. Parent face can be
# split/reindexed, original source triangle ID retained by explicit map.
Frozen={(key,tuple(r['pixel_xy'])):r for key,c in K['cameras'].items()for r in c['records']}
count=collections.Counter();maxerr=0.;parent_mismatches=[]
for r in J['frozen_source_ray_classification']:
 key=(r['camera'],tuple(r['pixel_xy']));a=Frozen[key];h,p,n,i,ob,M=S.ray_cast(dg,Vector(a['origin_m']),Vector(a['direction']),distance=3000);assert h and ob.original.name==r['actual_object'];err=(p-Vector(r['actual_xyz'])).length;assert err<.002,(key,err);maxerr=max(maxerr,err)
 actualmat=False
 if ob.original==o:
  parent=int(MAP[i]);actualmat=mesh.polygons[i].material_index==idx
  if parent!=r['original_face_id']:parent_mismatches.append({'key':key,'expected_parent':r['original_face_id'],'actual_parent':parent,'position_delta_m':err})
 assert actualmat==r['candidate_lawn'],(key,actualmat,r['candidate_lawn'],r['source_boundary_distance_m'])
 count[(r['camera'],r['label'],actualmat)]+=1
assert len(Frozen)==912 and not parent_mismatches,parent_mismatches
actual_changed=sum(n for k,n in count.items()if k[2]);assert actual_changed==356
O={'actual_camera':A.camera,'actual_source_complete_CP66_geometry_preserved':True,'actual_prior_original_vertices_unchanged':nv,'actual_new_split_vertices':len(newverts),'actual_whole_faces_material_changed':len(whole),'actual_original_crossing_faces_replaced':len(cut),'actual_new_planar_triangles':len(newfaces),'actual_max_parent_plane_position_error_m':maxpos,'actual_max_split_UV_interpolation_roundoff':maxuv,'actual_original_normals_preserved_p99_angle_deg':float(np.quantile(angle,.99)),'actual_max_normal_encoding_angle_deg':float(max(angle)),'actual_912_original_hit_positions_unchanged_max_m':maxerr,'actual_original_parent_face_map_exact':True,'actual_source_lawn_changes':actual_changed,'actual_source_requalified_bright_lawn_controls':sum(n for k,n in count.items()if k[2]and 'control'in k[1]),'actual_counts':[{'key':list(k),'count':v}for k,v in count.items()],'actual_154_catch_crest_controls_unchanged':len(physical),'actual_417_connector_unchanged':len(route),'actual_2_camera_anchors_clear':len(anchors),'limits':J['limits']}
(F/f'scene_audit_{A.camera}_cp67.json').write_text(json.dumps(O,indent=2)+'\n');print(O,flush=True)
if A.render:S.render.filepath=str(F/f'{A.camera}_day_raw_cp67.png');bpy.ops.render.render(write_still=True)
