"""CP64 source-qualified exterior lawn: material only from exact CP62."""
import sys,pathlib,runpy,json,gzip,hashlib,struct,argparse,math,collections
import numpy as np
from mathutils import Vector
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
P=argparse.ArgumentParser();P.add_argument('--render',action='store_true');P.add_argument('--camera',choices=('distal_basin','distal_basin_translate2m'),default='distal_basin');A=P.parse_args(sys.argv[sys.argv.index('--')+1:]if '--'in sys.argv else [])
sys.argv=[sys.argv[0],'--','--camera',A.camera];runpy.run_path(str(R/'src/render_distal_basin_crescent_cp62.py'))
import bpy,terrace_cp2 as T
S=bpy.context.scene;Q=json.load(open(D/'distal_lawn_cp64.json'));J=json.load(gzip.open(F/'distal_exterior_identity_cp63.json.gz','rt'));o=bpy.data.objects[Q['terrain_name']];m=o.data
assert m.materials[0].name=='IGN open BD ORTHO aerial surface texture';grass=bpy.data.materials['Vegetated lawn, plausible diffuse color'];assert grass['pbr_scale_m']==2. and grass['pbr_uv_name']=='World UV 2m' and m.uv_layers.get('World UV 2m')
for i,v in Q['whole_frozen_source_faces'].items():
 f=m.polygons[int(i)];assert f.material_index==0 and np.max(abs(np.array([list(o.matrix_world@m.vertices[j].co)for j in f.vertices])-np.array(v)))<1e-4
# Whole source triangles only, entire candidate interior, no boundary cut.
ring=Q['candidate_ring_sc_m'];C=np.array(Q['exclusion_center_sc_m']);r=Q['exclusion_radius_m'];vv=np.empty(len(m.vertices)*3,np.float32);m.vertices.foreach_get('co',vv);V=vv.reshape(-1,3);ll=np.empty(len(m.loops),np.int32);m.loops.foreach_get('vertex_index',ll);assert len(ll)==len(m.polygons)*3;FF=ll.reshape(-1,3);orig=np.array([p.material_index for p in m.polygons]);sc=(V[:,:2]-T.A)@np.array([T.U,T.V]).T;tri=sc[FF];rv=np.array(ring)
pre=np.flatnonzero((orig==0)&(tri[:,:,0].min(1)>=rv[:,0].min())&(tri[:,:,0].max(1)<=rv[:,0].max())&(tri[:,:,1].min(1)>=rv[:,1].min())&(tri[:,:,1].max(1)<=rv[:,1].max()))
def inside(a):
 if not all(T.inpoly(tuple(q),ring) for q in [*a,a.mean(0),*(.5*(a+np.roll(a,1,axis=0)))]):return False
 for p,q in zip(a,np.roll(a,1,axis=0)):
  v=q-p;l=v@v
  if l==0:return False
  u=min(1,max(0,(C-p)@v/l))
  if np.linalg.norm(p+u*v-C)<r:return False
 return True
ids={int(i)for i in pre if inside(tri[i]) and m.polygons[i].normal.z>.78}
assert set(map(int,Q['whole_frozen_source_faces']))<=ids and not ids.intersection(Q['bright_control_face_ids'])
assert len(ids)>=185
def digest(x):
 h=hashlib.sha256()
 for v in x.vertices:h.update(struct.pack('<3f',*v.co))
 for p in x.polygons:h.update(struct.pack('<I',len(p.vertices)));h.update(struct.pack('<'+'I'*len(p.vertices),*p.vertices))
 for u in x.uv_layers:
  raw=np.empty(len(x.loops)*2,np.float32);u.data.foreach_get('uv',raw);h.update(raw.tobytes())
 return h.hexdigest()
H=digest(m);bindings={q.name:[k.name for k in q.data.materials]for q in S.objects if q.type=='MESH'and q!=o}
mat=grass.copy();mat.name='CP64 exterior lawn muted source-relative CC0 grass';nodes=[n for n in mat.node_tree.nodes if n.bl_idname=='ShaderNodeVectorMath' and n.operation=='MULTIPLY'];assert len(nodes)==1;nodes[0].inputs[1].default_value=Q['candidate_relative_tint'];mat['source_relative_only']=True;m.materials.append(mat);idx=len(m.materials)-1
for i in ids:m.polygons[i].material_index=idx
assert digest(m)==H
assert set(np.flatnonzero(np.array([p.material_index for p in m.polygons])!=orig))==ids
assert bindings=={q.name:[k.name for k in q.data.materials]for q in S.objects if q.type=='MESH'and q!=o}
bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get();selected=[];maxerr=0.
for k,c in J['cameras'].items():
 for r0 in c['records']:
  a=r0['actual_first'];h,p,n,i,ob,M=S.ray_cast(dg,Vector(r0['origin_m']),Vector(r0['direction']),distance=3000);assert h and ob.original.name==a['object']and i==a['face'];err=(p-Vector(a['hit_m'])).length;assert err<.002;maxerr=max(maxerr,err)
  if ob.original==o and i in ids:
   assert r0['label']=='right_black_strip' and not r0['control']
   selected.append({'camera':k,'pixel_xy':r0['pixel_xy'],'face':i})
assert len(selected)>=230,(len(selected),len(ids))
O={'actual_camera':A.camera,'actual_all_first_hits_unchanged':Q['all_frozen_rays'],'actual_max_hit_location_change_m':maxerr,'actual_geometry_uv_sha256':H,'actual_exact_audited_whole_face_matches':len(Q['whole_frozen_source_faces']),'actual_changed_whole_faces':sorted(ids),'actual_changed_whole_face_surface_area_m2':sum(m.polygons[i].area for i in ids),'selected_dark_rays':selected,'selected_dark_targets':len(selected),'selected_bright_controls':0,'other_mesh_material_binding_count_unchanged':len(bindings),'prior_cp62_all_physical_gates_passed':True,'actual_material_tint':Q['candidate_relative_tint'],'source_limits':Q['limits']}
(F/f'scene_audit_{A.camera}_cp64.json').write_text(json.dumps(O,indent=2)+'\n');print({k:v for k,v in O.items()if k not in ('actual_changed_whole_faces','selected_dark_rays')},flush=True)
if A.render:S.render.filepath=str(F/f'{A.camera}_day_raw_cp64.png');bpy.ops.render.render(write_still=True)
