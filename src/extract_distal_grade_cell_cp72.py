"""Read-only exact selected physical CP71/68 terrain snapshot.
Capture original pre-material CP66 parent mesh and all coincident+incident
faces plus every final descendant. Do not deform planar material T-junctions
independently. Parent approval required; no render or candidate mutation.
"""
import sys,pathlib,runpy,json,gzip,hashlib,argparse
import numpy as np
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof';D=R/'data'
P=argparse.ArgumentParser();P.add_argument('--base',choices=('cp68','cp71'),default='cp71');A=P.parse_args(sys.argv[sys.argv.index('--')+1:]if '--'in sys.argv else [])
sys.argv=[sys.argv[0],'--','--camera','distal_basin'];G=runpy.run_path(str(R/'src'/('render_distal_sidewalk_cp71.py'if A.base=='cp71'else'render_distal_garden_fence_cp68.py')))
import bpy,terrace_cp2 as T
bounds=np.array([180.,220.,12.,45.]);out={};arrays={}
# CP67 namespace preserves exact source terrain arrays as read from CP66
# before any material-only subdividing. Each descendant carries explicit
# source parent index in CP67/CP71 verified material-cut code.
cp67=G['G']['G']if A.base=='cp71'else G['G'];rootV=cp67['V'];rootFF=cp67['FF'];map67=cp67['MAP']
name='IGN terrain, 25 m grid, ground datum at tower';o=bpy.data.objects[name];m=o.data;assert not o.matrix_world.translation.length
V=np.empty(len(m.vertices)*3,np.float32);m.vertices.foreach_get('co',V);V=V.reshape(-1,3)
ff=np.empty(len(m.loops),np.int32);m.loops.foreach_get('vertex_index',ff);ff=ff.reshape(-1,3);assert len(m.polygons)==len(ff)
map71=G['MAP']if A.base=='cp71'else np.arange(len(ff),dtype=np.int32);assert len(map71)==len(ff)
parmap=map67[map71];assert np.array_equal(V[:len(rootV)],rootV) # same geometry, pre-material vertices
rc=(rootV[:,:2]-T.A)@np.array([T.U,T.V]).T
candidate=np.flatnonzero((rc[:,0]>=bounds[0])&(rc[:,0]<=bounds[1])&(rc[:,1]>=bounds[2])&(rc[:,1]<=bounds[3]))
keys={tuple(np.round(rootV[i].astype(float),5))for i in candidate};groups={}
for i,p in enumerate(rootV):
 k=tuple(np.round(p.astype(float),5))
 if k in keys:groups.setdefault(k,[]).append(i)
same=np.array([i for v in groups.values()for i in v],np.int32);incident=np.flatnonzero(np.any(np.isin(rootFF,same),axis=1));fc=rc[rootFF];a=fc.min(axis=1);b=fc.max(axis=1);boxfaces=np.flatnonzero((b[:,0]>=bounds[0])&(a[:,0]<=bounds[1])&(b[:,1]>=bounds[2])&(a[:,1]<=bounds[3]))
rootids=np.union1d(incident,boxfaces);finalids=np.flatnonzero(np.isin(parmap,rootids));assert len(finalids)>=len(rootids)
root_groups=[v for k,v in sorted(groups.items())];offset=np.r_[0,np.cumsum([len(x)for x in root_groups])];gid=np.array([i for v in root_groups for i in v],np.int32)
arrays.update({'root_face_ids':rootids.astype(np.int32),'root_face_vertex_ids':rootFF[rootids],'root_face_xyz':rootV[rootFF[rootids]],'root_coincident_group_vertex_ids':gid,'root_coincident_group_offsets':offset.astype(np.int32),'root_all_coincident_incident_face_ids':incident.astype(np.int32),'final_face_ids':finalids.astype(np.int32),'final_face_vertex_ids':ff[finalids],'final_face_xyz':V[ff[finalids]],'final_face_root_parent_ids':parmap[finalids].astype(np.int32)})
mi=np.empty(len(ff),np.int32);m.polygons.foreach_get('material_index',mi);sm=np.empty(len(ff),np.bool_);m.polygons.foreach_get('use_smooth',sm);cn=np.empty(len(ff)*9,np.float32);m.corner_normals.foreach_get('vector',cn)
arrays['final_face_material_index']=mi[finalids];arrays['final_face_use_smooth']=sm[finalids];arrays['final_face_corner_normals']=cn.reshape(-1,3,3)[finalids]
uvnames=[]
for j,u in enumerate(m.uv_layers):
 raw=np.empty(len(ff)*6,np.float32);u.data.foreach_get('uv',raw);arrays[f'final_uv_{j}']=raw.reshape(-1,3,2)[finalids];uvnames.append(u.name)
# Verify complete root descendants, parent XY containment and near-plane
# reinterpolation later only for grade-qualified roots. Preserve all exact
# arrays, no welding or vertex movement during this snapshot.
assert len(np.unique(parmap[finalids]))==len(rootids)
out['terrain']={'original_root_vertices':len(rootV),'original_root_faces':len(rootFF),'final_vertices':len(V),'final_faces':len(ff),'local_root_faces':len(rootids),'all_exact_coincident_incident_faces':len(incident),'root_coincident_groups':len(root_groups),'all_final_descendants':len(finalids),'source_materials':[m.name for m in m.materials],'uv_names':uvnames}
print('terrain',out['terrain'],flush=True)
nset=['paving','road','cp62_municipal_outer_crest','cp62_catch_water_visual','cp62_rounded_inner_lip','cp62_main_missing_distal_water_only','cp68_low_garden_post_footings','cp68_low_garden_fence_posts','cp68_low_garden_single_bar']
for name in nset:
 o=bpy.data.objects[name];m=o.data;assert not o.matrix_world.translation.length
 V=np.empty(len(m.vertices)*3,np.float32);m.vertices.foreach_get('co',V);V=V.reshape(-1,3);sc=(V[:,:2]-T.A)@np.array([T.U,T.V]).T
 sel=[]
 for p in m.polygons:
  ids=list(p.vertices);x=sc[ids]
  if x[:,0].max()<bounds[0]or x[:,0].min()>bounds[1]or x[:,1].max()<bounds[2]or x[:,1].min()>bounds[3]:continue
  sel.append({'face_id':int(p.index),'vertex_ids':ids,'xyz':V[ids].tolist(),'material_index':int(p.material_index),'use_smooth':bool(p.use_smooth)})
 out[name]={'total_vertices':len(V),'total_faces':len(m.polygons),'source_materials':[m.name for m in m.materials],'local_face_count':len(sel),'local_faces':sel}
 print(name,len(V),len(m.polygons),len(sel),flush=True)
src=D/f'actual_distal_grade_cell_mesh_{A.base}_cp72.npz';np.savez_compressed(src,**arrays)
O={'source_baseline':A.base,'actual_source_bounds_station_cross_m':bounds.tolist(),'terrain_npz_sha256':hashlib.sha256(src.read_bytes()).hexdigest(),'objects':out,'limits':'Read-only actual original pre-material CP66 source mesh, all exact coincident vertex groups and all incident faces, every CP67/71 material-split descendant and root parent IDs, exact final XY/Z/UV/material/normal arrays. No actual grade mutation/render. Grade changes only root source vertices, all descendants recomputed barycentrically; independent physical source and seam/route/fence gates required.'}
raw=json.dumps(O,separators=(',',':')).encode();(D/f'actual_distal_grade_cell_geometry_{A.base}_cp72.json.gz').write_bytes(gzip.compress(raw,mtime=0));print('local extraction',len(raw),hashlib.sha256(raw).hexdigest(),flush=True)
