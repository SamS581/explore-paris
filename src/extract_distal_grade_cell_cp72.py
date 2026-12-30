"""Read-only exact selected physical CP71/68 terrain and all coincident
incident faces in source cell. Parent approval required, no render.
"""
import sys,pathlib,runpy,json,gzip,hashlib,argparse
import numpy as np
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof';D=R/'data'
P=argparse.ArgumentParser();P.add_argument('--base',choices=('cp68','cp71'),default='cp71');A=P.parse_args(sys.argv[sys.argv.index('--')+1:]if '--'in sys.argv else [])
sys.argv=[sys.argv[0],'--','--camera','distal_basin'];G=runpy.run_path(str(R/'src'/('render_distal_sidewalk_cp71.py'if A.base=='cp71'else'render_distal_garden_fence_cp68.py')))
import bpy,terrace_cp2 as T
bounds=[180.,220.,12.,45.];out={}
nset=['IGN terrain, 25 m grid, ground datum at tower','paving','road','cp62_municipal_outer_crest','cp62_catch_water_visual','cp62_rounded_inner_lip','cp62_main_missing_distal_water_only','cp68_low_garden_post_footings','cp68_low_garden_fence_posts','cp68_low_garden_single_bar']
for name in nset:
 o=bpy.data.objects[name];m=o.data;assert not o.matrix_world.translation.length
 V=np.empty(len(m.vertices)*3,np.float32);m.vertices.foreach_get('co',V);V=V.reshape(-1,3);sc=(V[:,:2]-T.A)@np.array([T.U,T.V]).T
 isterrain=name.startswith('IGN terrain');extra=set();coincident={}
 if isterrain:
  assert all(p.loop_total==3 for p in m.polygons)
  ff=np.empty(len(m.loops),np.int32);m.loops.foreach_get('vertex_index',ff);ff=ff.reshape(-1,3)
  candidate=np.flatnonzero((sc[:,0]>=bounds[0])&(sc[:,0]<=bounds[1])&(sc[:,1]>=bounds[2])&(sc[:,1]<=bounds[3]))
  keys={tuple(np.round(V[i].astype(float),5))for i in candidate}
  for i,p in enumerate(V):
   k=tuple(np.round(p.astype(float),5))
   if k in keys:coincident.setdefault(k,[]).append(i)
  same=np.array([i for v in coincident.values()for i in v],np.int32);extra=set(np.flatnonzero(np.any(np.isin(ff,same),axis=1)).tolist())
 sel=[];uvs=[u.name for u in m.uv_layers]
 for p in m.polygons:
  ids=list(p.vertices);x=sc[ids]
  if p.index not in extra and(x[:,0].max()<bounds[0]or x[:,0].min()>bounds[1]or x[:,1].max()<bounds[2]or x[:,1].min()>bounds[3]):continue
  sel.append({'face_id':int(p.index),'vertex_ids':ids,'xyz':V[ids].tolist(),'material_index':int(p.material_index),'use_smooth':bool(p.use_smooth),'uv':{u.name:[list(u.data[i].uv)for i in p.loop_indices]for u in m.uv_layers}})
 out[name]={'total_vertices':len(V),'total_faces':len(m.polygons),'source_materials':[m.name for m in m.materials],'uv_names':uvs,'local_face_count':len(sel),'local_faces':sel,'exact_same_xyz_vertex_groups':[{'rounded_xyz_m':list(k),'ids':v}for k,v in coincident.items()]if isterrain else None,'all_coincident_incident_face_ids':sorted(extra)if isterrain else None}
 print(name,len(V),len(m.polygons),len(sel),flush=True)
O={'source_baseline':A.base,'actual_source_bounds_station_cross_m':bounds,'objects':out,'limits':'Actual selected physical scene indices, exact float32 original geometry and UV, all coincident XYZ vertex groups and all incident faces even outside source cell. Read-only no render; grade correction requires full incident source qualification and new camera/fence support verification.'}
raw=json.dumps(O,separators=(',',':')).encode();(D/f'actual_distal_grade_cell_geometry_{A.base}_cp72.json.gz').write_bytes(gzip.compress(raw,mtime=0));print('local extraction',len(raw),hashlib.sha256(raw).hexdigest(),flush=True)
