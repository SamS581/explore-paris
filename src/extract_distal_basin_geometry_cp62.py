"""Read-only exact CP61 local terrain/old pool geometry snapshot. No render or scene mutation."""
import sys,pathlib,runpy,json,gzip,hashlib
import numpy as np
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof';D=R/'data'
sys.argv=[sys.argv[0],'--','--camera','distal_basin'];runpy.run_path(str(R/'src/audit_distal_basin_cp62.py'))
import bpy,terrace_cp2 as T
q=json.load(open(D/'distal_basin_fit_cp62.json'));bounds=[177.0,199.6,-24,20];out={};nset=['IGN terrain, 25 m grid, ground datum at tower','limestone','stone_light','basin','basin_bottom','paving','road']
for name in nset:
 o=bpy.data.objects[name];m=o.data;assert not o.matrix_world.translation.length
 V=np.empty(len(m.vertices)*3,np.float32);m.vertices.foreach_get('co',V);V=V.reshape(-1,3);sc=(V[:,:2]-T.A)@np.array([T.U,T.V]).T
 sel=[];uvs=[u.name for u in m.uv_layers]
 for p in m.polygons:
  ids=list(p.vertices);x=sc[ids]
  if x[:,0].max()<bounds[0]or x[:,0].min()>bounds[1]or x[:,1].max()<bounds[2]or x[:,1].min()>bounds[3]:continue
  sel.append({'face_id':int(p.index),'vertex_ids':ids,'xyz':V[ids].tolist(),'material_index':int(p.material_index),'use_smooth':bool(p.use_smooth),'uv':{u.name:[list(u.data[i].uv)for i in p.loop_indices]for u in m.uv_layers}})
 out[name]={'total_vertices':len(V),'total_faces':len(m.polygons),'source_materials':[m.name for m in m.materials],'uv_names':uvs,'local_face_count':len(sel),'local_faces':sel}
 print(name,len(V),len(m.polygons),len(sel),flush=True)
O={'source_baseline_cp61':q['baseline_cp61'],'source_fit':'data/distal_basin_fit_cp62.json','local_bounds_station_cross_m':bounds,'objects':out,'limits':'Actual original source mesh indices, vertices, UV, smooth, material for locally intersecting triangles/quads, no mutation. Bbox is only search domain; precise plan/height clipping offline.'}
raw=json.dumps(O,separators=(',',':')).encode();(D/'actual_distal_basin_mesh_cp62.json.gz').write_bytes(gzip.compress(raw,mtime=0));print('local extraction',len(raw),hashlib.sha256(raw).hexdigest(),flush=True)
