"""Isolate continuous terrain shading without altering any geometry, cut
edges, material assignment or source support. Smooth only adjacent shallow
faces in same material across native shared edges; hard breaks preserved."""
import math,numpy as np
def apply_source_smoothing(mesh):
 n=len(mesh.polygons);ne=len(mesh.edges);nl=len(mesh.loops)
 normals=np.empty(n*3,dtype=np.float32);mesh.polygons.foreach_get('normal',normals);normals=normals.reshape(-1,3)
 mids=np.empty(n,dtype=np.int32);mesh.polygons.foreach_get('material_index',mids)
 # 26.6deg maximum local slope; preserve steeper riser faces and cliffs.
 smooth=normals[:,2]>=.8944271909999159
 # Material 0 may be orthophoto context, 1 stone paving, 2 grass; all shallow
 # source surfaces eligible but material transition remains sharp.
 lcount=np.empty(n,dtype=np.int32);mesh.polygons.foreach_get('loop_total',lcount)
 owner=np.repeat(np.arange(n,dtype=np.int32),lcount)
 edges=np.empty(nl,dtype=np.int32);mesh.loops.foreach_get('edge_index',edges)
 order=np.argsort(edges,kind='stable');es=edges[order];inc=np.bincount(es,minlength=ne)
 starts=np.r_[0,np.cumsum(inc[:-1])];double=np.flatnonzero(inc==2);i=starts[double];a,b=owner[order[i]],owner[order[i+1]]
 dot=(normals[a]*normals[b]).sum(1)
 continuous=smooth[a]&smooth[b]&(mids[a]==mids[b])&(dot>=math.cos(math.radians(20)))
 sharp=np.ones(ne,dtype=np.bool_);sharp[double[continuous]]=False
 # Set the per-edge sharp attribute, preserving boundaries/nonmanifold edges.
 attr=mesh.attributes.get('sharp_edge') or mesh.attributes.new('sharp_edge','BOOLEAN','EDGE')
 attr.data.foreach_set('value',sharp)
 mesh.polygons.foreach_set('use_smooth',smooth)
 mesh.update()
 return {'eligible_shallow_faces':int(smooth.sum()),'total_faces':n,'smooth_shared_edges':int(continuous.sum()),'preserved_sharp_edges':int(sharp.sum()),'maximum_smoothing_face_slope_deg':26.5651,'maximum_smoothing_dihedral_deg':20,'geometry_unchanged':True,'limit':'Render shading normal interpolation only. No physical geometry change or source terrain correction; no smoothing across material or grade breaks.'}
