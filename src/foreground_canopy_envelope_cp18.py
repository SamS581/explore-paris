"""Build a local visually coherent envelope only near observed unassigned
LiDAR foliage. Not a species/trunk claim; no unobserved full tree completion.
Fixed foreground ROI from CP12 lower_a camera/framing, not color fitting."""
import numpy as np, json,gzip,pathlib
from scipy.spatial import cKDTree
from scipy.ndimage import gaussian_filter,map_coordinates
from vtkmodules.vtkCommonDataModel import vtkImageData
from vtkmodules.vtkFiltersCore import vtkFlyingEdges3D
from vtkmodules.util.numpy_support import numpy_to_vtk,vtk_to_numpy
ROOT=pathlib.Path(__file__).resolve().parents[1];D=ROOT/'data';F=ROOT/'proof'
S=json.load(gzip.open(D/'measured_vegetation_pilot_cp5.json.gz','rt'))['unassigned_source_voxels']
C=np.array([r['center']for r in S]);a=np.array([-389.28,394.34]);u=-a/np.linalg.norm(a);n=np.array([-u[1],u[0]])
st=(C[:,:2]-a)@u;cr=(C[:,:2]-a)@n
mask=(st>1)&(st<50)&(abs(cr)<8)
chosen=np.flatnonzero(mask);V=C[mask]
keys={tuple(np.floor(q/.65).astype(int))for q in V}
P=np.load(D/'lidar_trocadero_crop_cp5_05m_open.npz');Q=P['local_xyz_m'][P['classification']==5].astype(float)
Q=Q[np.array([tuple(k) in keys for k in np.floor(Q/.65).astype(int)])]
rng=np.random.default_rng(1829);held=rng.random(len(Q))<.20;train=Q[~held];test=Q[held]
# Distance-limited closed envelope with 0.48m support radius, softened only
# locally within a 0.15m grid; no bridges across >1m unsupported gap.
step=.15;lo=np.floor((V.min(0)-.65)/step)*step;hi=np.ceil((V.max(0)+.65)/step)*step
axes=[np.arange(x,y+step*.1,step)for x,y in zip(lo,hi)]
xx,yy,zz=np.meshgrid(*axes,indexing='ij');grid=np.column_stack([xx.ravel(),yy.ravel(),zz.ravel()])
tree=cKDTree(train);dist=tree.query(grid,workers=1)[0].reshape(xx.shape)
field=gaussian_filter(.51-dist,sigma=.65,mode='nearest')
# Surface closure from training voxel geometry only. Foliage points inside
# envelope within .05m tolerance quantify occupancy; no exact foliage surface.
val=lambda p:map_coordinates(field,((p-lo)/step).T,order=1,mode='constant',cval=-1)
oldr=np.array([.26 if S[i]['support']<=3 else .34 for i in chosen]);oldd,oi=cKDTree(V).query(test)
# Fair training-only recreation of old voxel ellipsoids: the original CP12
# voxel set used all data, so its coverage is optimistic and not comparable.
key=np.floor(train/.65).astype(int);o=np.lexsort((key[:,2],key[:,1],key[:,0]));kt=key[o];pt=train[o];spl=np.r_[0,1+np.flatnonzero(np.any(kt[1:]!=kt[:-1],axis=1)),len(pt)]
train_old=np.array([np.median(pt[i:j],axis=0)for i,j in zip(spl[:-1],spl[1:])]);train_r=np.array([.26 if j-i<=3 else .34 for i,j in zip(spl[:-1],spl[1:])]);td,ti=cKDTree(train_old).query(test)

image=vtkImageData();image.SetDimensions(*field.shape);image.SetOrigin(*lo);image.SetSpacing(step,step,step)
arr=numpy_to_vtk(field.ravel(order='F').astype(np.float32),deep=True);image.GetPointData().SetScalars(arr)
f=vtkFlyingEdges3D();f.SetInputData(image);f.SetValue(0,0.);f.ComputeNormalsOff();f.Update();poly=f.GetOutput();verts=vtk_to_numpy(poly.GetPoints().GetData());faces=vtk_to_numpy(poly.GetPolys().GetConnectivityArray()).reshape(-1,3)
assert len(verts)>0 and len(faces)>0
vd=tree.query(verts,workers=1)[0]
out={'unassigned_source_voxels_replaced':len(V),'raw_source_points':len(Q),'training_points':len(train),'held_points':len(test),'new_held_occupancy_fraction':float((val(test)>=-.05).mean()),'old_original_all_data_held_nearest_voxel_coverage_fraction_optimistic':float((oldd<=oldr[oi]+.05).mean()),'old_training_only_baseline_held_nearest_voxel_coverage_fraction':float((td<=train_r[ti]+.05).mean()),'new_mesh_vertices':len(verts),'new_mesh_triangles':len(faces),'max_vertex_distance_to_train_m':float(vd.max()),'p95_vertex_distance_to_train_m':float(np.quantile(vd,.95)),'bounds_m':[lo.tolist(),hi.tolist()],'limit':'Local envelope inferred around unassigned class5 source returns, not a measured continuous canopy or exact leaf/trunk, genus unknown. Occupancy is source held-point support, not photorealism. No fill of unobserved volume beyond distance radius.'}
assert vd.max()<.65 and out['new_held_occupancy_fraction']>.85
np.savez_compressed(D/'foreground_canopy_envelope_cp18.npz',vertices=verts.astype(np.float32),faces=faces.astype(np.int32),replaced_voxel_indices=chosen.astype(np.int32))
(F/'foreground_canopy_envelope_cp18.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
