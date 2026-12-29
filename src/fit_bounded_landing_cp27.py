"""Source-grounded CP25 paving grade regularization for the near lower apron only.
Construct a continuous source-supported physical grade, preserving all topology,
material assignments and original heights outside a bounded footprint. Evaluate
against the original CP8 independent source-point holdout AND blocked source
rows excluded wholesale. No gap fill or flattening across the mapped stair."""
import pathlib,json,numpy as np
from scipy.interpolate import BSpline
from scipy.spatial import cKDTree
import terrace_cp2 as T
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';P=R/'proof'
A=np.load(D/'lidar_trocadero_crop_cp5_05m_open.npz');G=A['local_xyz_m'][A['classification']==2].astype(float);s,c=((G[:,:2]-T.A)@np.array([T.U,T.V]).T).T
lo,hi,cl,ch=43.,48.8,-13.8,8.45
roi=(s>=lo)&(s<=hi)&(c>=cl)&(c<=ch)
block=(np.floor(s)+3*np.floor(c)).astype(int)%5==2
# This is the exact original CP5/8 old-source reserved split.
ix=np.random.default_rng(2905).permutation(len(G));oldhold=np.zeros(len(G),bool);oldhold[ix[:int(len(G)*.2)]]=True
train=roi&~block&~oldhold;reserved=roi&oldhold;strict=reserved&block
knots=np.r_[[lo]*4,np.arange(lo+1,hi,1.),[hi]*4]
def basis(s,c):
 b=BSpline.design_matrix(np.clip(s,lo,hi),knots,3).toarray();q=c[:,None]/15;return np.c_[b,b*q,b*q*q]
X=basis(s[train],c[train]);z=G[train,2];w=np.linalg.lstsq(X,z,rcond=None)[0]
for i in range(2):
 res=z-X@w;good=abs(res)<.1;w=np.linalg.lstsq(X[good],z[good],rcond=None)[0]
assert good.mean()>.95
# Derive same existing exact CP20/25 topology and displaced z only.
a=np.load(D/'lidar_joined_ground_cp8.npz');v=a['vertices'].astype(float);f=np.vstack([a['faces'],np.load(D/'adaptive_ground_gap_faces_cp9.npz')['faces']])
C=np.load(D/'path_material_exact_cp13.npz');W=np.load(D/'path_material_exact_welded_cp20.npz');mask=np.ones(len(f),bool);mask[C['replace_face_indices']]=False
f=np.vstack([f[mask],W['new_faces']]);v=np.vstack([v,W['vertices_new']]).astype(float)
st,cr=((v[:,:2]-T.A)@np.array([T.U,T.V]).T).T
sel=(st>lo)&(st<hi)&(cr>cl)&(cr<ch);si=np.flatnonzero(sel)
distance=np.minimum.reduce([st[si]-lo,hi-st[si],cr[si]-cl,ch-cr[si]])
blend=np.clip(distance/.50,0,1);blend=blend*blend*(3-2*blend)
fit=basis(st[si],cr[si])@w;dz=(fit-v[si,2])*blend
# Keep source anomaly/outlier height where it cannot be safely classified.
qual=abs(dz)<=.085
goodi=si[qual];dzz=dz[qual];new=v.copy();new[goodi,2]+=dzz
# Spatial block residual and identical original source held rays with exact
# barycentric interpolation of old/new mesh, not nearest point error.
tri=v[f];bmin=tri[:,:,:2].min(1);bmax=tri[:,:,:2].max(1);qmin=np.min(G[roi,:2],axis=0)-1;qmax=np.max(G[roi,:2],axis=0)+1
ids=np.flatnonzero(np.all(bmax>=qmin,1)&np.all(bmin<=qmax,1));tri=tri[ids];F=f[ids];tree=cKDTree(tri[:,:,:2].mean(1))
xy=G[reserved,:2];z=G[reserved,2];near=tree.query(xy,k=48)[1]
errors=[];records=[]
for j,ii in enumerate(near):
 tri2=v[F[ii],:2];x=xy[j]-tri2[:,0];e1=tri2[:,1]-tri2[:,0];e2=tri2[:,2]-tri2[:,0];det=e1[:,0]*e2[:,1]-e1[:,1]*e2[:,0];valid=abs(det)>1e-12
 a=np.divide(x[:,0]*e2[:,1]-x[:,1]*e2[:,0],det,out=np.zeros(len(det)),where=valid);b=np.divide(e1[:,0]*x[:,1]-e1[:,1]*x[:,0],det,out=np.zeros(len(det)),where=valid);M=valid&(a>=-1e-6)&(b>=-1e-6)&(a+b<=1+1e-6)
 if not M.any():continue
 i=np.flatnonzero(M)[0];weights=np.array([1-a[i]-b[i],a[i],b[i]])
 oldz=weights@v[F[ii[i]],2];newz=weights@new[F[ii[i]],2]
 records.append({'point_xy_m':xy[j].tolist(),'held_z_m':float(z[j]),'old_surface_m':float(oldz),'new_surface_m':float(newz),'block_strict':bool(block[reserved][j])})
def metric(e):return {'count':len(e),'median_m':float(np.median(abs(e))),'mean_m':float(np.mean(abs(e))),'p90_m':float(np.quantile(abs(e),.9))}
orig=np.array([q['old_surface_m']-q['held_z_m']for q in records]);candidate=np.array([q['new_surface_m']-q['held_z_m']for q in records]);strict_mask=np.array([q['block_strict']for q in records]);oldr=metric(orig);newr=metric(candidate)
block_err=basis(s[roi&block],c[roi&block])@w-G[roi&block,2]
summary={'source_training_count':int(train.sum()),'strict_training_retained':int(good.sum()),'spatial_block_reserved_points':int((roi&block).sum()),'spatial_block_spline_fit_error':metric(block_err),'original_reserved_points':int(reserved.sum()),'original_reserved_surface_support':len(records),'old_surface_same_reserved':oldr,'candidate_surface_same_reserved':newr,'strict_block_and_original_old':metric(orig[strict_mask]),'strict_block_and_original_new':metric(candidate[strict_mask]),'candidate_vertices_displaced':len(goodi),'source_anomaly_vertices_unchanged':int((~qual).sum()),'max_displacement_m':float(abs(dzz).max()),'median_displacement_m':float(np.median(abs(dzz))),'roi_station_cross_m':[lo,hi,cl,ch],'edge_blend_m':.5,'source_vertex_and_material_topology_unchanged':True,'limits':'Original source point holdouts are from same LiDAR flight, not distinct survey. New grade is a robust low-curvature modeled fit, zero outside bounded non-stair area. No topology or arbitrary hole change. No actual visual gate yet.'}
inface=np.all(sel[f],axis=1);ff=f[inface]
def slopes(vv):
 tt=vv[ff];nn=np.cross(tt[:,1]-tt[:,0],tt[:,2]-tt[:,0]);return np.degrees(np.arctan2(np.linalg.norm(nn[:,:2],axis=1),abs(nn[:,2])))
sl0=slopes(v);sl1=slopes(new);summary['source_triangle_slope_diagnostic']={'count':len(ff),'old_deg_median_p90':np.quantile(sl0,[.5,.9]).tolist(),'new_deg_median_p90':np.quantile(sl1,[.5,.9]).tolist(),'limits':'Absolute triangle slope, not a direct measure of visual/realism error.'}
print(json.dumps(summary,indent=2));assert oldr['mean_m']>newr['mean_m'] and newr['p90_m']<=oldr['p90_m']
np.savez_compressed(D/'bounded_landing_grade_cp27.npz',vertex_indices=goodi,z_displacement_m=dzz,original_vertex_count=len(v))
(P/'bounded_landing_fit_cp27.json').write_text(json.dumps({**summary,'reserved_surface_records':records},indent=2)+'\n')
