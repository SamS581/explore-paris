"""Correct the exact CP37 artificial upper-edge dark seam, nothing else.
The source-backed edge is only 1.58m wide, within the identified pixel ROI.
A bounded 0.483m internal continuous strip reaches original source xyz.
No external source displacement and no material/exposure changes.
"""
import json,pathlib
import numpy as np
from scipy.spatial import Delaunay
import terrace_cp2 as T
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
A=np.load(D/'east_flank_apron_cut_cp37.npz');fit=json.load(open(D/'east_flank_apron_fit_cp37.json'));coef=np.array(fit['model_comparison']['quadratic']['coef'])
def zfit(sc):
 u=sc[...,0]-51;v=sc[...,1]-15
 return coef[0]+coef[1]*u+coef[2]*v+coef[3]*u*u+coef[4]*u*v+coef[5]*v*v
SV=A['transition_vertices'];SF=A['transition_faces'];src=SV[SF]
ss=(src[:,:,:2]-T.A)@np.array([T.U,T.V]).T
# Predeclared actual dark-pixel source interval c13.73–15.02m; choose
# complete source boundary segments in its immediate neighborhood.
near=(np.max(abs(ss[:,:,0]-49.05),axis=1)<1e-5)&(ss[:,:2,1].min(1)>=13.5)&(ss[:,:2,1].max(1)<=15.2)
delta=np.abs(src[:,:2,2]-src[:,[3,2],2])
keepseg=np.flatnonzero(near&(delta.max(1)<=.07))
assert len(keepseg)==7,keepseg
kn={}
for i in keepseg:
 for j in [0,1]:
  c=float(ss[i,j,1]);kn.setdefault(round(c,8),[]).append(float(src[i,j,2]))
cs=np.array(sorted(kn));zs=np.array([np.median(kn[x])for x in cs]);assert cs[0]<13.74 and cs[-1]>15.02
# Source segments cover specific intervals; interpolation across no more
# than a 4cm source-edge gap between observed segment endpoints.
intervals=sorted((float(ss[i,:2,1].min()),float(ss[i,:2,1].max()))for i in keepseg)
gaps=[max(0,b[0]-a[1])for a,b in zip(intervals,intervals[1:])];assert max(gaps)<.045
lo,hi=cs[0],cs[-1]
edge_delta=zs-zfit(np.c_[np.full(len(cs),49.05),cs])
taper=.13
def edgeoffset(c):
 return np.interp(c,np.r_[lo-taper,cs,hi+taper],np.r_[0,edge_delta,0],left=0.,right=0.)
# Rebuild only first two 25cm longitudinal columns of the original smooth
# mesh as a constrained convex triangulation with exact boundary knots.
V=A['apron_vertices'];F0=A['apron_faces'];SC=(V[:,:2]-T.A)@np.array([T.U,T.V]).T
gridx=np.unique(np.round(SC[:,0],8));gridy=np.unique(np.round(SC[:,1],8));x0=gridx[0];x1=gridx[1];x2=gridx[2];width=x2-x0
assert abs(x0-49.05)<1e-6 and width<.5
c_outer=np.unique(np.r_[gridy,lo-taper,cs,hi+taper]);c_outer=c_outer[(c_outer>=gridy.min())&(c_outer<=gridy.max())]
pts=np.vstack([np.c_[np.full(len(c_outer),x0),c_outer],np.c_[np.full(len(c_outer),x1),c_outer],np.c_[np.full(len(gridy),x2),gridy]])
tri=Delaunay(pts);H=zfit(pts);t0=np.clip((pts[:,0]-x0)/width,0,1);weight=(1-t0)**2*(1+2*t0);H+=weight*edgeoffset(pts[:,1])
# Reuse original intact triangles beyond strip, append actual strip
# with coincident exact inner boundary; no exterior source xyz edited.
old_keep=SC[F0,0].min(1)>=x2-1e-7
newv=np.vstack([V,np.c_[[T.xy(*s)for s in pts],H]])
nf=[]
for f in tri.simplices:
 p=newv[len(V)+f,:2];d1=p[1]-p[0];d2=p[2]-p[0];cross=d1[0]*d2[1]-d1[1]*d2[0]
 if abs(cross)<1e-10:continue
 nf.append((f if cross>0 else f[::-1])+len(V))
newf=np.vstack([F0[old_keep],nf])
# Strict source boundary endpoint check; corrected exact source knots.
source_boundary=zfit(np.c_[np.full(len(cs),x0),cs])+edgeoffset(cs)
assert np.max(abs(source_boundary-zs))<1e-9
# Remove actual seam quads corresponding to qualified source intervals;
# for neighboring still-existing joins only retarget their inside/top edge
# to the modified boundary. Outer original source endpoints unchanged.
sfkeep=np.ones(len(SF),bool);sfkeep[keepseg]=False;newSV=SV.copy()
for i in np.flatnonzero(sfkeep):
 for j in (2,3):
  k=SF[i,j];s,c=ss[i,j]
  if abs(s-x0)<1e-5:newSV[k,2]+=edgeoffset(c)
assert np.array_equal(newSV[SF[:,0:2]],SV[SF[:,0:2]])
# Validate source all-grade fit, unchanged inner area and maximum
# adjustment; use actual generated triangulation for the corrected strip.
L=np.load(D/'lidar_trocadero_crop_cp5_05m_open.npz');Q=L['local_xyz_m'][L['classification']==2].astype(float);P=(Q[:,:2]-T.A)@np.array([T.U,T.V]).T
m=(P[:,0]>49.05)&(P[:,0]<53.4)&(P[:,1]>10.6)&(P[:,1]<27.8)
held=(np.floor(P[:,0]/.5).astype(int)*13+np.floor(P[:,1]/.5).astype(int)*19)%5==0
p=P[m&held];z=Q[m&held,2];pred=zfit(p);strip=(p[:,0]<=x2)&(p[:,0]>=x0)
if np.any(strip):
 p0=p[strip];fi=tri.find_simplex(p0);assert np.all(fi>=0);d=p0-tri.transform[fi,2];b=np.einsum('ijk,ik->ij',tri.transform[fi,:2],d);b=np.c_[b,1-b.sum(1)];pred[strip]=np.sum(H[tri.simplices[fi]]*b,axis=1)
old_err=abs(zfit(p)-z);err=abs(pred-z)
assert np.quantile(err,.9)<=np.quantile(old_err,.9)+.005
assert len(p)==109
# Slope audit across the affected narrow strip (not entire patch).
tr=newv[np.array(nf)];n=np.cross(tr[:,1]-tr[:,0],tr[:,2]-tr[:,0]);slope=np.degrees(np.arctan2(np.linalg.norm(n[:,:2],axis=1),abs(n[:,2])))
affected=(pts[tri.simplices,1].min(1)<hi+taper)&(pts[tri.simplices,1].max(1)>lo-taper)
assert max(abs(edge_delta))<.07
# Retain all source clipping arrays exactly, only patch and internal join modified.
out={k:A[k]for k in A.files};out.update(apron_vertices=newv,apron_faces=newf,transition_vertices=newSV,transition_faces=SF[sfkeep])
np.savez_compressed(D/'east_flank_apron_edge_corrected_cp39.npz',**out)
# Freeze expected source-mesh interpolation at the actual predeclared
# CP37 support-ray grid points in the corrected strip.
probe_expected=[]
for x in np.arange(49.175,53.4,.5):
 for y in np.arange(10.725,27.8,.5):
  if x>x2:continue
  f=int(tri.find_simplex([x,y]));assert f>=0
  q=tri.transform[f,:2]@(np.array([x,y])-tri.transform[f,2]);b=np.r_[q,1-q.sum()];zz=float(H[tri.simplices[f]]@b)
  probe_expected.append([float(x),float(y),zz])
proof={'baseline':'CP37 exact independent upper platform','source_confirmed_actual_dark_pixel_region':[103,299,173,305],'source_roi_station_cross_bounds':[49.05,lo,hi],'source_boundary_segment_ids':keepseg.tolist(),'exact_source_boundary_knots':np.c_[cs,zs].tolist(),'max_source_edge_gap_m':float(max(gaps)),'maximum_internal_correction_width_m':float(width),'maximum_boundary_height_change_m':float(max(abs(edge_delta))),'source_grade_held_count':len(p),'held_cp37_quadratic_p90_m':float(np.quantile(old_err,.9)),'held_corrected_mesh_p90_m':float(np.quantile(err,.9)),'held_corrected_median_m':float(np.median(err)),'held_corrected_max_m':float(err.max()),'strip_probe_expected_sc_z':probe_expected,'strip_triangles':len(nf),'strip_max_grade_deg':float(slope.max()),'outer_source_edge_z_unchanged':True,'exact_source_boundary_knot_max_error_m':float(np.max(abs(source_boundary-zs))),'retained_original_height_join_faces':int(sfkeep.sum()),'limits':'Only 1.58m true source-backed clipping seam is corrected in narrow interior strip; no unsupported edge completion, external source xyz/material/lighting unchanged. Held fit no regression; actual matched seam ROI must confirm.'}
(F/'east_flank_edge_correction_cp39.json').write_text(json.dumps(proof,indent=2)+'\n');print(proof)
