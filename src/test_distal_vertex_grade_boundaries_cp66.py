"""Actual coarse/shared or fine-neighbor physical seam and 39 sparse control checks."""
import pathlib,json,gzip,numpy as np,collections
from shapely.geometry import Polygon,Point
from shapely.ops import unary_union
from shapely.strtree import STRtree
from scipy.spatial import cKDTree,ConvexHull
import terrace_cp2 as T
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof';C=json.load(open(D/'distal_vertex_grade_cp66.json'));Q=json.load(gzip.open(D/'actual_distal_exterior_geometry_cp65.json.gz','rt'))['objects']['IGN terrain, 25 m grid, ground datum at tower'];J=json.load(gzip.open(F/'distal_vertex_grade_ray_test_cp66.json.gz','rt'));old={f['face_id']:np.array(f['xyz'])for f in Q['local_faces']};affected=set(C['affected_incident_face_ids']);new={int(i):np.array(v)for i,v in C['candidate_face_xyz'].items()};P=[Polygon(v[:,:2])for v in new.values()];region=unary_union(P);unaffected=[(i,Polygon(v[:,:2]),v)for i,v in old.items()if i not in affected and Polygon(v[:,:2]).is_valid and Polygon(v[:,:2]).area>1e-8];polys=[p for i,p,v in unaffected];tree=STRtree(polys)
seams=[]
for i,v in new.items():
 z0=old[i]
 for j,k in [(0,1),(1,2),(2,0)]:
  a=v[j];b=v[k];L=np.linalg.norm(a[:2]-b[:2]);n=max(2,int(np.ceil(L/.20)))
  for l in range(1,n):
   t=l/n;p=a+(b-a)*t;q=z0[j]+(z0[k]-z0[j])*t
   if region.boundary.distance(Point(p[:2]))>1e-6:continue
   candidates=tree.query(Point(p[:2]).buffer(.045),predicate='intersects');h=[]
   for id in candidates:
    id=int(id);f,poly,w=unaffected[id]
    # plane value evaluated at exact boundary (small extrapolation <4.5cm)
    if poly.distance(Point(p[:2]))>.045:continue
    coef=np.linalg.solve(np.c_[w[:,:2],np.ones(3)],w[:,2]);z=float(np.r_[p[:2],1]@coef);h.append((f,z,float(poly.distance(Point(p[:2])))))
   if h:
    # choose nearest spatial actual surface, no post-hoc candidate grade selection.
    f,z,d=min(h,key=lambda x:(x[2],abs(x[1]-q[2])))
    seams.append({'face':i,'neighbor':f,'xy_m':p[:2].tolist(),'nearest_xy_gap_m':d,'old_gap_m':abs(z-q[2]),'corrected_gap_m':abs(z-p[2]),'original_z_m':float(q[2]),'candidate_z_m':float(p[2]),'neighbor_z_m':z})
   else:seams.append({'face':i,'xy_m':p[:2].tolist(),'nearby_actual_neighbor':False,'old_z_m':float(q[2]),'corrected_z_m':float(p[2])})
q=[r for r in seams if 'neighbor'in r];exact=[r for r in q if r['nearest_xy_gap_m']<1e-6];close=[r for r in q if r['nearest_xy_gap_m']>=1e-6]
def summarize(v):
 old0=np.array([r['old_gap_m']for r in v]);new0=np.array([r['corrected_gap_m']for r in v]);return {'n':len(v),'old_median_m':float(np.median(old0)),'new_median_m':float(np.median(new0)),'old_p90_m':float(np.quantile(old0,.9)),'new_p90_m':float(np.quantile(new0,.9)),'old_max_m':float(max(old0)),'new_max_m':float(max(new0)),'worsened_gt_2cm':int(sum(new0>old0+.02))}
# Direct-source support for 39 control locations near sparse fence ground.
N=np.load(D/'lidar_distal_exterior_cp65_05m_open.npz');v=N['local_xyz_m'][N['classification']==2].astype(float);t=cKDTree(v[:,:2]);controls=[]
for key,rows in J['records'].items():
 for r in rows:
  if not r['control']or r['status']=='identical'or r['independent_source_grade_at_new_hit']:continue
  a=r['candidate'];p=np.array(a['point_m']);ids=t.query_ball_point(p[:2],1.5);g=v[ids];assert len(g)>=30;assert Polygon(g[ConvexHull(g[:,:2]).vertices,:2]).covers(Point(p[:2]))
  X=np.c_[g[:,:2]-p[:2],np.ones(len(g))];sc=(g[:,:2]-T.A)@np.array([T.U,T.V]).T;cells=np.floor(sc/.5).astype(int);hold=((cells[:,0]*37+cells[:,1]*17)%5)==0;assert 5<=hold.sum()<len(g)-6
  w=np.linalg.lstsq(X[~hold],g[~hold,2],rcond=None)[0];err=np.quantile(abs(X[hold]@w-g[hold,2]),.9);z=w[2];vv=old[a['face']];z0=float(np.r_[p[:2],1]@np.linalg.solve(np.c_[vv[:,:2],np.ones(3)],vv[:,2]));e0=abs(z-z0);e1=abs(z-p[2]);controls.append({'camera':key,'pixel_xy':r['pixel_xy'],'candidate_face':a['face'],'nearest_ground_n':len(g),'held_source_cells_points':int(hold.sum()),'held_p90_m':float(err),'source_plane_z_m':float(z),'old_error_m':float(e0),'candidate_error_m':float(e1),'improved':bool(e1<e0)})
assert len(controls)==39
summary={'exact_boundary_neighbor':summarize(exact),'near_boundary_neighbor':summarize(close)if close else None,'unsupported_neighbor_count':len(seams)-len(q),'changed_control_extra_count':len(controls),'changed_control_extra_improved':sum(r['improved']for r in controls),'changed_control_extra_held_p90_max_m':max(r['held_p90_m']for r in controls),'changed_control_extra_median_old_error_m':float(np.median([r['old_error_m']for r in controls])),'changed_control_extra_median_new_error_m':float(np.median([r['candidate_error_m']for r in controls]))}
print(json.dumps(summary,indent=2));print('worst seam examples',sorted(q,key=lambda r:r['corrected_gap_m']-r['old_gap_m'],reverse=True)[:4])
(F/'distal_vertex_grade_boundary_test_cp66.json').write_text(json.dumps({'summary':summary,'all_seam_samples':seams,'sparse_control_source_rechecks':controls,'limits':'Boundary neighboring actual triangle plane compared at exact edge or <4.5cm XY. Existing source fine/coarse seam may still be discontinuous; no arbitrary additional correction. Sparse source plane local 1.5m support, spatial reserved source cells, not exact surveyed control grade.'},indent=2)+'\n')
