"""Exact 8 coarse-face source-supported right exterior grade replacement.
Boundary grades remain same; unsupported source holes retain original plane.
No material edits, no basin/crest/path expansion, no fake fill.
"""
import pathlib,json,gzip,hashlib,math,collections,numpy as np,shapely
from shapely.geometry import Polygon,box,Point
from shapely.ops import unary_union,transform
from shapely.strtree import STRtree
import terrace_cp2 as T
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof';sf=D/'actual_distal_exterior_geometry_cp65.json.gz';Q=json.load(gzip.open(sf,'rt'));K=json.load(gzip.open(F/'distal_exterior_identity_cp63.json.gz','rt'));M=np.load(D/'distal_exterior_grade_tin_cp65.npz');V=M['vertices'].astype(float);FF=M['faces'];SC=(V[:,:2]-T.A)@np.array([T.U,T.V]).T;terrain=Q['objects']['IGN terrain, 25 m grid, ground datum at tower'];old={f['face_id']:f for f in terrain['local_faces']}
ids=[20405,20406,20407,20408,20409,20061,20063,20065]
# Exactly the 8 connected original coarse source triangles used by the grade
# diagnosis; hard stop before surveyed outer path c~31.1m. No rim or left.
polys={i:Polygon(np.array([T.station(p[:2])for p in old[i]['xyz']]))for i in ids}
zone=unary_union(list(polys.values())).intersection(box(177.5,13,207,30.60));assert zone.geom_type=='Polygon'
src=[Polygon(SC[f])for f in FF];tree=STRtree(src);source_ids=[int(i)for i in tree.query(zone,predicate='intersects')]
region=zone.intersection(unary_union([src[i]for i in source_ids]));assert region.geom_type=='Polygon' and region.area>55
# Nearest source grade is authoritative in interior; preserve exact old plane
# at source-support and patch boundaries, narrow 0.80m transition. Unsupported
# holes remain original, not bridged. The transition is modeled, not measured.
blend=.80
def tris(p):
 return [np.array(x.exterior.coords)[:3,:2]for x in shapely.get_parts(shapely.constrained_delaunay_triangles(p))if x.geom_type=='Polygon' and x.area>1e-8 and shapely.covers(p,x)]
def xy(a):return T.A+np.asarray(a)[:,0,None]*T.U+np.asarray(a)[:,1,None]*T.V
rest=[];new=[];areas=[];slopes=[];seam=[];source_res=[];old_res=[];full=0.;transition=0.
for i,P in polys.items():
 a=np.array(old[i]['xyz']);w=np.linalg.solve(np.c_[a[:,:2],np.ones(3)],a[:,2]);part=region.intersection(P);covered=0
 for j in tree.query(part,predicate='intersects'):
  j=int(j);poly=part.intersection(src[j])
  if poly.area<1e-8:continue
  coef=np.linalg.solve(np.c_[V[FF[j],:2],np.ones(3)],V[FF[j],2])
  for k in tris(poly):
   x=xy(k);h=np.c_[x,np.ones(3)]@coef;z0=np.c_[x,np.ones(3)]@w;dist=np.array([region.boundary.distance(Point(q))for q in k]);u=np.minimum(1,dist/blend);alpha=u*u*(3-2*u);z=z0+alpha*(h-z0);xyz=np.c_[x,z]
   if np.linalg.det(np.c_[x,np.ones(3)])<0:xyz=xyz[[0,2,1]];alpha=alpha[[0,2,1]];dist=dist[[0,2,1]];h=h[[0,2,1]];z0=z0[[0,2,1]];z=z[[0,2,1]]
   # Round only stored vertices at Blender single precision later. No invalid triangles.
   n=np.cross(xyz[1]-xyz[0],xyz[2]-xyz[0]);slope=np.linalg.norm(n[:2])/n[2];slopes.append(slope);seam.extend(abs(z-z0)[dist<1e-7]);source_res.extend(abs(z-h));old_res.extend(abs(z0-h));area=Polygon(k).area;covered+=area
   if alpha.min()>.999:full+=area
   else:transition+=area
   new.append({'parent_face_id':i,'source_face_id':j,'xyz':xyz.tolist(),'source_blend':alpha.tolist()})
 keep=P.difference(part);r=tris(keep)
 for k in r:
  x=xy(k);z=np.c_[x,np.ones(3)]@w;xyz=np.c_[x,z]
  if np.linalg.det(np.c_[x,np.ones(3)])<0:xyz=xyz[[0,2,1]]
  rest.append({'parent_face_id':i,'xyz':xyz.tolist()})
 err=abs(covered+sum(Polygon(k).area for k in r)-P.area);areas.append(err);assert err<.0002,(i,err)
assert max(seam)<1e-6 and max(areas)<.0002
# Verify source fit on real class2 samples inside area, spatially held cells
# from original source acquisition. Use point predictions from exact new faces.
a=np.array([r['xyz']for r in new]);pol=[Polygon(x[:,:2])for x in a];tt=STRtree(pol);N=np.load(D/'lidar_distal_exterior_cp65_05m_open.npz');pts=N['local_xyz_m'][N['classification']==2].astype(float);sp=(pts[:,:2]-T.A)@np.array([T.U,T.V]).T;cell=np.floor(sp/.5).astype(int);held=((cell[:,0]*37+cell[:,1]*17)%5)==0;held_rows=[]
for p,q in zip(pts[held],sp[held]):
 if region.boundary.distance(Point(q))<.05:continue
 for j in tt.query(Point(p[:2]),predicate='intersects'):
  j=int(j);t=a[j];coef=np.linalg.solve(np.c_[t[:,:2],np.ones(3)],t[:,2]);z=float(np.r_[p[:2],1]@coef);parent=old[new[j]['parent_face_id']];v=np.array(parent['xyz']);w=np.linalg.solve(np.c_[v[:,:2],np.ones(3)],v[:,2]);z0=float(np.r_[p[:2],1]@w);held_rows.append((p[2],z,z0,float(region.boundary.distance(Point(q)))));break
H=np.array(held_rows);assert len(H)>80
stats={}
for key,m in [('all',np.ones(len(H),bool)),('full_source_core',H[:,3]>=blend),('modeled_transition',H[:,3]<blend)]:
 z=abs(H[m,0]-H[m,1]);z0=abs(H[m,0]-H[m,2]);stats[key]={'n':len(z),'before_median_m':float(np.median(z0)),'after_median_m':float(np.median(z)),'before_p90_m':float(np.quantile(z0,.9)),'after_p90_m':float(np.quantile(z,.9))}
assert stats['all']['after_median_m']<.5*stats['all']['before_median_m'] and stats['full_source_core']['after_p90_m']<.12
O={'source_baseline_cp62':'e60c64cefdcea9f20733cf806e28546c849a3322','exact_actual_mesh_sha256':hashlib.sha256(sf.read_bytes()).hexdigest(),'source_grade_TIN_sha256':hashlib.sha256((D/'distal_exterior_grade_tin_cp65.npz').read_bytes()).hexdigest(),'source_total_faces':terrain['total_faces'],'source_total_vertices':terrain['total_vertices'],'source_replaced_original_face_ids':ids,'zone_area_m2':zone.area,'qualified_supported_area_m2':region.area,'unsupported_area_retained_m2':zone.area-region.area,'full_source_triangles_area_m2':full,'modeled_transition_triangles_area_m2':transition,'transition_width_m':blend,'max_exact_seam_vertical_residual_m':max(seam),'max_projected_area_reconstruction_residual_m2':max(areas),'candidate_new_slope_max_rise_run':float(max(slopes)),'candidate_new_slope_p90_rise_run':float(np.quantile(slopes,.9)),'source_cell_held_actual_candidate_grade_test':stats,'new_source_triangles':new,'residual_original_plane_triangles':rest,'limits':'Eight existing low coarse faces only; measured source support exact clipped area. Full source core plus modeled 0.8m seam to existing known grades; no unsupported gaps bridged. Raw class2 points in held cells (same flight used by full source fit) test grade representation, not independent holdout training; CP65 reserved spatial hold tests separate. Material unchanged, no expansion of path/catch/rim/left. All rendered controls not yet tested.'}
(D/'distal_grade_patch_cp66.json.gz').write_bytes(gzip.compress(json.dumps(O,separators=(',',':')).encode(),mtime=0));print({k:v for k,v in O.items()if k not in ('new_source_triangles','residual_original_plane_triangles')});print('new',len(new),'residual',len(rest))
