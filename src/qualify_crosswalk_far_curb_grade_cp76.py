"""CP76 bounded municipal far-side curb data versus actual CP73 root grades.
No renderer or scene mutation; independent held cells are not training.
"""
import numpy as np,json,gzip,terrace_cp2 as T,pathlib
from shapely.geometry import Polygon,Point
from shapely.strtree import STRtree
from acquire_terrain import to_xy
D=pathlib.Path(__file__).resolve().parents[1]/'data' if '__file__' in globals() and __file__!='<stdin>' else pathlib.Path('data')
A=np.load(D/'distal_adjacent_base_grade_cp73.npz');V=A['xyz'][A['training_faces']];tr=STRtree([Polygon(v[:,:2]) for v in V]);M=np.load(D/'actual_distal_grade_cell_mesh_cp71_cp72.npz');J=json.load(open(D/'distal_root_grade_candidate_cp73.json'));B=M['root_face_xyz'].astype(float);Z={int(i):z for i,z in J['old_root_changes_z'].items()}
for j,f in enumerate(M['root_face_vertex_ids']):
 for k,i in enumerate(f):
  if int(i)in Z:B[j,k,2]=Z[int(i)]
tb=STRtree([Polygon(v[:,:2])for v in B])
def z(x,v,t):
 i=t.query(Point(x),predicate='intersects');return max([float(np.r_[x,1]@np.linalg.solve(np.c_[v[int(j),:,:2],np.ones(3)],v[int(j),:,2])) for j in i],default=None)
levels=[]
for r in json.load(gzip.open(D/'crosswalk_far_edge_levels_cp76.json.gz'))['records']:
 x=to_xy(*r['geo_shape']['geometry']['coordinates']);s,c=T.station(x);h=r['altitude_en_metre']-33.88
 if 188<=s<=198 and 39.8<=c<=45:levels.append(dict(source_id=r['id'],station_cross_m=[s,c],source_scene_z_m=h,training_tin_z_m=z(x,V,tr),actual_cp73_root_z_m=z(x,B,tb)))
R=json.load(gzip.open(D/'crosswalk_far_edge_sidewalk_cp76.json.gz'))['records'];P=[Polygon([to_xy(*v)for v in r['geo_shape']['geometry']['coordinates'][0]])for r in R];tp=STRtree(P);H=[]
for i in A['held_supported_ids']:
 q=A['xyz'][i];s,c=T.station(q[:2])
 if 188<=s<=194 and 40.1<=c<=43.5 and len(tp.query(Point(q[:2]),predicate='intersects')):
  H.append([int(i),s,c,q[2],z(q[:2],V,tr),z(q[:2],B,tb)])
h=np.array(H,float);assert len(h)==10 and np.all(np.isfinite(h))
O={'datum_m':33.88,'source_municipal_level_records':levels,'source_independent_held_cell_ids':[r[0] for r in H],'held_rows_fields':['source_held_id','station_m','cross_m','LiDAR_z_m','training_TIN_z_m','existing_CP73_root_grade_m'],'held_rows':H,'held_CP73_abs_error_median_p90':np.quantile(abs(h[:,3]-h[:,5]),[.5,.9]).tolist(),'held_training_TIN_abs_error_median_p90':np.quantile(abs(h[:,3]-h[:,4]),[.5,.9]).tolist(),'limits':'Source-only grade diagnosis. The source TIN smooths actual curb discontinuities: municipal pairs at stations ~189.687,191.494,193.327 have .16,.15,.15m height separation across .09m. No geometry change. Source training TIN is not suitable for direct overlay across curb and prior route; independently fitted road/sidewalk surfaces and boundary stitching required. CP76 actual cache audit blocked by read-only workspace; no attempt reached scene load.'}
print(json.dumps(O,separators=(',',':'),default=lambda x:x.item() if isinstance(x,np.generic) else None))
