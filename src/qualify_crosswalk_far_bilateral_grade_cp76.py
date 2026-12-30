"""CP76 source-only bilateral local road/sidewalk grade fit.
No scene mutation. Strict holdout partition from CP73 original source.
The municipal classification defines the side; no plane crosses the curb.
"""
import numpy as np,json,gzip,terrace_cp2 as T,pathlib
from shapely.geometry import Polygon,Point,box
from shapely.ops import unary_union
from acquire_terrain import to_xy
D=pathlib.Path(__file__).resolve().parents[1]/'data' if '__file__' in globals() and __file__!='<stdin>' else pathlib.Path('data')
A=np.load(D/'distal_adjacent_base_grade_cp73.npz');v=A['xyz'];sc=np.array([T.station(q[:2])for q in v]);held=set(A['held_cell_ids']);R=box(187,37,198,45);O={}
for n in ['road','sidewalk']:
 P=unary_union([Polygon([T.station(to_xy(*x))for x in r['geo_shape']['geometry']['coordinates'][0]])for r in json.load(gzip.open(D/('crosswalk_far_edge_'+n+'_cp76.json.gz')))['records']]).intersection(R);idx=np.array([i for i,q in enumerate(sc)if i not in held and P.covers(Point(q))]);HH=[]
 for i in A['held_supported_ids']:
  if not P.covers(Point(sc[i])):continue
  d=np.linalg.norm(sc[idx]-sc[i],axis=1);j=idx[d<=1.25]
  if len(j)<5:continue
  X=np.c_[sc[j]-sc[i],np.ones(len(j))];z=np.linalg.lstsq(X,v[j,2],rcond=None)[0];res=abs(X@z-v[j,2]);
  if np.linalg.norm(z[:2])>0.25 or np.quantile(res,.9)>.08:continue
  HH.append([int(i),*sc[i],v[i,2],z[-1],len(j)])
 h=np.array(HH);assert len(h)>=15
 O[n]={'source_train_cell_ids':idx.tolist(),'source_held_rows':HH,'source_held_error_median_p90':np.quantile(abs(h[:,3]-h[:,4]),[.5,.9]).tolist()}
O['source_held_rows_fields']=['source_held_id','station_m','cross_m','LiDAR_z_m','same_side_training_plane_z_m','training_neighbours']
O['limits']='Independent same-side local grade diagnostic only. Local plane from at least 5 training neighbours within 1.25m, slope <=0.25, training p90<=.08m, municipal road/sidewalk classification. No extrapolation outside source support, no source TIN direct overlay, no continuous curb or grade mesh; direct source TIN constrained by strict maximum 1.25m edge had inadequate held coverage and remains rejected. Municipal grade pairs and actual visual seam require coherent source-based boundary treatment. No source actual Blender audit due read-only workspace.'
print(json.dumps(O,separators=(',',':'),default=lambda x:x.item()if isinstance(x,np.generic)else None))
