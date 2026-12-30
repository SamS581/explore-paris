"""Extend source-only grade study along exact merged municipal shared curb.
No candidate geometry. Reject local side fits with insufficient held/source
support or conflicting measured height. Source continuity, not fake ramp.
"""
import json,gzip,pathlib,hashlib,numpy as np,shapely
from shapely.geometry import Polygon,box,LineString,Point
from shapely.ops import unary_union,linemerge
from scipy.optimize import least_squares
from acquire_terrain import to_xy
import terrace_cp2 as T
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data'
def load(n):return json.load(gzip.open(D/n,'rt'))
def poly(r):return Polygon([T.station(to_xy(*v))for v in r['geo_shape']['geometry']['coordinates'][0]])
road=unary_union([poly(r)for r in load('distal_paving_intersect_chaussees_cp69.json.gz')['records']]);walk=unary_union([poly(r)for r in load('distal_paving_intersect_trottoirs-emprises_cp69.json.gz')['records']]);edge=LineString(list(linemerge(road.boundary.intersection(walk.boundary).intersection(box(175,19,205,33))).coords)[::-1]);assert 35<edge.length<36
L=np.load(D/'lidar_distal_exterior_cp65_05m_open.npz');g=L['local_xyz_m'][L['classification']==2];sc=(g[:,:2]-T.A)@np.array([T.U,T.V]).T
a=(sc[:,0]>=174)&(sc[:,0]<=205)&(sc[:,1]>=17)&(sc[:,1]<=34);sc=sc[a];z=g[a,2];pts=shapely.points(sc);dist=shapely.distance(edge,pts);along=shapely.line_locate_point(edge,pts);roads=shapely.covers(road,pts);walks=shapely.covers(walk,pts)
nodes=[]
for k in np.arange(1.,edge.length,1.):
 vals={}
 for name,side in [('upper',walks),('lower',roads)]:
  use=side&(dist>.18)&(dist<1.25)&(abs(along-k)<1.6);q=sc[use];v=z[use];d=dist[use];s=along[use]-k
  block=np.floor(q/.5).astype(int);hold=(block[:,0]*37+block[:,1]*17)%5==0
  o={'source_n':len(q),'held_n':int(hold.sum())}
  if len(q)<15 or hold.sum()<3 or (~hold).sum()<10:o['qualified']=False;o['reason']='insufficient held or training support';vals[name]=o;continue
  M=np.c_[s,d,np.ones(len(q))];fit=np.linalg.lstsq(M[~hold],v[~hold],rcond=None)[0];coef=least_squares(lambda p:M[~hold]@p-v[~hold],fit,loss='soft_l1',f_scale=.04).x;e=abs(M[hold]@coef-v[hold])
  o.update({'local_coeff_arclength_abs_distance_intercept':coef.tolist(),'held_p90_m':float(np.quantile(e,.9)),'held_max_m':float(max(e)),'qualified':bool(np.quantile(e,.9)<.07 and abs(coef[0])<.16 and abs(coef[1])<.24)})
  vals[name]=o
 qualified=all(r['qualified']for r in vals.values());delta=None
 if all('local_coeff_arclength_abs_distance_intercept'in r for r in vals.values()):
  delta=vals['upper']['local_coeff_arclength_abs_distance_intercept'][2]-vals['lower']['local_coeff_arclength_abs_distance_intercept'][2]
  qualified=qualified and .055<delta<.19
 nodes.append({'arc_m':float(k),'exact_shared_boundary_sc_m':list(edge.interpolate(k).coords[0]),'side_source_fits':vals,'predicted_edge_vertical_drop_m':delta,'qualified':qualified})
# Contiguous qualified arc runs are source support only; explicitly keep
# discontinuities 184–187 / end where holdout fails, no generated curb there.
runs=[];cur=[]
for r in nodes:
 if r['qualified']:cur.append(r['arc_m'])
 elif cur:runs.append(cur);cur=[]
if cur:runs.append(cur)
J=json.load(open(D/'distal_curb_diagnostic_cp69.json'));labels=[]
for p in J['source_paired_levels']:
 l=[]
 for k,xy,z0 in zip(('upper','lower'),p['station_cross_m'],p['source_label_z_m']):
  q=Point(xy);a=edge.project(q);d=edge.distance(q);r=min(nodes,key=lambda r:abs(a-r['arc_m']));v=r['side_source_fits'][k].get('local_coeff_arclength_abs_distance_intercept')
  pred=float(np.array([a-r['arc_m'],d,1])@v)if v is not None else None;l.append({'side':k,'arc_m':a,'distance_to_shared_edge_m':d,'nearest_node_arc_m':r['arc_m'],'nearest_node_qualified':r['qualified'],'predicted_grade_m':pred,'older_municipal_grade_m':z0,'absolute_error_m':abs(pred-z0)if pred is not None else None})
 labels.append({'source_ids':p['upper_lower_ids'],'checks':l})
O={'exact_municipal_shared_boundary_length_m':edge.length,'exact_boundary_sc_m':list(edge.coords),'nodes':nodes,'contiguous_qualified_arc_runs_m':runs,'older_independent_pair_label_diagnostic':labels,'limits':'Source-only side fitting across all mapped arc. Same-flight spatial holdout and older municipal paired label checks; source class2 returns can contain temporary structures, source gap rejects. Actual physical coherent outer grade and all prior route/eye/fence contacts must be restored prior to any future geometry. No unsupported curb architecture.'}
(D/'distal_curved_curb_source_cp70.json').write_text(json.dumps(O,indent=2)+'\n');print('qualified runs',runs)
