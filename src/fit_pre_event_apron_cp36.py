"""Recover documented pre-event central apron, not the 2024 overlay.
Train on four municipal mapped grade labels, reserve center/landing labels.
Preserve every input measurement: separate raised 2023 surface as epoch unknown.
No extrapolation outside old-aerial paved footprint or into mapped basins.
"""
import gzip,json,pathlib
import numpy as np,shapely
from shapely.geometry import Polygon,LineString
from scipy.spatial import cKDTree
import terrace_cp2 as T
from acquire_terrain import to_xy
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
tiles=json.load(open(F/'cascade_ortho_epochs_cp36.json'));assert all('sha256'in q for q in tiles)
j=json.load(gzip.open(D/'cluster_survey_altitudes_cp22.json.gz','rt'));db={q['id']:q for q in j['records']}
def row(i):
 q=db[i];xy=to_xy(*q['geo_shape']['geometry']['coordinates']);sc=T.station(xy);return np.array([*sc,q['altitude_en_metre']-T.DATUM])
train_ids=[1246654,1246655,1246656,1246889];held_ids=[1250023,1246648]
training=np.array([row(i)for i in train_ids]);held=np.array([row(i)for i in held_ids]);design=lambda q:np.column_stack([np.ones(len(q)),q[:,0]-60,q[:,1]+2.5])
coef=np.linalg.lstsq(design(training),training[:,2],rcond=None)[0]
pred=lambda q:design(q)@coef
err=abs(pred(held)-held[:,2]);assert err.max()<=.06
# Use the exact mapped PVP rear and side lines, with rear corners from survey
# and conservatively traced upper limit on older registered aerial paving.
pvp=json.load(gzip.open(D/'cluster_survey_building_details_cp22.json.gz','rt'))
pvp=next(r for r in pvp['records'] if r['objectid']==13355469)
rings=[T.station(to_xy(*p))for p in pvp['geo_shape']['geometry']['coordinates']]
# c bounds independently map the straight side lines; extend only through
# source-established flat landing after mapped stair toe (s~53.4). This is a
# conservative internal footprint, not a claim of complete apron outline.
a,b,c,d=rings[3:7]
ring=[(53.85,a[1]),a,b,c,d,(53.85,d[1])]
poly=Polygon(ring).buffer(0)
assert poly.is_valid and poly.geom_type=='Polygon'
# Source boundary segments are collinear to numerical tolerance, polygon
# can be represented via exact convex polygon subtraction.
assert poly.convex_hull.area-poly.area<.5
# Retain conservative exact quadrilateral with upper landing segmented at
# actual mapped inner side start; intersect pure convex hull may introduce
# a few cm outside map due line tilt; instead clip polygon by exact halfplanes.
for q in T.BASIN_PLANES:assert poly.intersection(Polygon([T.station(p)for p in q['ring_m']])).area<1e-7,q['source']
L=np.load(D/'lidar_fountain_crop_cp8_05m_open.npz');P=L['local_xyz_m'][L['classification']==2].astype(float);sc=(P[:,:2]-T.A)@np.array([T.U,T.V]).T;z=P[:,2];m=shapely.contains_xy(poly,*sc.T)
res=z-pred(sc);spatial_held=(np.floor(sc[:,0]/.4).astype(int)*13+np.floor(sc[:,1]/.4).astype(int)*19)%5==0
# An elevated surface conflicts with older documented paved grade and
# independent center-level label. Keep both measured populations explicit.
near=m&(abs(res)<=.10);raised=m&(res>.10);lower=m&(res<-.10)
assert m.sum()>500 and near.sum()>500
intervals=[]
for lo,hi in [(53.85,57.5),(57.5,61),(61,65),(65,68.14)]:
 q=m&(sc[:,0]>=lo)&(sc[:,0]<hi);assert q.sum()>50
 intervals.append({'station_m':[lo,hi],'all_returns':int(q.sum()),'near_municipal_plane':int((q&near).sum()),'raised_ambiguous':int((q&raised).sum()),'lower_outliers':int((q&lower).sum()),'all_residual_quantiles_m':np.quantile(res[q],[.1,.5,.9]).tolist(),'held_near_plane':int((q&near&spatial_held).sum())})
# Holdout here measures agreement with independently defined municipal
# plane; do not call filtered near-plane error an unbiased all-ground error.
grid=[]
for s in np.arange(poly.bounds[0]+.125,poly.bounds[2],.25):
 for c0 in np.arange(poly.bounds[1]+.125,poly.bounds[3],.25):
  if shapely.contains_xy(poly,s,c0):grid.append([s,c0])
grid=np.array(grid);dist=cKDTree(sc[near&~spatial_held]).query(grid)[0];sup=float((dist<1.15).mean())
# Permanent center layer has 2023 event occlusions. Exact source plan and
# independent PVP center/landing level permit the planar reconstruction;
# explicitly report sparse LiDAR extent, not a measured continuous scan.
route=LineString(T.DATA['connector']['points_m']);xy_poly=Polygon([T.xy(*r)for r in list(poly.exterior.coords)[:-1]])
clear=xy_poly.distance(route);assert clear>1
out={'old_aerial_evidence':{'2016-2020':'rectangular open paved center between two water pools and stone landing, no horizontal tier stripes','2017':'independent lower-resolution open center and separate side pools','2021-2023':'red patterned surface occupies nearly entire central rectangle; different temporary/unknown epoch treatment','2024':'horizontal dark stripe/seat-like structures over center and neighboring pools; exact purpose not asserted'},'source_pvp_detail_id':13355469,'pvp_train_ids':train_ids,'pvp_train_station_cross_z_m':training.tolist(),'pvp_held_ids':held_ids,'pvp_held_station_cross_z_m':held.tolist(),'held_pvp_residual_m':err.tolist(),'plane_coefficients_z_m_at_60m_s_minus2p5m_c':coef.tolist(),'polygon_xy_m':[list(T.xy(*r))for r in list(poly.exterior.coords)[:-1]],'polygon_sc_m':[list(r)for r in list(poly.exterior.coords)[:-1]],'projected_area_m2':float(poly.area),'no_basin_overlap':True,'connector_clearance_m':float(clear),'source_lidar_all_points':int(m.sum()),'source_lidar_near_plane':int(near.sum()),'raised_ambiguous_layer':int(raised.sum()),'lower_outliers':int(lower.sum()),'held_all_lidar_residual_quantiles_m':np.quantile(res[m&spatial_held],[.05,.5,.9,.95]).tolist(),'held_near_plane_abs_residual_median_p90':np.quantile(abs(res[near&spatial_held]),[.5,.9]).tolist(),'near_plane_support_grid_fraction_1p15m':sup,'support_grid_points':len(grid),'support_grid_max_near_plane_distance_m':float(dist.max()),'station_intervals':intervals,'limits':'Reconstruction of documented ordinary/pre-event paved apron, not a claim of current exact conditions. Exact municipal plane evaluated on held municipal center/landing; all IGN ground returns preserved in source, many elevated due ambiguous epoch layer. Dense measured-source near-plane extent not claimed, exact source plan and old aerial prove surface semantics. No source aerial pixels used as texture; scanned generic pavement material.'}
(D/'pre_event_apron_cp36.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
