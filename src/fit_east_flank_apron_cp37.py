"""Independent source grade study on the ordinary upper east platform.
Conservative interior crop between mapped PVP retaining-wall edge and
archival mineral terrace; excludes cap, wall, stair, pools and route.
"""
import gzip,json,pathlib
import numpy as np,shapely
from shapely.geometry import Polygon,box,LineString
from scipy.spatial import cKDTree
import terrace_cp2 as T
from acquire_terrain import to_xy
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
w=json.load(gzip.open(D/'cluster_survey_walls_cp22.json.gz','rt'));w=next(q for q in w['records']if q['objectid']==4688376)
wall=Polygon([T.station(to_xy(*p))for p in w['geo_shape']['geometry']['coordinates']])
# Interior trim 12cm from near-side wall outer edge and 20cm from
# downstream wall line; upper bound conservative independently mapped
# adjacent stair beginning and archival pale stone strip.
p=box(49.05,10.60,53.40,27.80);assert p.intersection(wall).area<1e-8
for q in T.BASIN_PLANES:assert p.intersection(Polygon([T.station(x)for x in q['ring_m']])).area<1e-8
L=np.load(D/'lidar_trocadero_crop_cp5_05m_open.npz');P=L['local_xyz_m'][L['classification']==2].astype(float)
sc=(P[:,:2]-T.A)@np.array([T.U,T.V]).T;z=P[:,2];m=shapely.contains_xy(p,*sc.T);q=sc[m];zz=z[m]
held=(np.floor(q[:,0]/.5).astype(int)*13+np.floor(q[:,1]/.5).astype(int)*19)%5==0
def F0(q,k):
 u=q[:,0]-51;v=q[:,1]-15
 return np.c_[np.ones(len(q)),u,v]if k==1 else np.c_[np.ones(len(q)),u,v,u*u,u*v,v*v]
fits={}
for k,name in [(1,'plane'),(2,'quadratic')]:
 A=F0(q,k);coef=np.linalg.lstsq(A[~held],zz[~held],rcond=None)[0];err=abs(A[held]@coef-zz[held]);fits[name]={'coef':coef.tolist(),'held_median_m':float(np.median(err)),'held_p90_m':float(np.quantile(err,.9)),'held_max_m':float(err.max()),'training':int((~held).sum()),'held':int(held.sum())}
assert fits['quadratic']['held_p90_m']<=.075 and fits['quadratic']['held_p90_m']<fits['plane']['held_p90_m']
j=json.load(gzip.open(D/'cluster_survey_altitudes_cp22.json.gz','rt'));db={r['id']:r for r in j['records']};ids=[1246661,1246665,1246666,1246731];PVP=np.array([(*T.station(to_xy(*db[i]['geo_shape']['geometry']['coordinates'])),db[i]['altitude_en_metre']-T.DATUM)for i in ids])
pvp_err=abs(F0(PVP[:,:2],2)@fits['quadratic']['coef']-PVP[:,2]);assert pvp_err.max()<.11
c=fits['quadratic']['coef'];gx,gy=np.meshgrid(np.arange(49.175,53.4,.25),np.arange(10.725,27.8,.25));g=np.c_[gx.ravel(),gy.ravel()];dist=cKDTree(q[~held]).query(g)[0]
ds=c[1]+2*c[3]*(g[:,0]-51)+c[4]*(g[:,1]-15);dc=c[2]+c[4]*(g[:,0]-51)+2*c[5]*(g[:,1]-15);slope=np.degrees(np.arctan(np.hypot(ds,dc)))
assert slope.max()<10
polyxy=Polygon([T.xy(*x)for x in list(p.exterior.coords)[:-1]])
clear=polyxy.distance(LineString(T.DATA['connector']['points_m']))
assert clear>.5
out={'source_wall_pvp_objectid':4688376,'source_wall_polygon_sc':list(wall.exterior.coords)[:-1], 'footprint_sc_m':list(p.exterior.coords)[:-1],'footprint_xy_m':list(polyxy.exterior.coords)[:-1],'projected_area_m2':p.area,'source_candidate':'Ordinary upper east mineral terrace interior, explicitly not narrow wall cap or lower pre-event center apron. Old 2016–2020 and 2017 aerial and source PVP edge; no current 2024 stripe surface projected.','model_comparison':fits,'independent_pvp_edge_grade_ids':ids,'pvp_edge_sc_z_m':PVP.tolist(),'pvp_edge_abs_residual_m':pvp_err.tolist(),'held_spatial_blocks':'0.5m x/y blocks hashed mod5, no outlier rejection, same IGN flight','support_grid_points':len(g),'training_point_distance_fraction_le_85cm':float((dist<.85).mean()),'training_point_distance_fraction_le_1p15m':float((dist<1.15).mean()),'training_point_distance_max_m':float(dist.max()),'max_model_grade_deg':float(slope.max()),'mapped_connector_clearance_m':clear,'wall_overlap_m2':0.,'basin_overlap_m2':0.,'limits':'Bounded smooth grade inference, source observed near-field fragmented surface; no measured continuous surface claim. Partial source shadow remains. Actual CP36 selection pending; no render or physical addition at this source study.'}
(D/'east_flank_apron_fit_cp37.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
