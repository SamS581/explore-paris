"""Fit three source-bounded upper cascade faces and only spatially supported
mapped level water regions. No pedestrian route/steps, no inferred water jets.
Original photos documentary; heights from IGN class2 same-flight holdouts.
"""
import pathlib,json,gzip
import numpy as np
from shapely.geometry import Polygon,box,LineString
import shapely
from scipy.spatial import cKDTree
import terrace_cp2 as t
from acquire_terrain import to_xy
ROOT=pathlib.Path(__file__).resolve().parents[1]
D=np.load(ROOT/'data/lidar_fountain_crop_cp8_05m_open.npz')
P=D['local_xyz_m'][D['classification']==2].astype(float)
S,C=((P[:,:2]-t.A)@np.array([t.U,t.V]).T).T
Z=P[:,2];Q=np.c_[S,C]
hold=(np.floor(S/.4).astype(int)*13+np.floor(C/.4).astype(int)*19)%5==0
pvp=json.load(gzip.open(ROOT/'data/cluster_survey_building_details_cp22.json.gz','rt'))
pvp=next(r for r in pvp['records'] if r['objectid']==13355469)
r=[t.station(to_xy(*p))for p in pvp['geo_shape']['geometry']['coordinates']]
a,b=r[4],r[5];rear_width=float(np.linalg.norm(np.subtract(a,b)));c0,c1=sorted([a[1],b[1]])
def pvps(c):return a[0]+(b[0]-a[0])*(c-a[1])/(b[1]-a[1])
head=Polygon([t.station(q) for q in t.BASIN_PLANES[0]['ring_m']]).intersection(box(68.8,-35,73.,35))
pools=sorted(head.geoms,key=lambda p:p.centroid.y)
assert len(pools)==3
def fit(mask,label):
 tr=np.flatnonzero(mask&~hold);he=np.flatnonzero(mask&hold)
 assert len(tr)>=20 and len(he)>=5,(label,len(tr),len(he))
 h=float(np.median(Z[tr]));e=abs(Z[he]-h)
 rec={'label':label,'train':len(tr),'held':len(he),'median_rel_z_m':h,'held_p90_m':float(np.quantile(e,.9)),'held_max_m':float(e.max()),'held_spatial_blocks':len(set(zip(np.floor(S[he]/.4).astype(int),np.floor(C[he]/.4).astype(int)))),'held_cross_extent_m':[float(C[he].min()),float(C[he].max())]}
 assert rec['held_p90_m']<=.14,(label,rec)
 return h,rec,tr,he
faces=[];flats=[];water=[]
for i,p in enumerate(pools):
 ring=list(p.exterior.coords)[:-1]
 # True upstream boundary from OSM polygon, not synthetic clip.
 edge=min([(x,y)for x,y in zip(ring,ring[1:]+ring[:1]) if max(x[0],y[0])<69.3],key=lambda e:sum(q[0]for q in e))
 (s0,l),(s1,u)=sorted(edge,key=lambda q:q[1]);lo=max(c0,l);hi=min(c1,u)
 assert hi-lo>3
 front=lambda c:s0+(s1-s0)*(c-l)/(u-l)
 rough=(7.83 if i==1 else 9.7)
 m=(C>=lo+.1)&(C<=hi-.1)
 ztop,rt,_,_=fit(m&(S>=67.2)&(S<=68.9)&(Z>10.12)&(Z<10.58),f'crest {i}')
 zbase,rb,_,_=fit(m&(S>=69.25)&(S<=70.8)&(abs(Z-rough)<.22),f'base {i}')
 assert ztop-zbase>.4
 # Survey confirms rear detail alignment; measured transition is at mapped
 # upstream pool outline about 0.8–1.1m ahead, not on the rear line.
 # Face is only the actual downstream discontinuity; rear cap is a narrow
 # original inferred mineral coping between both independently mapped edges.
 # No cover on cross-axis gaps occupied by separated non-pool piers.
 q=[(front(lo),lo),(front(hi),hi)]
 cap=[(pvps(lo),lo),(front(lo),lo),(front(hi),hi),(pvps(hi),hi)]
 # Verify actual transition samples, independent of fit datum separation.
 nlo=(S>=68.5)&(S<69.0)&m&(abs(Z-ztop)<.16)
 nhi=(S>=69.15)&(S<=69.8)&m&(abs(Z-zbase)<.16)
 assert nlo.sum()>=1 and nhi.sum()>=5,(i,nlo.sum(),nhi.sum())
 faces.append({'name':f'CP35 mapped upper cascade face {i}','pool_outline':'way/79738429','rear_pvp_objectid':13355469,'front_xy_m':[t.xy(*x)for x in q],'cap_xy_m':[t.xy(*x)for x in cap],'width_m':float(np.linalg.norm(np.subtract(q[1],q[0]))),'crest_rel_z_m':ztop,'toe_rel_z_m':zbase,'crest_validation':rt,'base_validation':rb,'front_edge_station_interval_m':[front(lo),front(hi)],'rear_edge_station_interval_m':[pvps(lo),pvps(hi)],'measured_crest_near_edge_points':int(nlo.sum()),'measured_toe_near_edge_points':int(nhi.sum()),'construction':'Inferred vertical stone fascia constrained by independent mapped edge and observed adjacent grade levels; narrow modeled coping, not a direct wall scan.'})
# Only complete footprint when source floor support is dense. Keep sparse
# existing central and right pool water patches untouched when not qualified.
for label,p,h in [(f'head_{i}',p,7.83 if i==1 else 9.70) for i,p in enumerate(pools)]+[(b['source'],Polygon([t.station(q)for q in b['ring_m']]),9.70)for b in t.BASIN_PLANES if b['source'] in ('way/79738437','way/79738438')]:
 m=shapely.contains_xy(p.buffer(-.1),S,C)&(abs(Z-h)<.2)
 lev,rec,tr,he=fit(m,label)
 x,y=np.meshgrid(np.arange(p.bounds[0]+.125,p.bounds[2],.25),np.arange(p.bounds[1]+.125,p.bounds[3],.25));grid=np.c_[x.ravel(),y.ravel()];grid=grid[shapely.contains_xy(p,*grid.T)]
 dist=cKDTree(Q[tr]).query(grid)[0];sup=float(np.mean(dist<.85));rec.update(area_m2=p.area,support_grid_points=len(grid),training_distance_le_85cm_fraction=sup,training_distance_max_m=float(dist.max()),accepted=(sup>=.95 and rec['held_p90_m']<=.11),limits='Dense same-flight class2 floor, not measured free water surface; source photos confirm pools but no contemporary water level.')
 flats.append(rec)
 if rec['accepted']:
  water.append({'label':label,'ring_xy_m':[t.xy(*q)for q in list(p.exterior.coords)[:-1]],'water_rel_z_m':lev+.12,'measured_floor_rel_z_m':lev,'area_m2':p.area,'water_basis':'Modeled inactive water level 12cm above measured floor median; mapped polygon, not a measured actual water elevation.'})
# Only well-sampled outer edges of the fully supported western footprint.
side=next(b for b in t.BASIN_PLANES if b['source']=='way/79738437')
poly=Polygon([t.station(q)for q in side['ring_m']]);ring=list(poly.exterior.coords)[:-1]
side_fascia=[];side_reject=[]
for i,(a,b) in enumerate(zip(ring,ring[1:]+ring[:1])):
 seg=LineString([a,b]);neighbor=seg.buffer(.9).intersection(poly.buffer(.9).difference(poly.buffer(.04)))
 m=shapely.contains_xy(neighbor,S,C)&(Z>=10.15)&(Z<=10.5)
 if (m&~hold).sum()<20 or (m&hold).sum()<5:
  side_reject.append({'edge_index':i,'reason':'insufficient upper rim samples','sample_count':int(m.sum())});continue
 top,rec,tr,he=fit(m,'side_rim_'+str(i));base=next(x['measured_floor_rel_z_m']for x in water if x['label']==side['source'])
 if rec['held_p90_m']>.10 or top-base<.4:
  side_reject.append({'edge_index':i,'reason':'held level/height gate','validation':rec});continue
 # The photo shows continuous stone boundary. Constrain inner face to exact
 # mapped perimeter; coping only 0.12m into mapped basin, never into path.
 v=np.array(b)-a;v=v/np.linalg.norm(v);normal=np.array([-v[1],v[0]])
 mid=(np.array(a)+b)/2
 if not poly.contains(shapely.Point(mid+normal*.1)):normal=-normal
 qa=np.array(a)+normal*.12;qb=np.array(b)+normal*.12
 side_fascia.append({'edge_index':i,'outline_xy_m':[t.xy(*x)for x in (a,b)],'coping_inner_xy_m':[t.xy(*x)for x in (qa,qb)],'width_m':seg.length,'crest_rel_z_m':top,'toe_rel_z_m':base,'validation':rec})
import gzip
mapped=json.load(gzip.open(ROOT/'data/osm_extract_odbl.json.gz','rt'))
route=LineString(mapped['route']['points_m'])
connector=LineString(t.DATA['connector']['points_m'])
candidate_shapes=[Polygon(p['cap_xy_m'])for p in faces]+[LineString(p['outline_xy_m']).buffer(.12)for p in side_fascia]+[Polygon(p['ring_xy_m'])for p in water]
clearances={'mapped_route_m':min(p.distance(route)for p in candidate_shapes),'mapped_connector_m':min(p.distance(connector)for p in candidate_shapes)}
assert min(clearances.values())>.5,clearances
res={'sources':{'city_plan':pvp['objectid'],'source_osm_basin':'way/79738429 and exact side basin polygons','ign_lidar':'CP8 IGN LiDAR HD 2023-03-03 classified ground; Open Licence 2.0','documentary':'proof/cascade_reference_sources_cp35.json; photos show differentiated lower water tiers, stone coping, no exact photo geometry or texture copied. City Paris official fountain https://www.paris.fr/lieux/jardins-du-trocadero-1789 and official 2019 PDF https://cdn.paris.fr/paris/2019/07/24/7e2c20470d877e562b6b2971dd950958.pdf describe water cascade.'},'spatial_holdout':'Frozen 0.4m xy block hash mod5; held points independent of this fit, not an independent flight. Measured ground classes only.','municipal_rear_width_m':rear_width,'route_clearances':clearances,'fascia':faces,'side_fascia':side_fascia,'side_rejected_edges':side_reject,'floor_candidates':flats,'accepted_water':water,'accepted_water_area_m2':sum(r['area_m2']for r in water),'limits':'Nonwalkable visual basin structures only. The two approximately 1m piers between the three front faces, temporary roof, artwork, jets and unqualified water footprints remain unmodeled/unchanged. Source elevations cannot establish exact coping profile or current water operation. Existing actual ground mesh unchanged.'}
(ROOT/'data/source_cascade_cp35.json').write_text(json.dumps(res,indent=2)+'\n')
print(json.dumps({'fascia':[(x['width_m'],x['crest_rel_z_m'],x['toe_rel_z_m'],x['crest_validation']['held_p90_m'],x['base_validation']['held_p90_m'])for x in faces],'floor_candidates':flats,'accepted_water_area_m2':res['accepted_water_area_m2'],'side_fascia':side_fascia,'side_reject':side_reject},indent=2))
