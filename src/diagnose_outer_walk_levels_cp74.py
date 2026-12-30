"""Independent outer curb survey source expansion; additional actual levels
but no new reliable paired curb marks in prior rejected arc."""
import pathlib,json,gzip,numpy as np,hashlib
from scipy.spatial import cKDTree
from shapely.geometry import Point,LineString
from acquire_terrain import to_xy
import terrace_cp2 as T
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data'
J=json.load(open(D/'distal_curved_curb_source_cp70.json'));E=LineString(J['exact_boundary_sc_m']);P=D/'outer_walk_levels_cp74.json.gz';S=json.load(gzip.open(P,'rt'));old=json.load(gzip.open(D/'distal_basin_survey_altitudes_cp62.json.gz','rt'));oldids={r['id']for r in old['records']}
r=S['records'];a=np.array([T.station(to_xy(*x['geo_shape']['geometry']['coordinates']))for x in r]);z=np.array([x['altitude_en_metre']-T.DATUM for x in r]);pairs=[]
for i,j in sorted(cKDTree(a).query_pairs(.16)):
 d=np.linalg.norm(a[i]-a[j]);h=abs(z[i]-z[j]);p=(a[i]+a[j])*.5;arc=E.project(Point(p));dst=E.distance(Point(p))
 if .04<h<.25 and dst<.25 and 174<p[0]<205:
  pairs.append({'arc_m':arc,'pair_separation_m':float(d),'pair_height_difference_m':float(h),'source_ids':[r[i]['id'],r[j]['id']],'source_sc_m':[a[i].tolist(),a[j].tolist()],'source_z_m':[float(z[i]),float(z[j])],'previous_source_ids':bool(r[i]['id']in oldids and r[j]['id']in oldids)})
new=[{'id':v['id'],'station_cross_m':a[i].tolist(),'source_z_m':float(z[i])}for i,v in enumerate(r)if v['id']not in oldids]
O={'additional_source_sha256':hashlib.sha256(P.read_bytes()).hexdigest(),'source_count':len(r),'new_label_count':len(new),'source_pairs_near_exact_curb':pairs,'new_label_records':new,'new_pair_count':sum(not p['previous_source_ids']for p in pairs),'limits':'Independent new municipal query centered near actual outer curb, no new paired curb marks outside existing source. Additional single levels usable on ground source validation, not proof of new curb height. Retain prior rejected missing arc, no invented continuation.'}
(D/'outer_walk_level_diagnostic_cp74.json').write_text(json.dumps(O,indent=2)+'\n');print('labels',len(r),'new',len(new),'paired',len(pairs),'new pairs',O['new_pair_count'])
