"""Bounded independent municipal paired elevation labels along outer curb."""
import pathlib,urllib.request,urllib.parse,json,gzip,hashlib
from acquire_terrain import to_geo
import terrace_cp2 as T
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';root='https://opendata.paris.fr/api/explore/v2.1/catalog/datasets/plan-de-voirie-points-de-nivellement-etiquettes'
lon,lat=to_geo(*T.xy(185.,31.15));q=f"within_distance(geo_point_2d, geom'POINT({lon} {lat})', 24m)";rows=[];queries=[]
for off in range(0,1000,100):
 u=root+'/records?'+urllib.parse.urlencode({'where':q,'limit':100,'offset':off,'order_by':'id'})
 with urllib.request.urlopen(u,timeout=25)as r:b=r.read(2_000_001)
 assert len(b)<2_000_000
 if b[:2]==b'\x1f\x8b':b=gzip.decompress(b)
 j=json.loads(b);rows+=j['results'];queries.append({'url':u,'sha256':hashlib.sha256(b).hexdigest(),'count':len(j['results'])})
 if len(rows)>=j['total_count']:break
assert len(rows)==j['total_count'] and len(rows)<600
O={'source_url':root,'license':'Ville de Paris Plan de Voirie, Open Database License (ODbL) previously verified source dataset','queries':queries,'records':rows}
(D/'outer_walk_levels_cp74.json.gz').write_bytes(gzip.compress(json.dumps(O,separators=(',',':')).encode(),mtime=0));print(len(rows),lon,lat,flush=True)
