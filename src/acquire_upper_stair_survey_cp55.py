"""Bounded official Paris municipal stair detail map near source upper flank."""
import pathlib,json,gzip,urllib.request,urllib.parse,hashlib
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';root='https://opendata.paris.fr/api/explore/v2.1/catalog/datasets/plan-de-voirie-details-de-batis0'
where="within_distance(geo_point_2d, geom'POINT(2.289142532537002 48.86209470513183)', 19m)"
rows=[];queries=[]
for offset in range(0,400,100):
 url=root+'/records?'+urllib.parse.urlencode({'where':where,'limit':100,'offset':offset,'order_by':'objectid'})
 with urllib.request.urlopen(url,timeout=20)as f:b=f.read(1200001)
 assert len(b)<=1200000
 j=json.loads(b);rows+=j['results'];queries.append({'url':url,'source_sha256':hashlib.sha256(b).hexdigest(),'bytes':len(b)})
 if len(rows)>=j['total_count']or not j['results']:break
assert len(rows)==j['total_count']
p={'source_url':root,'queries':queries,'license':'ODbL, Ville de Paris Direction de la Voirie et des Déplacements, Plan de Voirie','records':rows}
(D/'upper_stair_details_cp55.json.gz').write_bytes(gzip.compress(json.dumps(p,separators=(',',':')).encode(),mtime=0));print(len(rows),sum(q['bytes']for q in queries))
