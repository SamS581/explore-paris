"""Bounded official municipal detail/wall geometry around right Palace front."""
import pathlib,json,gzip,urllib.request,urllib.parse,hashlib,concurrent.futures
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';root='https://opendata.paris.fr/api/explore/v2.1/catalog/datasets/'
where="within_distance(geo_point_2d, geom'POINT(2.2888406929917946 48.86250419512969)', 25m)"
def get(ds,name):
 rows=[];queries=[]
 for offset in range(0,500,100):
  url=root+ds+'/records?'+urllib.parse.urlencode({'where':where,'limit':100,'offset':offset,'order_by':'objectid'})
  with urllib.request.urlopen(url,timeout=20)as f:b=f.read(1200001)
  assert len(b)<=1200000
  j=json.loads(b);rows+=j['results'];queries.append({'url':url,'source_sha256':hashlib.sha256(b).hexdigest(),'bytes':len(b)})
  if len(rows)>=j['total_count']or not j['results']:break
 assert len(rows)==j['total_count']
 p={'source_url':root+ds,'queries':queries,'license':'ODbL, Ville de Paris Direction de la Voirie et des Déplacements, Plan de Voirie','records':rows}
 (D/name).write_bytes(gzip.compress(json.dumps(p,separators=(',',':')).encode(),mtime=0));print(ds,len(rows),sum(q['bytes']for q in queries),flush=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=2)as ex:
 for f in [ex.submit(get,'plan-de-voirie-details-de-batis0','right_palace_detail_survey_cp56.json.gz'),ex.submit(get,'plan-de-voirie-murs','right_palace_wall_survey_cp56.json.gz')]:
  try:f.result()
  except Exception as e:print(type(e).__name__,e)
