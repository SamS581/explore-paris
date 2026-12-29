"""Bounded municipal PVP survey lines and labels at central lower stair cluster, independent
of prior lower-fountain survey. Public ODbL, 35m query, max 12 pages per layer."""
import urllib.request,urllib.parse,json,pathlib,gzip,hashlib,concurrent.futures
D=pathlib.Path(__file__).resolve().parents[1]/'data'
root='https://opendata.paris.fr/api/explore/v2.1/catalog/datasets/'
Q="within_distance(geo_point_2d, geom'POINT(2.28943 48.86166)', 35m)"
S=[('plan-de-voirie-points-de-nivellement-etiquettes','id','cluster_survey_altitudes_cp22.json.gz'),('plan-de-voirie-murs','objectid','cluster_survey_walls_cp22.json.gz'),('plan-de-voirie-details-de-batis0','objectid','cluster_survey_building_details_cp22.json.gz')]
def acquire(s):
 ds,order,name=s
 rows=[];calls=[]
 for offset in range(0,1200,100):
  q={'where':Q,'limit':100,'offset':offset,'order_by':order}
  url=root+ds+'/records?'+urllib.parse.urlencode(q)
  with urllib.request.urlopen(url,timeout=30)as r:data=r.read(2*1024*1024+1)
  assert len(data)<=2*1024*1024
  j=json.loads(data);count=j['total_count'];rows+=j['results'];calls.append({'url':url,'source_sha256':hashlib.sha256(data).hexdigest(),'bytes':len(data)})
  if len(rows)>=count or not j['results']:break
 assert len(rows)==count and len({str(x['geo_point_2d']) for x in rows})==count,(ds,len(rows),count)
 p={'source_url':root+ds,'queries':calls,'license':'ODbL, Ville de Paris Direction de la Voirie et des Déplacements, Plan de Voirie','records':rows}
 (D/name).write_bytes(gzip.compress(json.dumps(p,separators=(',',':')).encode(),mtime=0));print(ds,count,sum(x['bytes']for x in calls),flush=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:
 for f in [ex.submit(acquire,s)for s in S]:
  try:f.result()
  except Exception as e:print(type(e).__name__,e,flush=True)
