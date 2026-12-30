"""Bounded Ville de Paris municipal plan, distal crescent only; no bulk export."""
import urllib.request,urllib.parse,json,pathlib,gzip,hashlib,concurrent.futures
D=pathlib.Path(__file__).resolve().parents[1]/'data';root='https://opendata.paris.fr/api/explore/v2.1/catalog/datasets/'
Q="within_distance(geo_point_2d, geom'POINT(2.2905113551509775 48.86081577229624)', 35m)"
S=[('plan-de-voirie-points-de-nivellement-etiquettes','id','altitudes'),('plan-de-voirie-murs','objectid','walls'),('plan-de-voirie-details-de-batis0','objectid','details')]
def get(s):
 ds,order,name=s;rows=[];calls=[]
 for offset in range(0,1000,100):
  a={'where':Q,'limit':100,'offset':offset,'order_by':order};url=root+ds+'/records?'+urllib.parse.urlencode(a)
  with urllib.request.urlopen(url,timeout=25)as r:b=r.read(2_000_001)
  assert len(b)<=2_000_000;j=json.loads(b);count=j['total_count'];rows+=j['results'];calls.append({'url':url,'source_sha256':hashlib.sha256(b).hexdigest(),'bytes':len(b),'count':len(j['results'])})
  if len(rows)>=count or not j['results']:break
 assert len(rows)==count
 out={'source_url':root+ds,'queries':calls,'license':'ODbL, Ville de Paris Direction Voirie et Déplacements Plan de Voirie; historic projection limitations, not new survey-grade coordinates','records':rows}
 (D/f'distal_basin_survey_{name}_cp62.json.gz').write_bytes(gzip.compress(json.dumps(out,separators=(',',':')).encode(),mtime=0));print(ds,count,sum(r['bytes']for r in calls),flush=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=3)as e:
 for f in [e.submit(get,s)for s in S]:
  try:f.result()
  except Exception as x:print(type(x).__name__,x,flush=True)
