"""Bounded ODbL PVP sampling around the local Trocadero camera cell. Record
requests; no broad export. Individual page caps 100 records, 2MiB.
"""
import urllib.request,urllib.parse,json,pathlib,gzip,hashlib,concurrent.futures
D=pathlib.Path(__file__).resolve().parents[1]/'data'
root='https://opendata.paris.fr/api/explore/v2.1/catalog/datasets/'
Q="within_distance(geo_point_2d, geom'POINT(2.29055 48.86115)', 60m)"
S=[('plan-de-voirie-points-de-nivellement-etiquettes','id','survey_altitudes_cp16_60m.json.gz'),('plan-de-voirie-points-de-nivellement-reperes',None,'survey_markers_cp16_60m.json.gz'),('plan-de-voirie-murs','objectid','survey_walls_cp16_60m.json.gz')]
def acquire(s):
 ds,order,name=s
 allrows=[];calls=[];count=None
 for offset in range(0,1200,100):
  q={'where':Q,'limit':100,'offset':offset}
  if order:q['order_by']=order
  url=root+ds+'/records?'+urllib.parse.urlencode(q)
  with urllib.request.urlopen(url,timeout=30) as r:data=r.read(2*1024*1024+1)
  assert len(data)<=2*1024*1024
  j=json.loads(data);count=j['total_count'];rows=j['results']
  allrows+=rows;calls.append({'url':url,'source_sha256':hashlib.sha256(data).hexdigest(),'bytes':len(data),'records':len(rows)})
  if offset+len(rows)>=count or not rows:break
 assert len(allrows)==count and len({str(r['geo_point_2d']) for r in allrows})==count, (ds,len(allrows),count)
 payload={'source_url':root+ds,'queries':calls,'license':'ODbL, Ville de Paris Direction de la Voirie et des Déplacements, Plan de Voirie','records':allrows}
 (D/name).write_bytes(gzip.compress(json.dumps(payload,separators=(',',':')).encode(),mtime=0))
 print(ds,count,sum(p['bytes'] for p in calls),flush=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:
 for f in [ex.submit(acquire,s) for s in S]:
  try:f.result()
  except Exception as e:print(type(e).__name__,e,flush=True)
