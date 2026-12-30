"""Bounded municipal source sidewalk, road and line/height survey near far
crosswalk exit; exact source footprint without fake curb.
"""
import pathlib,urllib.request,urllib.parse,json,gzip,hashlib,concurrent.futures
from acquire_terrain import to_geo
import terrace_cp2 as T
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';root='https://opendata.paris.fr/api/explore/v2.1/catalog/datasets/'
lon,lat=to_geo(*T.xy(192.2,40.2));sets=[('plan-de-voirie-trottoirs-emprises','sidewalk','geo_shape',20,None),('plan-de-voirie-chaussees','road','geo_shape',20,'objectid'),('plan-de-voirie-trottoirs','lines','geo_point_2d',12,'objectid'),('plan-de-voirie-points-de-nivellement-etiquettes','levels','geo_point_2d',14,'id')]
def fetch(url):
 with urllib.request.urlopen(url,timeout=25)as r:b=r.read(2_000_001)
 assert len(b)<2_000_000
 if b[:2]==b'\x1f\x8b':b=gzip.decompress(b)
 return b,json.loads(b)
def get(item):
 ds,name,geo,radius,order=item;q=f"within_distance({geo}, geom'POINT({lon} {lat})', {radius}m)";rows=[];calls=[]
 for off in range(0,500,100):
  a={'where':q,'limit':100,'offset':off}
  if order:a['order_by']=order
  u=root+ds+'/records?'+urllib.parse.urlencode(a);b,j=fetch(u);rows+=j['results'];calls.append({'url':u,'sha256':hashlib.sha256(b).hexdigest(),'bytes':len(b),'count':len(j['results'])})
  if len(rows)>=j['total_count']:break
 assert len(rows)==j['total_count'] and len(rows)<500
 _,m=fetch(root+ds);meta=m['metas']['default'];assert 'ODbL' in meta['license']
 O={'source_url':root+ds,'license':meta['license'],'publisher':meta.get('publisher'),'queries':calls,'records':rows};(D/f'crosswalk_far_edge_{name}_cp76.json.gz').write_bytes(gzip.compress(json.dumps(O,separators=(',',':')).encode(),mtime=0));print(name,len(rows),flush=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=2)as e:list(e.map(get,sets))
