"""Bounded actual municipal mapped pedestrian crossing source near old eye
support proxies, no assumed painted crosswalk."""
import pathlib,urllib.request,urllib.parse,json,gzip,hashlib
from acquire_terrain import to_geo
import terrace_cp2 as T
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';root='https://opendata.paris.fr/api/explore/v2.1/catalog/datasets/plan-de-voirie-passages-pietons'
lon,lat=to_geo(*T.xy(192.2,35.8));q=f"within_distance(geo_shape, geom'POINT({lon} {lat})', 30m)"
u=root+'/records?'+urllib.parse.urlencode({'where':q,'limit':100})
with urllib.request.urlopen(u,timeout=25)as r:b=r.read(2_000_001)
assert len(b)<2_000_000
if b[:2]==b'\x1f\x8b':b=gzip.decompress(b)
j=json.loads(b);assert len(j['results'])==j['total_count']
with urllib.request.urlopen(root,timeout=25)as r:m=r.read(2_000_001)
if m[:2]==b'\x1f\x8b':m=gzip.decompress(m)
meta=json.loads(m)['metas']['default'];assert 'ODbL' in meta['license']
O={'source_url':u,'source_sha256':hashlib.sha256(b).hexdigest(),'license':meta['license'],'publisher':meta['publisher'],'records':j['results']}
(D/'outer_distal_crosswalk_cp74.json.gz').write_bytes(gzip.compress(json.dumps(O,separators=(',',':')).encode(),mtime=0));print('municipal pedestrian crossing records',len(j['results']),flush=True)
