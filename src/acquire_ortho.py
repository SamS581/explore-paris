"""Reproducible request for an open IGN BD ORTHO image, separate from the ODbL map database."""
import json, pathlib, urllib.parse, urllib.request, hashlib
from acquire_terrain import to_geo,X0,X1,Y0,Y1
ROOT=pathlib.Path(__file__).resolve().parents[1]
API='https://data.geopf.fr/wms-r/wms'
west,south=to_geo(X0,Y0);east,north=to_geo(X1,Y1)
params={'SERVICE':'WMS','VERSION':'1.3.0','REQUEST':'GetMap','LAYERS':'ORTHOIMAGERY.ORTHOPHOTOS','STYLES':'','CRS':'CRS:84','BBOX':','.join(map(str,(west,south,east,north))),'WIDTH':'2048','HEIGHT':'1707','FORMAT':'image/jpeg'}
url=API+'?'+urllib.parse.urlencode(params)
req=urllib.request.Request(url,headers={'User-Agent':'ExploreParis/0.1 open-data scene reference'})
with urllib.request.urlopen(req,timeout=45) as r:
    data=r.read();mime=r.headers.get_content_type()
assert mime=='image/jpeg' and data[:2]==b'\xff\xd8',(mime,data[:50])
p=ROOT/'data/ortho_ign_open.jpg';p.write_bytes(data)
meta={'source':'IGN BD ORTHO orthophotography','license':'Licence Ouverte 2.0','source_documentation':'https://www.data.gouv.fr/datasets/referentiel-a-grande-echelle-rge','request_url':url,'retrieval_date':'2026-12-29','bounds_xy_m':[X0,Y0,X1,Y1],'bbox_lonlat':[west,south,east,north],'size_px':[2048,1707],'sha256':hashlib.sha256(data).hexdigest(),'limits':'Aerial roof/surface appearance and acquisition shadows, not a ground-level facade texture or precise current imagery date.'}
(ROOT/'data/ortho_ign_meta.json').write_text(json.dumps(meta,indent=2)+'\n');print(len(data),'bytes',meta['sha256'])
