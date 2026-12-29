"""Acquire a bounded official IGN open-license ortho for source semantics,
not as baked ground-level texture. Request 5cm sampling, not native accuracy."""
import pathlib,json,urllib.parse,urllib.request,hashlib,math
from acquire_terrain import to_geo
import terrace_cp2 as T
R=pathlib.Path(__file__).resolve().parents[1];P=R/'proof';REF=R/'references'
corners=[T.xy(s,c)for s in (42,78)for c in (-17,31)];lo=[math.floor(min(q[i]for q in corners))for i in (0,1)];hi=[math.ceil(max(q[i]for q in corners))for i in (0,1)]
west,south=to_geo(*lo);east,north=to_geo(*hi);wh=[math.ceil((hi[i]-lo[i])/.05)for i in (0,1)]
assert max(wh)<1500
param={'SERVICE':'WMS','VERSION':'1.3.0','REQUEST':'GetMap','LAYERS':'ORTHOIMAGERY.ORTHOPHOTOS','STYLES':'','CRS':'CRS:84','BBOX':','.join(map(str,(west,south,east,north))),'WIDTH':str(wh[0]),'HEIGHT':str(wh[1]),'FORMAT':'image/jpeg'}
url='https://data.geopf.fr/wms-r/wms?'+urllib.parse.urlencode(param)
with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'ExploreParis/0.28 open-data semantic reference'}),timeout=30)as r:
 assert r.headers.get_content_type()=='image/jpeg';b=r.read(3*1024*1024+1)
assert len(b)<=3*1024*1024 and b[:2]==b'\xff\xd8'
(REF/'apron_ign_ortho_cp28.jpg').write_bytes(b)
j={'source':'IGN BD ORTHO','license':'Licence Ouverte 2.0','url':url,'bounds_xy_m':[*lo,*hi],'size_px':wh,'sha256':hashlib.sha256(b).hexdigest(),'limits':'Open official aerial source for material semantics only, date/native resolution and image alignment uncertain. No ground-level texture embedding.'}
(P/'apron_ortho_cp28.json').write_text(json.dumps(j,indent=2)+'\n');print(j)
