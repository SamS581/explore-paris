"""Bounded IGN open-license orthophotos of only distal exterior garden.
Use plan interpretation only; no aerial source pixels in scene.
"""
import pathlib,json,urllib.parse,urllib.request,hashlib,math
from acquire_terrain import to_geo
import terrace_cp2 as T
from PIL import Image
from io import BytesIO
R=pathlib.Path(__file__).resolve().parents[1];P=R/'proof';REF=R/'references'
corners=[T.xy(s,c)for s in (178,213)for c in (-10,31)];lo=[math.floor(min(q[i]for q in corners))for i in (0,1)];hi=[math.ceil(max(q[i]for q in corners))for i in (0,1)]
west,south=to_geo(*lo);east,north=to_geo(*hi);wh=[math.ceil((hi[i]-lo[i])/.09)for i in (0,1)];assert max(wh)<1600
out=[]
for year in('2017','2016-2020','2021-2023'):
 q={'SERVICE':'WMS','VERSION':'1.3.0','REQUEST':'GetMap','LAYERS':'ORTHOIMAGERY.ORTHOPHOTOS'+year,'STYLES':'','CRS':'CRS:84','BBOX':','.join(map(str,(west,south,east,north))),'WIDTH':str(wh[0]),'HEIGHT':str(wh[1]),'FORMAT':'image/jpeg'}
 url='https://data.geopf.fr/wms-r/wms?'+urllib.parse.urlencode(q);name=f'distal_exterior_ortho_{year}_cp63.jpg'
 try:
  with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'ExploreParis source plan basin reference'}),timeout=25)as r:b=r.read(2_000_001);typ=r.headers.get_content_type()
  assert typ=='image/jpeg' and len(b)<=2_000_000 and b[:2]==b'\xff\xd8';im=Image.open(BytesIO(b));assert im.size==tuple(wh)
  (REF/name).write_bytes(b);out.append({'epoch_layer':year,'file':name,'url':url,'bounds_xy_m':[*lo,*hi],'size_px':wh,'sha256':hashlib.sha256(b).hexdigest(),'license':'IGN Licence Ouverte 2.0; plan interpretation only, requested 9cm not native ground accuracy, date/epoch coverage uncertain.'});print(year,len(b),im.size,flush=True)
 except Exception as e:out.append({'epoch_layer':year,'url':url,'unavailable':str(e)});print(year,e,flush=True)
(P/'distal_exterior_ortho_epochs_cp63.json').write_text(json.dumps(out,indent=2)+'\n')
