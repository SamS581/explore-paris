"""Bounded official open aerial of source-measured right pavilion.
Documentary roof outlining only, no photograph texture embedding."""
import pathlib,json,urllib.request,urllib.parse,hashlib,math
from acquire_terrain import to_geo
import terrace_cp2 as T
R=pathlib.Path(__file__).resolve().parents[1]
corners=[T.xy(s,c)for s in (-58,-28)for c in (28,61)];lo=[math.floor(min(p[i]for p in corners))for i in (0,1)];hi=[math.ceil(max(p[i]for p in corners))for i in (0,1)];wh=[int(math.ceil((hi[i]-lo[i])/.08))for i in (0,1)];assert max(wh)<1000
west,south=to_geo(*lo);east,north=to_geo(*hi);out=[]
for layer in ('ORTHOIMAGERY.ORTHOPHOTOS','ORTHOIMAGERY.ORTHOPHOTOS2016-2020'):
 args={'SERVICE':'WMS','VERSION':'1.3.0','REQUEST':'GetMap','LAYERS':layer,'STYLES':'','CRS':'CRS:84','BBOX':','.join(map(str,(west,south,east,north))),'WIDTH':str(wh[0]),'HEIGHT':str(wh[1]),'FORMAT':'image/jpeg'};url='https://data.geopf.fr/wms-r/wms?'+urllib.parse.urlencode(args)
 try:
  with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'ExploreParis/0.40 source roof geometry reference'}),timeout=28)as r:
   assert r.headers.get_content_type()=='image/jpeg';b=r.read(1_500_001);assert len(b)<=1_500_000 and b[:2]==b'\xff\xd8'
  name='palace_right_ortho_'+('current' if layer.endswith('ORTHOPHOTOS')else '2016-2020')+'_cp40.jpg';(R/'references'/name).write_bytes(b)
  out.append({'source':'IGN BD ORTHO, Licence Ouverte 2.0','layer':layer,'url':url,'bounds_xy_m':[*lo,*hi],'requested_px':wh,'file':name,'sha256':hashlib.sha256(b).hexdigest(),'limits':'Roof relief displacement, imagery alignment and actual capture date/native GSD uncertain; documentary outlining only.'})
 except Exception as e:out.append({'layer':layer,'url':url,'unavailable':str(e)})
(R/'proof/right_palace_ortho_cp40.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
