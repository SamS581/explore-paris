"""Two bounded official IGN aerial context crops for local surface semantics only."""
import pathlib,json,urllib.parse,urllib.request,hashlib,math
from acquire_terrain import to_geo
import terrace_cp2 as T
R=pathlib.Path(__file__).resolve().parents[1];P=R/'proof';REF=R/'references';results=[]
for name,ss,cc in [('lower',(65,83),(26,47)),('upper',(7,22),(15,29))]:
 corners=[T.xy(s,c)for s in ss for c in cc];lo=[math.floor(min(q[i]for q in corners))for i in (0,1)];hi=[math.ceil(max(q[i]for q in corners))for i in (0,1)]
 west,south=to_geo(*lo);east,north=to_geo(*hi);wh=[math.ceil((hi[i]-lo[i])/.05)for i in (0,1)]
 assert max(wh)<1000
 param={'SERVICE':'WMS','VERSION':'1.3.0','REQUEST':'GetMap','LAYERS':'ORTHOIMAGERY.ORTHOPHOTOS','STYLES':'','CRS':'CRS:84','BBOX':','.join(map(str,(west,south,east,north))),'WIDTH':str(wh[0]),'HEIGHT':str(wh[1]),'FORMAT':'image/jpeg'}
 url='https://data.geopf.fr/wms-r/wms?'+urllib.parse.urlencode(param)
 with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'ExploreParis/0.48 open-data semantic reference'}),timeout=20)as r:
  assert r.headers.get_content_type()=='image/jpeg';b=r.read(2*1024*1024+1)
 assert len(b)<=2*1024*1024 and b[:2]==b'\xff\xd8'
 fn=f'low_gap_{name}_ortho_cp48.jpg';(REF/fn).write_bytes(b)
 results.append({'file':fn,'source':'IGN BD ORTHO','license':'Licence Ouverte 2.0','url':url,'bounds_xy_m':[*lo,*hi],'size_px':wh,'sha256':hashlib.sha256(b).hexdigest(),'limits':'Official aerial image documentary material semantics only, date/native resolution and alignment uncertain. No ground-level source pixels embedded.'})
 (P/'low_gap_orthos_cp48.json').write_text(json.dumps({'images':results},indent=2)+'\n')
print(results)
