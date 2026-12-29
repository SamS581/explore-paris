"""Acquire provider CC0 generic worn asphalt (not photograph of Paris).
Pin 1K provider MD5 and SHA256, bounded 3-file download."""
import pathlib,urllib.request,json,hashlib
ROOT=pathlib.Path(__file__).resolve().parents[1];D=ROOT/'materials'
asset='asphalt_03';agent='ExploreParis/1.0 (https://github.com/SamS581/explore-paris; educational physical scene prototype)'
def fetch(url):
 with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':agent}),timeout=30)as r:return r.read(5_000_001)
u='https://api.polyhaven.com/files/'+asset;mp=D/(asset+'_file_manifest.json')
if not mp.exists():mp.write_bytes(fetch(u))
m=json.loads(mp.read_text());files=[]
for role,k in [('diff','Diffuse'),('normal','nor_gl'),('rough','Rough')]:
 v=m[k]['1k']['jpg'];assert v['size']<=5_000_000;q=D/f'{asset}_{role}_1k.jpg'
 if not q.exists():q.write_bytes(fetch(v['url']))
 b=q.read_bytes();assert len(b)==v['size']and hashlib.md5(b).hexdigest()==v['md5']
 files.append({'path':q.name,'role':role,'url':v['url'],'size':len(b),'source_md5':v['md5'],'sha256':hashlib.sha256(b).hexdigest()})
source={'asset':asset,'author':'Charlotte Baglioni (photography); Dario Barresi (processing)','license':'CC0 1.0','asset_url':'https://polyhaven.com/a/asphalt_03','provider_license':'https://polyhaven.com/license','manifest_url':u,'scale_m':2.0,'files':files,'limits':'Generic scanned asphalt analogue; source actual Paris walkway color and aggregate are not directly measured by this asset. No provider sample render reused. Powered by Poly Haven.'}
(D/'asphalt_sources_cp11.json').write_text(json.dumps(source,indent=2)+'\n')
print(json.dumps(source,indent=2))
