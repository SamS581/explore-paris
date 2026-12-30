"""Official provider direct 1K maps, documented 4K links and resolution option.
API manifest blocked (403); verify direct image format/dimensions and local SHA;
do not claim unavailable provider MD5 verification."""
import pathlib,urllib.request,json,hashlib,concurrent.futures
from PIL import Image
from io import BytesIO
R=pathlib.Path(__file__).resolve().parents[1];D=R/'materials';root='https://dl.polyhaven.org/file/ph-assets/Textures/jpg/1k/rock_01/'
def get(role,k):
 url=root+'rock_01_'+k+'_1k.jpg'
 with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'ExploreParis/0.58 CC0 asset reference'}),timeout=22)as r:b=r.read(2000001);typ=r.headers.get_content_type()
 assert typ=='image/jpeg'and b[:2]==b'\xff\xd8'and len(b)<2000000
 im=Image.open(BytesIO(b));assert im.size==(1024,1024);im.verify()
 fn=f'rock_01_{role}_1k.jpg';(D/fn).write_bytes(b);return {'role':role,'file':fn,'url':url,'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest(),'dimensions_px':[1024,1024]}
with concurrent.futures.ThreadPoolExecutor(max_workers=3)as ex:
 files=list(ex.map(lambda q:get(*q),[('diff','diff'),('normal','nor_gl'),('rough','rough')]))
o={'asset':'Rock 01','provider':'Poly Haven','author':'Rob Tuytel','license':'CC0 1.0','asset_url':'https://polyhaven.com/a/rock_01','license_url':'https://polyhaven.com/license','physical_tile_width_m':1.5,'files':files,'provider_manifest':'API endpoint returned HTTP403; direct provider files verified JPEG format, 1024² and local SHA256, no provider MD5 claim. Official asset page advertises 1K option and same download path at 4K.','limits':'Provider smooth grey natural stone appearance analogue, not exact Palais material. No site photo texture.'}
(D/'palace_stone_grain_source_cp58.json').write_text(json.dumps(o,indent=2)+'\n');print(o)
