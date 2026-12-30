"""One matched ordinary pre-event lower terrace aerial for semantic checks."""
import pathlib,json,urllib.request,urllib.parse,hashlib
from PIL import Image
from io import BytesIO
R=pathlib.Path(__file__).resolve().parents[1];j=json.load(open(R/'proof/low_gap_orthos_cp48.json'))['images'][0]
u=urllib.parse.urlsplit(j['url']);args=dict(urllib.parse.parse_qsl(u.query,keep_blank_values=True));args['LAYERS']='ORTHOIMAGERY.ORTHOPHOTOS2016-2020';url=urllib.parse.urlunsplit((u.scheme,u.netloc,u.path,urllib.parse.urlencode(args),''))
with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'ExploreParis/0.48 open-data semantic reference'}),timeout=20)as r:b=r.read(1200001);typ=r.headers.get_content_type()
assert typ=='image/jpeg' and b[:2]==b'\xff\xd8' and len(b)<=1200000
im=Image.open(BytesIO(b)).convert('RGB');assert max(v[1]-v[0]for v in im.getextrema())>8
fn='low_gap_lower_ortho_2016-2020_cp48.jpg';(R/'references'/fn).write_bytes(b)
o={**j,'file':fn,'url':url,'sha256':hashlib.sha256(b).hexdigest(),'layer':'2016-2020 pre-event lower terrace','limits':'Official IGN historical aerial for semantic evidence only, date/native resolution and alignment uncertain. No ground-level texture embedding.'}
(R/'proof/low_gap_historic_ortho_cp48.json').write_text(json.dumps(o,indent=2)+'\n');print(o)
