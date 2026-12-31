"""CP110 bounded licensed PBR material metadata and initial diffuse only.
No native scene. Provider physical scale preserved, source mineral not claimed.
Metadata stage always precedes any download; one diffuse only after explicit
flag and source gate. No normal/roughness acquisition in this script."""
import pathlib,json,hashlib,urllib.request,argparse
from urllib.parse import urlparse
from PIL import Image
from io import BytesIO
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof';M=R/'materials'
P=argparse.ArgumentParser();P.add_argument('--diffuse',action='store_true');A=P.parse_args()
def sha(b):return hashlib.sha256(b).hexdigest()
s=F/'upper_parvis_slab_source_scale_cp110.json';assert sha(s.read_bytes())=='2fc6fe30edf6df113505f9cdc44fad9788c7d11cb94e69dceaeb55d3f731d878'
assert json.load(open(s))['predeclared_representative_scale_gate']
asset='floor_tiles_04';records={}
def bounded_json(endpoint,p):
 with urllib.request.urlopen(urllib.request.Request(endpoint,headers={'User-Agent':'ExploreParis bounded CC0 asset metadata'}),timeout=25)as r:
  b=r.read(200001);typ=r.headers.get_content_type()
 assert len(b)<=200000 and typ in ('application/json','text/plain'),(len(b),typ)
 j=json.loads(b);p.write_bytes(b);return j,sha(b),len(b)
for k in ('info','files'):
 endpoint=f'https://api.polyhaven.com/{k}/{asset}';path=M/f'{asset}_{k}_cp110.json'
 if path.exists():
  b=path.read_bytes();assert len(b)<=200000;j=json.loads(b);h=sha(b);n=len(b)
 else:j,h,n=bounded_json(endpoint,path)
 records[k]={'url':endpoint,'path':str(path.relative_to(R)),'sha256':h,'bytes':n}
 if k=='info':info=j
 else:files=j
# Provider page independently documents CC0 Rob Tuytel, 4m native repeat
# and indoor/outdoor smooth worn cut stone. API info names/dimensions
# inspected from exact response, no silent scaling.
author=info.get('authors',{}) or info.get('author',{})
assert 'Rob Tuytel' in str(author),(author,info.keys())
raw=[]
for role,k in (('diff','Diffuse'),('normal','nor_gl'),('rough','Rough')):
 v=files[k]['1k']['jpg'];url=v['url'];assert urlparse(url).scheme=='https' and urlparse(url).hostname=='dl.polyhaven.org'
 size=int(v['size']);md5=v['md5'];assert 0<size<=500000 and len(md5)==32
 raw.append({'role':role,'size':size,'source_md5':md5,'url':url,'path':f'materials/{asset}_{role}_1k_cp110.jpg'})
assert sum(x['size']for x in raw)<=1500000
if A.diffuse:
 x=raw[0]
 with urllib.request.urlopen(urllib.request.Request(x['url'],headers={'User-Agent':'ExploreParis bounded CC0 diffuse source scale gate'}),timeout=30)as r:b=r.read(x['size']+1)
 assert len(b)==x['size'] and hashlib.md5(b).hexdigest()==x['source_md5']
 im=Image.open(BytesIO(b));assert im.size==(1024,1024);im.verify()
 (R/x['path']).write_bytes(b);x['sha256']=sha(b)
O={'source_CP110_sha256':sha(s.read_bytes()),'asset':asset,'provider_page':'https://polyhaven.com/a/floor_tiles_04','author':'Rob Tuytel','license':'CC0 1.0 https://polyhaven.com/license','provider_documented_repeat_width_m':4.,'provider_api_metadata':records,'provider_info_dimensions':info.get('dimensions'),'files_1k':raw,'initial_diffuse_downloaded':bool(A.diffuse),'next_gate':'Provider native 4m width unchanged; inspect actual per-tile joint intervals along both repeat axes, representative median .30-.65m each. Source approximate slabs .345-.533m. Reject if material finish or native tile size mismatch. No arbitrary rescale, no tint or exact marble claim. Normal/rough only separate approval after diffuse gate.','limits':'Actual CC0 generic pale cut stone analog, not Paris photographed source or verified mineral. Metadata/optional diffuse only, no new actual material/geometry.'}
(F/'upper_parvis_cut_stone_asset_manifest_cp110.json').write_text(json.dumps(O,indent=2)+'\n')
print(json.dumps(O,indent=2))
