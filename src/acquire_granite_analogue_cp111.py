"""CP111 distinct CC0 natural stone candidate, strictly bounded official
provider metadata and initial diffuse only. No Blender or material mutation."""
import pathlib,json,hashlib,urllib.request
from urllib.parse import urlparse
from PIL import Image
from io import BytesIO
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof';M=R/'materials';M.mkdir(exist_ok=True)
def sha(b):return hashlib.sha256(b).hexdigest()
s=F/'upper_parvis_slab_source_scale_cp110.json';assert sha(s.read_bytes())=='2fc6fe30edf6df113505f9cdc44fad9788c7d11cb94e69dceaeb55d3f731d878'
assert json.load(open(s))['predeclared_representative_scale_gate']
asset='granite_tile_04';records={}
for k in ('info','files'):
 endpoint=f'https://api.polyhaven.com/{k}/{asset}';path=M/f'{asset}_{k}_cp111.json'
 with urllib.request.urlopen(urllib.request.Request(endpoint,headers={'User-Agent':'ExploreParis bounded CC0 stone metadata'}),timeout=25)as r:
  b=r.read(200001);typ=r.headers.get_content_type()
 assert len(b)<=200000 and typ in ('application/json','text/plain'),(len(b),typ)
 j=json.loads(b);path.write_bytes(b);records[k]={'url':endpoint,'path':str(path.relative_to(R)),'sha256':sha(b),'bytes':len(b)}
 if k=='info':info=j
 else:files=j
assert 'Amal Kumar' in str(info.get('authors',{})or info.get('author',{})),info.keys()
assert info.get('dimensions')==[2000,2000],info.get('dimensions')
raw=[]
for role,k in (('diff','Diffuse'),('normal','nor_gl'),('rough','Rough')):
 v=files[k]['1k']['jpg'];url=v['url'];assert urlparse(url).scheme=='https' and urlparse(url).hostname=='dl.polyhaven.org'
 size=int(v['size']);md5=v['md5'];assert 0<size<=500000 and len(md5)==32
 raw.append({'role':role,'size':size,'source_md5':md5,'url':url,'path':f'materials/{asset}_{role}_1k_cp111.jpg'})
assert sum(x['size']for x in raw)<=1500000
x=raw[0]
with urllib.request.urlopen(urllib.request.Request(x['url'],headers={'User-Agent':'ExploreParis bounded CC0 initial natural stone diffuse'}),timeout=30)as r:b=r.read(x['size']+1)
assert len(b)==x['size']and hashlib.md5(b).hexdigest()==x['source_md5']
im=Image.open(BytesIO(b));assert im.size==(1024,1024);im.verify()
(R/x['path']).write_bytes(b);x['sha256']=sha(b)
O={'source_CP110_sha256':sha(s.read_bytes()),'prior_floor_tiles04_native_scale_rejected':True,'asset':asset,'provider_page':'https://polyhaven.com/a/granite_tile_04','provider_reference_preview':'https://cdn.polyhaven.com/asset_img/renders/granite_tile_04/reference.jpg?height=110&quality=95&v=ecd91768','author':'Amal Kumar','license':'CC0 1.0 https://polyhaven.com/license','provider_dimensions_mm':info['dimensions'],'provider_repeat_width_m':2.,'metadata':records,'files_1k':raw,'initial_diffuse_only':True,'predeclared_native_scale_gate':'Actual 1024² diffuse independent joint-spacing median .30–.65m both axes at original 2m native repeat. No resizing metric tile scale, no arbitrary tint or source exact mineral/reflectance claim. Clear smooth cut stone slab appearance with fine seams required. If fail, stop material search; no normal/rough or scene change.'}
(F/'upper_parvis_granite_analogue_manifest_cp111.json').write_text(json.dumps(O,indent=2)+'\n')
print(json.dumps(O,indent=2))
