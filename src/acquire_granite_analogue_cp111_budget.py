"""CP111 operational-budget-only retry, exact existing metadata.
No source/physical criterion change; one approved diffuse <=1MB. No normals
or roughness, no render, no re-fetch of source manifests."""
import pathlib,json,hashlib,urllib.request
from urllib.parse import urlparse
from PIL import Image
from io import BytesIO
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof';M=R/'materials'
def sha(b):return hashlib.sha256(b).hexdigest()
s=F/'upper_parvis_slab_source_scale_cp110.json';assert sha(s.read_bytes())=='2fc6fe30edf6df113505f9cdc44fad9788c7d11cb94e69dceaeb55d3f731d878'
assert json.load(open(s))['predeclared_representative_scale_gate']
asset='granite_tile_04';records={}
for k,h in [('info','424ec6924765f7ef7e793da9057e2ed07fe5f8682c35730726d491b6905bfab9'),('files','0502cbbfc9be3059775a33e09e6d5a7f6095f57c1447e8e528c9f90656398a7d')]:
 path=M/f'{asset}_{k}_cp111.json';b=path.read_bytes();assert len(b)<=200000 and sha(b)==h;j=json.loads(b)
 records[k]={'url':f'https://api.polyhaven.com/{k}/{asset}','path':str(path.relative_to(R)),'sha256':h,'bytes':len(b)}
 if k=='info':info=j
 else:files=j
assert 'Amal Kumar'in str(info.get('authors',{})or info.get('author',{}))and info.get('dimensions')==[2000,2000]
raw=[]
for role,k,size0 in [('diff','Diffuse',918404),('normal','nor_gl',677810),('rough','Rough',822862)]:
 v=files[k]['1k']['jpg'];url=v['url'];assert urlparse(url).scheme=='https'and urlparse(url).hostname=='dl.polyhaven.org'
 size=int(v['size']);md5=v['md5'];assert size==size0 and 0<size<=1000000 and len(md5)==32
 raw.append({'role':role,'size':size,'source_md5':md5,'url':url,'path':f'materials/{asset}_{role}_1k_cp111.jpg'})
assert sum(x['size']for x in raw)==2419076 and sum(x['size']for x in raw)<=2500000
x=raw[0];assert x['source_md5']=='595d91a7ea4a3c4f9ba63186b070a2a4'
with urllib.request.urlopen(urllib.request.Request(x['url'],headers={'User-Agent':'ExploreParis bounded exact verified natural stone diffuse'}),timeout=45)as r:b=r.read(x['size']+1)
assert len(b)==x['size']and hashlib.md5(b).hexdigest()==x['source_md5']
im=Image.open(BytesIO(b));assert im.size==(1024,1024);im.verify();(R/x['path']).write_bytes(b);x['sha256']=sha(b)
O={'source_CP110_sha256':sha(s.read_bytes()),'prior_floor_tiles04_native_scale_rejected':True,'original_CP111_operational_budget_failure_preserved':True,'approved_exact_asset_operational_budget_bytes':{'per_map':1000000,'all_three':2500000,'actually_downloaded':len(b)},'asset':asset,'provider_page':'https://polyhaven.com/a/granite_tile_04','author':'Amal Kumar','license':'CC0 1.0 https://polyhaven.com/license','provider_dimensions_mm':info['dimensions'],'provider_repeat_width_m':2.,'metadata':records,'files_1k':raw,'initial_diffuse_only':True,'predeclared_native_scale_gate':'Actual 1024² diffuse independent joint-spacing median .30–.65m both axes at original 2m native repeat. No resizing metric tile scale, no arbitrary tint or source exact mineral/reflectance claim. Clear smooth cut stone slab appearance with fine seams required. If fail stop material search; no normal/rough or scene change.'}
(F/'upper_parvis_granite_analogue_manifest_cp111.json').write_text(json.dumps(O,indent=2)+'\n')
print(json.dumps(O,indent=2))
