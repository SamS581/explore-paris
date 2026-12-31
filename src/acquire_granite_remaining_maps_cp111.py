"""CP111 exact remaining official CC0 maps after native physical scale PASS.
No metadata refresh, tint, rescale, scene/render. Approved complete2.419MB source."""
import pathlib,json,hashlib,urllib.request
from urllib.parse import urlparse
from PIL import Image
from io import BytesIO
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
s=F/'upper_parvis_granite_native_scale_cp111.json';assert sha(s)=='3ee3fb77dc9237e396de7748144be62c2ac0428e340f93b76f6991fed1b41075'
assert json.load(open(s))['native_scale_and_fine_joint_gate']
p=F/'upper_parvis_granite_analogue_manifest_cp111.json';assert sha(p)=='328f8ced71f5e84e7b36a532d0f344ee4be607ff0c65c05cc5b1c59479e17336'
O=json.load(open(p));assert O['provider_dimensions_mm']==[2000,2000]and O['initial_diffuse_only']
assert sha(R/O['files_1k'][0]['path'])=='b9398f9d9a2b0aa66cb869bbcff4582a686f90aaefb1b03dea872db15369de61'
expected={'normal':(677810,'93cbb06b6a7a9fad7771589964b3c282'),'rough':(822862,'fab7e07c5bff35aa99c2b7d203a8dd6f')}
assert sum(x['size']for x in O['files_1k'])==2419076
for x in O['files_1k'][1:]:
 assert (x['size'],x['source_md5'])==expected[x['role']] and x['size']<=1000000
 url=x['url'];assert urlparse(url).scheme=='https'and urlparse(url).hostname=='dl.polyhaven.org'
 with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'ExploreParis bounded CC0 exact native PBR source maps'}),timeout=45)as r:b=r.read(x['size']+1)
 assert len(b)==x['size']and hashlib.md5(b).hexdigest()==x['source_md5']
 im=Image.open(BytesIO(b));assert im.size==(1024,1024);im.verify()
 (R/x['path']).write_bytes(b);x['sha256']=hashlib.sha256(b).hexdigest()
O['source_native_scale_proof_sha256']=sha(s);O['all_three_exact_1k_maps_bytes']=2419076;O['initial_diffuse_only']=False
(F/'upper_parvis_granite_analogue_complete_cp111.json').write_text(json.dumps(O,indent=2)+'\n');print(json.dumps(O,indent=2))
