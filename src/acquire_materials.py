"""Fetch pinned 1K CC0 Poly Haven maps, checking provider's MD5 and byte count."""
import pathlib,urllib.request,json,hashlib
ROOT=pathlib.Path(__file__).resolve().parents[1];D=ROOT/'materials';D.mkdir(exist_ok=True)
ASSETS={'pavement_01':{'author':'Rob Tuytel','scale_m':1.5,'asset_url':'https://polyhaven.com/a/pavement_01'},'sandstone_blocks_08':{'author':'Rob Tuytel','scale_m':3.0,'asset_url':'https://polyhaven.com/a/sandstone_blocks_08'}}
metadata=[]
for asset,info in ASSETS.items():
    url='https://api.polyhaven.com/files/'+asset
    p=D/(asset+'_file_manifest.json');
    if not p.exists():
        with urllib.request.urlopen(url,timeout=30)as r:p.write_bytes(r.read())
    m=json.loads(p.read_text());files=[]
    for role,k in (('diff','Diffuse'),('normal','nor_gl'),('rough','Rough')):
        v=m[k]['1k']['jpg'];q=D/f'{asset}_{role}_1k.jpg'
        if not q.exists():
            with urllib.request.urlopen(v['url'],timeout=30) as r:q.write_bytes(r.read())
        b=q.read_bytes();assert len(b)==v['size'] and hashlib.md5(b).hexdigest()==v['md5'],(q,len(b))
        files.append(dict(path=q.name,role=role,url=v['url'],size=len(b),source_md5=v['md5'],sha256=hashlib.sha256(b).hexdigest()));print(q.name,len(b),flush=True)
    metadata.append(dict(asset=asset,license='CC0 1.0',**info,manifest_url=url,files=files,retrieval_date='2026-12-29',limits='Scanned generic stone analogue; not a photograph of Trocadéro or proof of its exact stone material.'))
(D/'materials_sources.json').write_text(json.dumps(metadata,indent=2)+'\n')
