"""Bounded official IGN pre/post event aerial references, documentary only."""
import pathlib,json,urllib.request,urllib.parse,hashlib
R=pathlib.Path(__file__).resolve().parents[1]
prior=json.load(open(R/'proof/apron_ortho_cp28.json'));u=urllib.parse.urlsplit(prior['url']);args=dict(urllib.parse.parse_qsl(u.query,keep_blank_values=True));args['WIDTH']=args['HEIGHT']='1000'
out=[]
for year in ('2016-2020','2021-2023','2017','2024'):
 args['LAYERS']='ORTHOIMAGERY.ORTHOPHOTOS'+year
 args['FORMAT']='image/jpeg';url=urllib.parse.urlunsplit((u.scheme,u.netloc,u.path,urllib.parse.urlencode(args),''))
 try:
  with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'Paris experience source semantic reference'}),timeout=22)as r:
   b=r.read(1_800_001);typ=r.headers.get_content_type()
  assert typ=='image/jpeg' and b[:2]==b'\xff\xd8' and len(b)<=1_800_000
  from PIL import Image
  from io import BytesIO
  im=Image.open(BytesIO(b)).convert('RGB');assert max(v[1]-v[0]for v in im.getextrema())>8,'no data / blank raster'
  name=f'cascade_ortho_{year}_cp36.jpg';(R/'references'/name).write_bytes(b)
  out.append({'year_layer':year,'layer':args['LAYERS'],'url':url,'file':name,'bounds_xy_m':prior['bounds_xy_m'],'requested_px':[1000,1000],'sha256':hashlib.sha256(b).hexdigest(),'license':'IGN open BD ORTHO, Licence Ouverte 2.0; documentary source only, actual acquisition day/native GSD unverified, not ground-level image texture.'})
 except Exception as e:out.append({'year_layer':year,'url':url,'unavailable':str(e)})
(R/'proof/cascade_ortho_epochs_cp36.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
