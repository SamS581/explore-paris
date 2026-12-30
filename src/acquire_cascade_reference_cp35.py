"""Small documentary previews of verified CC photographs. No protected
artwork or photographic pixels embedded in rendered geometry."""
import pathlib,urllib.request,urllib.parse,hashlib,json,concurrent.futures
from PIL import Image
R=pathlib.Path(__file__).resolve().parents[1];P=R/'proof';D=R/'references'
W=[('moonik_2013','Fountains of Trocadero in Paris 002.JPG','Moonik','CC BY-SA 3.0',[48.860981,2.289769]),('xiquinho_2017_01','Paris 75016 Fontaines du Trocadéro 20170526 (01).jpg','xiquinhosilva','CC BY 2.0',[48.859811,2.292247]),('xiquinho_2017_02','Paris 75016 Fontaines du Trocadéro 20170526 (02).jpg','xiquinhosilva','CC BY 2.0',[48.860672,2.290666]),('xiquinho_2017_03','Paris 75016 Fontaines du Trocadéro 20170526 (03).jpg','xiquinhosilva','CC BY 2.0',[48.860658,2.290702])]
def get(item):
 k,name,author,license,latlon=item;f=name.replace(' ','_');encoded=urllib.parse.quote(f,safe='()');md=hashlib.md5(f.encode()).hexdigest()
 url=f'https://thumb.wikimedia.org/wikipedia/commons/thumb/{md[0]}/{md[:2]}/{encoded}/960px-{encoded}'
 req=urllib.request.Request(url,headers={'User-Agent':'ExploreParis/0.35 research of attributed public documentary image'})
 with urllib.request.urlopen(req,timeout=30)as r:b=r.read(2*1024*1024+1)
 assert len(b)<2*1024*1024 and b[:2]==b'\xff\xd8'
 path=D/f'cascade_{k}_cp35_preview.jpg';path.write_bytes(b);size=Image.open(path).size
 return {'file':path.name,'source_page':'https://commons.wikimedia.org/wiki/File:'+encoded,'preview_url':url,'author':author,'license':license,'license_url':'https://creativecommons.org/licenses/'+('by-sa/3.0/'if 'SA' in license else 'by/2.0/'),'camera_latlon':latlon,'sha256':hashlib.sha256(b).hexdigest(),'preview_size_wh':size,'usage':'Documentary reference only; no texture or sculpture reproduction. Source edits, EXIF GPS uncertainty and date differences retained.'}
result=[]
with concurrent.futures.ThreadPoolExecutor(max_workers=2)as ex:
 for item,f in zip(W,[ex.submit(get,item)for item in W]):
  try:q=f.result();result.append(q);print(q['file'],q['preview_size_wh'],flush=True)
  except Exception as e:print(item[0],str(e),flush=True)
(P/'cascade_reference_sources_cp35.json').write_text(json.dumps(result,indent=2)+'\n')
