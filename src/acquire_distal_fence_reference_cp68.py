"""Bounded licensed public historic/current documentary previews, no image textures."""
import pathlib,json,hashlib,urllib.parse,urllib.request,io
from PIL import Image
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof';P=R/'references'
records=[
 ('Palais_de_Chaillot_in_July_2022.jpg','distal_palais_discoa340_2022_cp68.jpg','DiscoA340','2022-07-19','CC BY-SA 4.0','https://creativecommons.org/licenses/by-sa/4.0/',None),
 ('Trocadero_pic1.jpg','distal_palais_alfvanbeem_2008_cp68.jpg','AlfvanBeem','2008-03-29','CC0 1.0','https://creativecommons.org/publicdomain/zero/1.0/',None),
 ('Trocadéro_canons_à_eau_2.jpg','distal_cannons_sirencom_2011_cp68.jpg','Siren-Com','2011-08-21','CC BY-SA 3.0','https://creativecommons.org/licenses/by-sa/3.0/',None),
 ('Eiffel_Tower_viewed_from_Jardins_du_Trocadéro_flower_beds,_Paris.jpg','distal_flowers_itsnyoty_2026_cp68.jpg','ItsNyoty','2026-07-20','CC BY-SA 4.0','https://creativecommons.org/licenses/by-sa/4.0/',[48.861722,2.290408])]
out=[]
for filename,name,author,date,license,license_url,gps in records:
 m=hashlib.md5(filename.encode()).hexdigest();q=urllib.parse.quote(filename,safe='_,.-');url=f'https://thumb.wikimedia.org/wikipedia/commons/thumb/{m[0]}/{m[:2]}/{q}/960px-{q}';page='https://commons.wikimedia.org/wiki/File:'+q
 z={'file':name,'source_page':page,'preview_url':url,'author':author,'capture_date':date,'license':license,'license_url':license_url,'camera_latlon':gps,'usage':'Documentary visual reference only; no image texture embedding, no copied sculpture or protected night illumination. Dated views not claims of unchanged current style.'}
 try:
  with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'ExploreParis documentary source preview (bounded licensed educational reconstruction)'}),timeout=20)as f:b=f.read(2_000_001);typ=f.headers.get_content_type()
  assert typ=='image/jpeg'and len(b)<=2_000_000 and b[:2]==b'\xff\xd8';im=Image.open(io.BytesIO(b));assert im.width==960
  (P/name).write_bytes(b);z.update({'sha256':hashlib.sha256(b).hexdigest(),'preview_size_wh':list(im.size)});print(name,len(b),im.size,flush=True)
 except Exception as e:z['unavailable']=str(e);print(name,e,flush=True)
 out.append(z)
(F/'distal_fence_reference_sources_cp68.json').write_text(json.dumps(out,indent=2)+'\n')
