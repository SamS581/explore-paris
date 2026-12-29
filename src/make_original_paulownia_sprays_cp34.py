"""Original broad cordate Paulownia tomentosa leaf spray alpha cards.
Botanical morphology facts from Kew POWO (cordate leaves 12–30cm).
No copied site/leaf pixels; no claim of exact species individual foliage."""
import pathlib,json,hashlib,random,math
from PIL import Image,ImageDraw
R=pathlib.Path(__file__).resolve().parents[1];D=R/'materials';P=R/'proof'
W,H=672,600;PW,PH=1.4,1.25;ppm=W/PW
# Original heart blade with pointed tip (positive y) and cordate base.
outline=[(0,-.26),(.18,-.45),(.34,-.42),(.46,-.29),(.48,-.08),(.40,.12),(.27,.30),(.12,.43),(0,.54),(-.12,.43),(-.27,.30),(-.40,.12),(-.48,-.08),(-.46,-.29),(-.34,-.42),(-.18,-.45)]
meta=[]
for variant in range(3):
 rng=random.Random(34020+variant);im=Image.new('RGBA',(W,H),(0,0,0,0));d=ImageDraw.Draw(im)
 main=(W*.5,H*.92);tip=(W*(.45+rng.uniform(-.06,.06)),H*.09);d.line([main,(W*.48,H*.60),tip],fill=(94,86,60,255),width=5)
 sizes=[]
 for j in range(7):
  t=(j+1)/8;cx=(1-t)*main[0]+t*tip[0];cy=(1-t)*main[1]+t*tip[1]
  for side in (-1,1):
   ex=cx+side*W*(.18+.22*math.sin(math.pi*t))*rng.uniform(.8,1.1);ey=cy-H*rng.uniform(.07,.15)
   d.line([(cx,cy),(ex,ey)],fill=(91,84,58,255),width=3)
   for k in range(3):
    f=(k+.7)/3.4;x=cx+(ex-cx)*f+rng.uniform(-12,12);y=cy+(ey-cy)*f+rng.uniform(-12,12)
    length=rng.uniform(.14,.29);w=length*rng.uniform(.72,.98);a=side*rng.uniform(.55,2.1)+rng.uniform(-.4,.4);ca,sa=math.cos(a),math.sin(a)
    def trans(q):
     xx,yy=q;xx*=w*ppm;yy*=length*ppm;return (x+ca*xx-sa*yy,y+sa*xx+ca*yy)
    base=rng.choice([(63,96,38),(75,109,44),(62,94,42),(87,119,53),(56,84,34)])
    d.polygon([trans((a*rng.uniform(.97,1.03),b*rng.uniform(.97,1.03)))for a,b in outline],fill=(*base,255))
    vein=tuple(min(255,int(c*1.16))for c in base)
    d.line([trans((0,-.26)),trans((0,.49))],fill=(*vein,255),width=1)
    for a,b in [(-.32,-.24),(.32,-.24),(-.35,.09),(.35,.09),(-.21,.29),(.21,.29)]:d.line([trans((0,-.21)),trans((a,b))],fill=(*vein,255),width=1)
    sizes.append(length)
 im=im.resize((512,457),Image.Resampling.LANCZOS);path=D/f'original_paulownia_spray_cp34_{variant}.png';im.save(path,optimize=True);opacity=sum(v>=128 for v in im.getchannel('A').getdata())/(im.width*im.height)
 meta.append({'path':path.name,'sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'card_extent_m':[PW,PH],'original_leaf_count':len(sizes),'leaf_length_range_m':[min(sizes),max(sizes)],'opacity_fraction':opacity})
j={'botanical_reference':'https://powo.science.kew.org/taxon/urn%3Alsid%3Aipni.org%3Anames%3A185784-1/general-information','original_assets':meta,'limits':'Original modeled broad heart-shaped leaf sprays, source factual morphology not source art; no exact individual shape or material measurement.'}
(P/'original_paulownia_sprays_cp34.json').write_text(json.dumps(j,indent=2)+'\n');print(json.dumps(meta,indent=2))
