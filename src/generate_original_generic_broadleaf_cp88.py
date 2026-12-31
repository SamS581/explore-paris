"""CP88 original generic broadleaf twig cards (not measured species).
Deterministic RGB/alpha illustration of small 7–13cm leaves on 0.65–0.82m
twigs; source photographs are context only and no pixels imported.
"""
import pathlib,math,random,hashlib,json
from PIL import Image,ImageDraw
R=pathlib.Path(__file__).resolve().parents[1];M=R/'materials';F=R/'proof';W=512;SS=2
def render(i):
 rng=random.Random(880103+i*29);im=Image.new('RGBA',(W*SS,W*SS));d=ImageDraw.Draw(im)
 def pix(p):return tuple(round(v*W*SS)for v in p)
 def line(ps,c,w):d.line([pix(p)for p in ps],fill=c,width=max(1,int(w*W*SS)),joint='curve')
 # Main taper and lateral branchlets with leaves of varying orientation.
 anchor=(.50,.97);points=[anchor,(.48,.75),(.52,.51),(.49,.28),(.54,.075)]
 line(points,(96,69,41,255),.008)
 count=0
 for j in range(11):
  t=(j+.65)/12.;cy=.95-.83*t;cx=.50+.025*math.sin(t*6+i)
  side=-1 if j%2==0 else 1;base=(cx+side*rng.uniform(.055,.11),cy-rng.uniform(.008,.065));line([(cx,cy),base],(94,81,43,255),.003)
  a=math.pi*(-.15+rng.uniform(-.23,.23)) if side>0 else math.pi*(1.15+rng.uniform(-.23,.23))
  v=(math.cos(a),math.sin(a));w=(-v[1],v[0]);length=rng.uniform(.113,.168);width=rng.uniform(.042,.062)
  def p(t,offset):return (base[0]+v[0]*length*t+w[0]*offset,base[1]+v[1]*length*t+w[1]*offset)
  ring=[base]
  for k in range(1,10):
   u=k/10;g=math.sin(math.pi*u)**.72*(1+rng.uniform(-.055,.055));ring.append(p(u,width*g))
  ring.append(p(1,0))
  for k in range(9,0,-1):
   u=k/10;g=math.sin(math.pi*u)**.72*(1+rng.uniform(-.055,.055));ring.append(p(u,-width*g))
  c=(rng.randrange(52,90),rng.randrange(83,126),rng.randrange(31,56),255);d.polygon([pix(t)for t in ring],fill=c)
  vein=(min(145,c[0]+31),min(168,c[1]+28),min(100,c[2]+18),255);line([base,p(.88,0)],vein,.0017)
  for u in (.25,.44,.62,.77):
   for side2 in(-1,1):line([p(u,0),p(min(.94,u+.11),side2*width*.62*math.sin(math.pi*u))],vein,.0009)
  count+=1
 im=im.resize((W,W),Image.Resampling.LANCZOS);a=im.getchannel('A');coverage=sum(a.histogram()[128:])/(W*W);assert .045<coverage<.40
 p=M/f'original_generic_broadleaf_cp88_{i}.png';im.save(p,optimize=True);return {'file':p.name,'sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'pixels':[W,W],'leaf_count':count,'opaque_coverage_fraction':coverage}
rows=[render(i)for i in range(4)];O={'assets':rows,'license':'Original generated graphical assets in this repository, no external pixels or exact species depiction. Representative procedural branch/leaf pattern.', 'physical_card_dimensions_m':'0.65–0.82 height × 0.55–0.76 width, leaves approx .07–.13m length', 'limits':'Small alpha card visual analog for existing OSM-mapped context, not individual measured tree.'};(F/'original_generic_broadleaf_cp88.json').write_text(json.dumps(O,indent=2)+'\n');print(O)
