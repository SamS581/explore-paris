"""Original procedural London-plane branch-spray alpha cards for mid-distance
LOD. Species morphology facts from RHS/Kew; no copied photos or textures.
2.2m×1.7m card spans dozens of distinct 12–20cm lobed leaves, not an oversize leaf."""
import pathlib,json,hashlib,random,math
from PIL import Image,ImageDraw
R=pathlib.Path(__file__).resolve().parents[1];D=R/'materials';P=R/'proof'
W,H=768,594;PW,PH=2.2,1.7;ppm=W/PW
# original stylized five-lobed contour; no image tracing.
outline=[(0,-.5),(.10,-.25),(.24,-.33),(.20,-.14),(.45,-.10),(.33,.015),(.50,.15),(.28,.19),(.33,.33),(.11,.27),(0,.49),(-.11,.28),(-.33,.33),(-.28,.18),(-.50,.15),(-.32,.015),(-.45,-.1),(-.20,-.13),(-.24,-.33),(-.10,-.25)]
meta=[]
for variant in range(4):
 rng=random.Random(31030+variant);im=Image.new('RGBA',(W,H),(0,0,0,0));d=ImageDraw.Draw(im)
 # Each individual branch spray has structural main twig and secondary
 # leaf stems; asymmetrical branching and transparent spaces remain.
 central=(W*.50,H*.89);top=(W*(.45+rng.uniform(-.10,.10)),H*.08)
 d.line([central,(W*.52,H*.63),(W*.49,H*.35),top],fill=(92,82,56,255),width=3)
 leaf_records=[]
 # layered side sprays, alternation along original main stem.
 for j in range(13):
  t=(j+1)/14;cy=central[1]*(1-t)+top[1]*t;cx=central[0]*(1-t)+top[0]*t
  span=(.28+.55*math.sin(math.pi*t))*W*.48
  for side in (-1,1):
   px=cx+side*span*rng.uniform(.8,1.05);py=cy-H*rng.uniform(.02,.13)
   bend=(cx+(px-cx)*.53,cy+(py-cy)*.66);d.line([(cx,cy),bend,(px,py)],fill=(88,79,57,255),width=2)
   for k in range(5):
    f=(k+.5)/5;x=cx+(px-cx)*f+rng.uniform(-18,18);y=cy+(py-cy)*f+rng.uniform(-17,17)
    if x<.07*W or x>.93*W or y<.06*H or y>.94*H:continue
    width=rng.uniform(.12,.20);angle=side*rng.uniform(.65,2.1)+rng.uniform(-.6,.6);aspect=rng.uniform(.82,1.08)
    ca,sa=math.cos(angle),math.sin(angle);sc=width*ppm
    def trans(p):
     a,b=p;a*=sc;b*=sc*aspect;return (x+a*ca-b*sa,y+a*sa+b*ca)
    # Leaves' characteristic darker green; color variation intrinsic, not baked shading.
    base=rng.choice([(63,96,36),(72,108,44),(60,92,32),(82,119,48),(56,85,34)])
    o=[trans((a*rng.uniform(.95,1.05),b*rng.uniform(.95,1.05)))for a,b in outline]
    d.polygon(o,fill=(*base,255));stem=trans((0,-.47));tip=trans((0,.46));v=tuple(min(255,int(c*1.13))for c in base)
    d.line([stem,trans((.01,0)),tip],fill=(*v,255),width=1)
    for xx,yy in [(-.31,.17),(.31,.17),(-.2,-.12),(.2,-.12)]:d.line([trans((0,-.13)),trans((xx,yy))],fill=(*v,255),width=1)
    leaf_records.append({'diameter_m':width})
 # Lower-resolution final asset, alpha antialiasing physically clipped silhouette.
 im=im.resize((512,396),Image.Resampling.LANCZOS);path=D/f'original_plane_spray_cp31_{variant}.png';im.save(path,optimize=True);alpha=im.getchannel('A')
 meta.append({'path':path.name,'sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'card_extent_m':[PW,PH],'modeled_leaf_count':len(leaf_records),'opac_fraction':sum(a>=128 for a in alpha.getdata())/(im.width*im.height),'leaf_width_min_m':min(r['diameter_m']for r in leaf_records),'leaf_width_max_m':max(r['diameter_m']for r in leaf_records)})
j={'original_art':'Procedural geometry/modeled leaf forms only, generated specifically for this project; botanical morphology reference RHS London plane maple-like palmately lobed leaves to 20cm and Kew characteristic mottled bark.','assets':meta,'limits':'Mid-distance layered transparent leaf spray approximation. No photographic leaf scan, no actual individual tree morphology.'}
(P/'original_plane_sprays_cp31.json').write_text(json.dumps(j,indent=2)+'\n');print(json.dumps(meta,indent=2))
