"""Original horse-chestnut mid-distance foliage alpha sprays.
Botanical form: RHS Aesculus hippocastanum and Woodland Trust species
description (palmate 5–7 toothed leaflets, broad crown, opposite leaves).
No reference imagery copied. Modeled leaf dimensions and colors approximate.
"""
import random,math,pathlib,json,hashlib,io
from PIL import Image,ImageDraw
import numpy as np
W,H=768,594;PW,PH=2.2,1.7;PPM=W/PW
def make(variant):
 rng=random.Random(79020+variant);im=Image.new('RGBA',(W,H),(0,0,0,0));d=ImageDraw.Draw(im);records=[]
 def line(a,b,c,width):d.line([a,b],fill=(*c,255),width=max(1,width))
 def leaflet(base,angle,length,width,col):
  # Asymmetric pointed obovate leaf with restrained serration. Inferred
  # botanical form and metric scale, no reference tracing.
  u=np.array([math.cos(angle),math.sin(angle)]);v=np.array([-u[1],u[0]]);base=np.array(base);tip=base+u*length;verts=[tuple(base)]
  frac=np.linspace(.05,.95,25)
  for side,ts in [(1,frac),(-1,frac[::-1])]:
   for i,t in enumerate(ts):
    wid=width*.5*(math.sin(math.pi*t)**.72)*(0.83+.24*t)*(1. if i%2 else .92)
    verts.append(tuple(base+u*(t*length)+side*v*wid))
   if side==1:verts.append(tuple(tip))
  d.polygon(verts,fill=(*col,255));c=tuple(min(255,int(x*1.14))for x in col);line(tuple(base),tuple(tip),c,1)
  for t in [.24,.39,.54,.69,.82]:
   b=base+u*t*length;wid=width*.46*(math.sin(math.pi*t)**.72)
   for side in [-1,1]:line(tuple(b),tuple(b+u*(.065*length)+v*wid*side),c,1)
 def compound(root,heading,spread):
  root=np.array(root);u=np.array([math.cos(heading),math.sin(heading)]);center=root+u*rng.uniform(.07,.13)*PPM
  if min(center[0],W-center[0],center[1],H-center[1])<75:return
  line(tuple(root),tuple(center),(95,101,59),2);n=rng.choice([5,5,7]);half=(n-1)/2;ell=rng.uniform(.13,.19)*PPM
  col=rng.choice([(63,91,39),(66,102,43),(53,83,33),(83,112,53),(73,103,41),(59,87,30)])
  for k in range(n):
   off=(k-half)/half;ang=heading+off*1.24+rng.uniform(-.065,.065);length=ell*(1-.35*abs(off))*rng.uniform(.91,1.08);wid=length*rng.uniform(.29,.40);leaflet(center,ang,length,wid,col)
  records.append({'leaflets':n,'modeled_compound_max_leaflet_length_m':ell/PPM})
 a=np.array([W*.49,H*.91]);b=np.array([W*(.48+rng.uniform(-.10,.10)),H*.09]);mid=(a+b)*.5+np.array([rng.uniform(-24,24),0]);line(tuple(a),tuple(mid),(97,91,69),4);line(tuple(mid),tuple(b),(88,87,59),3)
 for k in range(12):
  t=np.clip((k+1)/13+rng.uniform(-.018,.018),.04,.94);root=a*(1-t)+b*t;root[0]+=math.sin(math.pi*t)*(mid[0]-(a[0]+b[0])*.5)
  for side in [-1,1]:
   span=(.24+.64*math.sin(math.pi*t))*W*.37;tip=root+np.array([side*span*rng.uniform(.55,1.05),-H*rng.uniform(.025,.13)]);elbow=(root+tip)*.5+np.array([0,-12]);line(tuple(root),tuple(elbow),(94,90,56),2);line(tuple(elbow),tuple(tip),(80,84,45),2)
   for j in range(2):
    f=(j+1)/2.5+rng.uniform(-.10,.10);p=root*(1-f)+tip*f+np.array([rng.uniform(-12,12),rng.uniform(-13,13)])
    for pair in [-1,1]:
     angle=math.atan2(tip[1]-root[1],tip[0]-root[0])+pair*rng.uniform(.24,.92);compound(p,angle,0)
 arr=np.asarray(im);alpha=float(np.mean(arr[:,:,3]>0));assert .15<alpha<.8 and 60<=len(records)<=110
 return im,{'variant':variant,'compound_leaf_count':len(records),'leaflet_count':sum(r['leaflets']for r in records),'alpha_coverage':alpha,'metric_width_height_m':[PW,PH],'modeled_leaflet_length_m':[.13,.19],'leaf_count_source':'5–7 leaflets per compound, original species-informed representative geometry; no exact individual tree texture'}
def main():
 R=pathlib.Path(__file__).resolve().parents[1];D=R/'materials';F=R/'proof';out=[]
 for v in range(4):
  im,m=make(v);p=D/f'original_aesculus_spray_cp79_{v}.png';im.save(p);m['asset']=p.name;m['sha256']=hashlib.sha256(p.read_bytes()).hexdigest();out.append(m)
 O={'source_references':['https://www.rhs.org.uk/plants/585/aesculus-hippocastanum/details','https://www.woodlandtrust.org.uk/trees-woods-and-wildlife/british-trees/a-z-of-british-trees/horse-chestnut','https://www.paris.fr/lieux/jardins-du-trocadero-1789','https://cdn.paris.fr/paris/2023/02/09/carnet-balade-urbaine-climat_ma16_031222_compressed-fWgJ.pdf'],'license':'Original project-generated texture; no external image pixels; botanical and location facts reference only.','variants':out,'limits':'Representative original leaves, colors, and branching. No claim exact individual source tree crown or photographic material. Asset use conditional on actual CP79 source identity.'}
 (F/'original_aesculus_sprays_cp79.json').write_text(json.dumps(O,indent=2)+'\n');print(json.dumps(O,indent=2))
if __name__=='__main__':main()
