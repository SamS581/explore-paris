"""Map small aerial documentary crops into shared station/cross axes.
Not a calibrated terrestrial texture, no interpolation across epochs."""
from PIL import Image,ImageDraw
import pathlib,json
import terrace_cp2 as T
R=pathlib.Path(__file__).resolve().parents[1];rec=json.load(open(R/'proof/cascade_ortho_epochs_cp36.json'))
for q in rec:
 if 'file' not in q:continue
 a=Image.open(R/'references'/q['file']);x0,y0,x1,y1=q['bounds_xy_m'];w,h=a.size
 # Output x = cross, y = station; 20px/m display sampling.
 cr,s0,scale=-17.,42.,20.
 p0=T.xy(s0,cr);px=T.xy(s0,cr+1/scale);py=T.xy(s0+1/scale,cr)
 f=lambda p:((p[0]-x0)/(x1-x0)*w,(y1-p[1])/(y1-y0)*h)
 u,v,z=map(f,(p0,px,py));coef=(v[0]-u[0],z[0]-u[0],u[0],v[1]-u[1],z[1]-u[1],u[1])
 b=a.transform((960,720),Image.Transform.AFFINE,coef,Image.Resampling.BILINEAR)
 d=ImageDraw.Draw(b)
 for s in range(45,79,5):
  i=(s-s0)*scale;d.line((0,i,960,i),fill='yellow');d.text((2,i+2),str(s),fill='yellow')
 for c in range(-15,31,5):
  i=(c-cr)*scale;d.line((i,0,i,720),fill='yellow');d.text((i+2,0),str(c),fill='yellow')
 b.save(R/'references'/f"cascade_station_{q['year_layer']}_cp36.jpg",quality=88)
