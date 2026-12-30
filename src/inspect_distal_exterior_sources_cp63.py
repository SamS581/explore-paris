"""Register source epochs in station/cross frame and show frozen actual ray locations."""
import json,pathlib,gzip,numpy as np,hashlib
from PIL import Image,ImageDraw
import terrace_cp2 as T
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof';P=R/'references'
epochs=json.load(open(F/'distal_exterior_ortho_epochs_cp63.json'));j=json.load(gzip.open(F/'distal_exterior_identity_cp63.json.gz','rt'));J=json.load(open(D/'distal_basin_fit_cp62.json'));res=14;bounds=[-10,178,31,213];W,H=574,490
cc,ss=np.meshgrid(bounds[0]+(np.arange(W)+.5)/res,bounds[1]+(np.arange(H)+.5)/res);xy=T.A+ss[:,:,None]*T.U+cc[:,:,None]*T.V
for e in epochs:
 p=P/e['file'];assert hashlib.sha256(p.read_bytes()).hexdigest()==e['sha256'];a=np.asarray(Image.open(p).convert('RGB'));x,y,u,v=e['bounds_xy_m'];sx=np.clip(((xy[:,:,0]-x)/(u-x)*a.shape[1]).astype(int),0,a.shape[1]-1);sy=np.clip(((v-xy[:,:,1])/(v-y)*a.shape[0]).astype(int),0,a.shape[0]-1);im=Image.fromarray(a[sy,sx]);im.save(F/f"cp63_exterior_{e['epoch_layer']}_registered.jpg",quality=95)
 draw=ImageDraw.Draw(im)
 for k,cam in j['cameras'].items():
  for r in cam['records']:
   h=r['actual_first'];s,c=h['station_cross_m'];px=(c-bounds[0])*res;py=(s-bounds[1])*res;col=(0,255,0)if r['control']else((255,30,10)if h['object'].startswith('IGN terrain')else(255,210,0))
   draw.ellipse((px-1,py-1,px+1,py+1),fill=col)
 for s in range(180,213,5):
  yp=(s-bounds[1])*res;draw.line((0,yp,W,yp),fill='#eee',width=1);draw.text((3,yp),str(s),fill='#f0f0f0',stroke_width=1,stroke_fill='#111')
 for c in range(-10,31,5):
  xp=(c-bounds[0])*res;draw.line((xp,0,xp,H),fill='#eee',width=1);draw.text((xp,0),str(c),fill='#eee',stroke_width=1,stroke_fill='#111')
 im.save(F/f"cp63_exterior_{e['epoch_layer']}_rays.jpg",quality=95)
