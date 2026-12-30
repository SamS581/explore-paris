"""Diagnostic registration in existing station/cross scene frame; no texture."""
from PIL import Image,ImageDraw
import pathlib,json,numpy as np,shapely
import terrace_cp2 as T
R=pathlib.Path(__file__).resolve().parents[1];meta=json.load(open(R/'proof/right_palace_ortho_cp40.json'))
L=np.load(R/'data/lidar_trocadero_crop_cp5_05m_open.npz');P=L['local_xyz_m'];sc=(P[:,:2]-T.A)@np.array([T.U,T.V]).T
for q in meta:
 if not 'file'in q:continue
 a=Image.open(R/'references'/q['file']);x0,y0,x1,y1=q['bounds_xy_m'];w,h=a.size;cr,s0,ps=28.,-58.,18.
 ph,px,py=[T.xy(s,c)for s,c in [(s0,cr),(s0,cr+1/ps),(s0+1/ps,cr)]]
 f=lambda p:((p[0]-x0)/(x1-x0)*w,(y1-p[1])/(y1-y0)*h)
 u,v,z=map(f,(ph,px,py));coef=(v[0]-u[0],z[0]-u[0],u[0],v[1]-u[1],z[1]-u[1],u[1])
 b=a.transform((594,540),Image.Transform.AFFINE,coef,Image.Resampling.BILINEAR);d=ImageDraw.Draw(b)
 for s in range(-55,-27,5):
  y=(s-s0)*ps;d.line((0,y,594,y),fill='yellow');d.text((2,y+2),str(s),fill='yellow')
 for c in range(30,62,5):
  x=(c-cr)*ps;d.line((x,0,x,540),fill='yellow');d.text((x+2,2),str(c),fill='yellow')
 name=q['file'].replace('ortho_','station_');b.save(R/'references'/name,quality=92)
 d=ImageDraw.Draw(b)
 mask=(sc[:,0]>=-58)&(sc[:,0]<-28)&(sc[:,1]>=28)&(sc[:,1]<61)&(L['classification']==6)
 for (s,c),z in zip(sc[mask],P[mask,2]):
  if z<53:continue
  x=(c-cr)*ps;y=(s-s0)*ps;col='cyan'if z>60 else 'orange';d.ellipse((x-1,y-1,x+1,y+1),fill=col)
 b.save(R/'references'/name.replace('.jpg','_points.jpg'),quality=92)
