"""Exact planar difference of terrain triangles and inferred stair footprints."""
from math import hypot
from terrace_cp2 import STAIRS
def rectangle(st,inset=.012):
 a,b=st['start_xy_m'],st['end_xy_m'];dx,dy=b[0]-a[0],b[1]-a[1];L=hypot(dx,dy);u=(dx/L,dy/L);v=(-u[1],u[0]);w=st['width_m']/2-inset
 return {'source':st['source'],'origin':a,'u':u,'v':v,'min_t':inset,'max_t':L-inset,'w':w,'bbox':(min(a[0],b[0])-w,min(a[1],b[1])-w,max(a[0],b[0])+w,max(a[1],b[1])+w)}
RECTS=[rectangle(s)for s in STAIRS]
def area(poly):return abs(sum(a[0]*b[1]-a[1]*b[0]for a,b in zip(poly,poly[1:]+poly[:1])))*.5
def clip(poly,signed,keep=True):
 out=[]
 for a,b in zip(poly,poly[1:]+poly[:1]):
  da,db=signed(a),signed(b)
  if not keep:da,db=-da,-db
  ia,ib=da>=-1e-10,db>=-1e-10
  if ia:out.append(a)
  if ia!=ib:
   t=max(0,min(1,da/(da-db))) if da!=db else 0
   out.append(tuple(x+(y-x)*t for x,y in zip(a,b)))
 return out
def subtract_rectangle(poly,r):
 x,y=r['origin'];u,v=r['u'],r['v'];t=lambda p:(p[0]-x)*u[0]+(p[1]-y)*u[1];q=lambda p:(p[0]-x)*v[0]+(p[1]-y)*v[1]
 funcs=[lambda p:t(p)-r['min_t'],lambda p:r['max_t']-t(p),lambda p:q(p)+r['w'],lambda p:r['w']-q(p)]
 outside=[];inside=poly
 for f in funcs:
  if not inside:break
  if all(f(p)<-1e-10 for p in inside):outside.append(inside);inside=[];break
  if all(f(p)>=-1e-10 for p in inside):continue
  other=clip(inside,f,False);inside=clip(inside,f,True)
  if len(other)>=3 and area(other)>1e-10:outside.append(other)
 return outside,inside
def cut_faces(vertices,faces,rects=RECTS):
 out=[];ncut=0;removed=0;new_vertices=[]
 for face in faces:
  points=[vertices[i]for i in face];xmin=min(p[0]for p in points);xmax=max(p[0]for p in points);ymin=min(p[1]for p in points);ymax=max(p[1]for p in points)
  cand=[r for r in rects if r['bbox'][0]<=xmax and r['bbox'][2]>=xmin and r['bbox'][1]<=ymax and r['bbox'][3]>=ymin]
  if not cand:out.append(face);continue
  pieces=[points];hit=False
  for r in cand:
   kept=[]
   for p in pieces:
    outside,inside=subtract_rectangle(p,r);ar=area(inside)if len(inside)>=3 else 0
    if ar>1e-9:hit=True;removed+=ar;kept+=outside
    else:kept.append(p)
   pieces=kept
  if not hit:out.append(face);continue
  ncut+=1
  for p in pieces:
   for i in range(1,len(p)-1):
    tri=[p[0],p[i],p[i+1]]
    if area(tri)<=1e-9:continue
    o=len(vertices)+len(new_vertices);new_vertices+=tri;out.append((o,o+1,o+2))
 return vertices+new_vertices,out,{'cut_triangles':ncut,'removed_planar_area_m2':removed,'generated_boundary_vertices':len(new_vertices)}
if __name__=='__main__':
 r={'origin':(0,0),'u':(1,0),'v':(0,1),'min_t':0,'max_t':2,'w':1,'bbox':(0,-1,2,1)}
 v=[(-1,-2,-5),(3,-2,-1),(3,2,7),(-1,2,3)];f=[(0,1,2),(0,2,3)]
 vv,ff,a=cut_faces(v,f,[r]);area_out=sum(area([vv[i]for i in q])for q in ff)
 assert abs(area_out-12)<1e-8 and abs(a['removed_planar_area_m2']-4)<1e-8
 assert all(abs(z-(x+2*y))<1e-8 for x,y,z in vv)
 print('PASS exact cut preserves planar area and interpolated height; 22 stair rectangles prepared.')
