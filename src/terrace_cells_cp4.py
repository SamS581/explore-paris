"""Layer separate low-gradient terrace cells and source-constrained retaining edges.
Pure helpers: planar clipping preserves explicit geometric boundaries. No Blender.
"""
import json, math, statistics, pathlib
import terrace_cp2 as T
from terrace_cut_cp3 import area,clip
ROOT=pathlib.Path(__file__).resolve().parents[1]
GRADE=json.load(open(ROOT/'data/terrain_grade_cp4_ign_open.json'))
FITS=json.load(open(ROOT/'proof/terrace_grade_candidates_cp4.json'))
PLANES=[c for c in FITS['cells'] if c['selected_candidate']]
def plane(c,p):
 s,t=T.station(p);a,b,d=c['plane_abs_m_coefficients'];return a+b*s+d*t-T.DATUM
def source_dense(p,fallback):
 s,t=T.station(p);n,m=GRADE['ns'],GRADE['nt'];d=GRADE['step_m'];x=(s-GRADE['station0_m'])/d;y=(t-GRADE['cross0_m'])/d
 if not(0<=x<=n-1 and 0<=y<=m-1):return fallback
 i,j=min(n-2,int(x)),min(m-2,int(y));a,b=x-i,y-j;z=GRADE['z_m'];h=(1-a)*(1-b)*z[j*n+i]+a*(1-b)*z[j*n+i+1]+(1-a)*b*z[(j+1)*n+i]+a*b*z[(j+1)*n+i+1]-T.DATUM
 blend=max(0,min(1,min(x,y,n-1-x,m-1-y)/1.5));return fallback*(1-blend)+h*blend
def dist_seg(p,a,b):
 dx,dy=b[0]-a[0],b[1]-a[1];L2=dx*dx+dy*dy;u=max(0,min(1,((p[0]-a[0])*dx+(p[1]-a[1])*dy)/L2))if L2>1e-12 else 0
 return math.hypot(p[0]-a[0]-u*dx,p[1]-a[1]-u*dy)
def plane_at(p,tol=0):
 q=T.station(p)
 for c in PLANES:
  r=c['ring_station_cross_m']
  if T.inpoly(q,r)or (tol>0 and min(dist_seg(q,a,b)for a,b in zip(r,r[1:]+r[:1]))<=tol):return plane(c,p),c['name']
 return None,None
def adjust_stairs():
 changed=[]
 for s in T.STAIRS:
  trial=dict(s);snaps=[]
  for k in ('start','end'):
   p=s[k+'_xy_m'];z,name=plane_at(p,.10);old=s['ground_'+k+'_m']
   if z is not None and abs(z-old)<=.80:
    trial['ground_'+k+'_m']=z;snaps.append({'end':k,'plane':name,'source_endpoint_rel_m':old,'new_virtual_endpoint_rel_m':z})
  r=abs(trial['ground_end_m']-trial['ground_start_m'])/s['modeled_step_count']
  if snaps and .04<=r<=.25:
   trial['riser_m']=r;s.update(trial);changed.append({'source':s['source'],'riser_m':r,'snaps':snaps})
 return changed
def signed_area(r):return sum(a[0]*b[1]-a[1]*b[0]for a,b in zip(r,r[1:]+r[:1]))*.5
def cross(a,b,p):return (b[0]-a[0])*(p[1]-a[1])-(b[1]-a[1])*(p[0]-a[0])
def ccw(r):return list(r if signed_area(r)>0 else list(reversed(r)))
def ears(r):
 # OSM polygons may be nonconvex. Exact simple polygon ear triangulation.
 r=ccw(r)
 if len(r)>1 and math.dist(r[0],r[-1])<1e-7:r=r[:-1]
 idx=list(range(len(r)));out=[];guard=0
 while len(idx)>3:
  guard+=1;found=False
  for j,i in enumerate(idx):
   a,b,c=r[idx[j-1]],r[i],r[idx[(j+1)%len(idx)]]
   if cross(a,b,c)<=1e-8:continue
   if any(q not in (idx[j-1],i,idx[(j+1)%len(idx)])and min(cross(a,b,r[q]),cross(b,c,r[q]),cross(c,a,r[q]))>=-1e-9 for q in idx):continue
   out.append([a,b,c]);idx.pop(j);found=True;break
  if not found:
   # Remove a collinear redundant vertex only, never fabricate a fan across a concavity.
   for j,i in enumerate(idx):
    if abs(cross(r[idx[j-1]],r[i],r[idx[(j+1)%len(idx)]]))<1e-7:idx.pop(j);found=True;break
  if not found or guard>len(r)*2:raise ValueError('non-simple cell polygon')
 if len(idx)==3:out.append([r[i]for i in idx])
 assert abs(sum(area(tr)for tr in out)-area(r))<1e-5
 return out
def subtract_convex(poly,r):
 outside=[];inside=poly
 for a,b in zip(r,r[1:]+r[:1]):
  if not inside:break
  f=lambda p:cross(a,b,p)
  if all(f(p)<-1e-10 for p in inside):outside.append(inside);inside=[];break
  if all(f(p)>=-1e-10 for p in inside):continue
  other=clip(inside,f,False);inside=clip(inside,f,True)
  if len(other)>=3 and area(other)>1e-10:outside.append(other)
 return outside,inside
def bbox(r):return min(p[0]for p in r),min(p[1]for p in r),max(p[0]for p in r),max(p[1]for p in r)
def rect_overlap(a,b):return a[0]<=b[2] and a[2]>=b[0]and a[1]<=b[3]and a[3]>=b[1]
def build_cells(ground):
 cells=[]
 for c in PLANES:
  r=[T.xy(*p)for p in c['ring_station_cross_m']]
  cells.append({'kind':'planar_paved_cell','name':c['name'],'ring':r,'parts':ears(r),'bbox':bbox(r),'profile':lambda p,c=c:plane(c,p)})
 # Ordered strip segments are restricted to the mapped retaining walls
 # separating the audited main and flank levels. Top/bottom pair derived from
 # source points well away from mixed bare-earth interpolation on the crest.
 walls=[]
 targets={'way/1501601915','way/549724587','way/549724589'}
 def level(p):
  z,_=plane_at(p,.05);return ground(*p)if z is None else z
 for w in T.DATA['walls']:
  if w['source']not in targets:continue
  for a,b in zip(w['points_m'],w['points_m'][1:]):
   dx,dy=b[0]-a[0],b[1]-a[1];L=math.hypot(dx,dy)
   if L<.1:continue
   n=(-dy/L,dx/L);pieces=max(1,math.ceil(L/4))
   for i in range(pieces):
    A=tuple(a[k]+(b[k]-a[k])*i/pieces for k in (0,1));B=tuple(a[k]+(b[k]-a[k])*(i+1)/pieces for k in (0,1));length=math.dist(A,B)
    def offset(p,v):return (p[0]+n[0]*v,p[1]+n[1]*v)
    def zside(p,sign):
     # Median of 3.5, 4.5, 5.5 m lateral support from fitted cells or source terrain.
     return statistics.median(level(offset(p,q*sign))for q in (3.5,4.5,5.5))
    Ap,Am,Bp,Bm=zside(A,1),zside(A,-1),zside(B,1),zside(B,-1)
    if max(abs(Ap-Am),abs(Bp-Bm))<.65:continue
    if T.stair_surface(tuple((x+y)/2 for x,y in zip(A,B)),margin=.12)is not None:continue
    rec={'source':w['source'],'a':A,'b':B,'positive_z':[Ap,Bp],'negative_z':[Am,Bm]}
    walls.append(rec)
    for sign,za,zb in ((1,Ap,Bp),(-1,Am,Bm)):
     width=4.0;AA=offset(A,sign*width);BB=offset(B,sign*width);r=ccw([A,B,BB,AA]);u=((B[0]-A[0])/length,(B[1]-A[1])/length);outer_a,outer_b=level(AA),level(BB)
     def profile(p,A=A,u=u,n=n,sign=sign,width=width,length=length,za=za,zb=zb,oa=outer_a,ob=outer_b):
      x,y=p[0]-A[0],p[1]-A[1];v=max(0,min(1,(x*u[0]+y*u[1])/length));f=max(0,min(1,sign*(x*n[0]+y*n[1])/width));return ((1-v)*za+v*zb)*(1-f)+((1-v)*oa+v*ob)*f
     cells.append({'kind':'source_wall_side_transition','name':w['source'],'ring':r,'parts':[r],'bbox':bbox(r),'profile':profile})
 return cells,walls
def grade_faces(vertices,faces,cells):
 out=[];generated=[];modified=0;coverage={};cell_faces={}
 def add(poly,profile=None,cell=None):
  if profile is not None:poly=[(p[0],p[1],profile(p))for p in poly]
  for i in range(1,len(poly)-1):
   tri=[poly[0],poly[i],poly[i+1]]
   if area(tri)<1e-9:continue
   o=len(vertices)+len(generated);generated.extend(tri);out.append((o,o+1,o+2))
   if cell:cell_faces[len(out)-1]=cell
 for face in faces:
  p=[vertices[i]for i in face];bb=bbox(p);cand=[c for c in cells if rect_overlap(c['bbox'],bb)]
  if not cand:out.append(face);continue
  pieces=[p];hit=False
  for c in cand:
   for r in c['parts']:
    rb=bbox(r);new=[]
    for piece in pieces:
     if not rect_overlap(bbox(piece),rb):new.append(piece);continue
     outside,inside=subtract_convex(piece,r);ar=area(inside)if len(inside)>=3 else 0
     if ar<=1e-9:new.append(piece);continue
     hit=True;coverage[c['name']]=coverage.get(c['name'],0)+ar;add(inside,c['profile'],c['name']);new+=outside
    pieces=new
  if not hit:out.append(face);continue
  modified+=1
  for piece in pieces:add(piece)
 return vertices+generated,out,{'regraded_input_triangles':modified,'coverage_by_cell_m2':coverage,'generated_vertices':len(generated),'tagged_output_face_count':len(cell_faces)}
if __name__=='__main__':
 # Synthetic area preservation test, including a notch and a nonconvex footprint.
 p=[(0,0),(5,0),(5,3),(2,3),(2,5),(0,5)];tri=ears(p);assert abs(sum(area(q)for q in tri)-19)<1e-8
 v=[(-1,-1,0),(6,-1,0),(6,6,0),(-1,6,0)];f=[(0,1,2),(0,2,3)]
 c={'kind':'planar_paved_cell','name':'test','ring':p,'parts':tri,'bbox':bbox(p),'profile':lambda q:2.0}
 vv,ff,a=grade_faces(v,f,[c]);assert abs(sum(area([vv[i]for i in q])for q in ff)-49)<1e-6 and abs(a['coverage_by_cell_m2']['test']-19)<1e-6
 print('PASS source-constrained cell clipping preserves planar area; candidates',len(PLANES))
