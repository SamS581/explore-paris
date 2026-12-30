"""Map exact coarse face/actual grade discrepancy to source TIN vertices.
Read-only source/scene proof; preserves exact target and control points."""
import pathlib,json,gzip,numpy as np,hashlib,collections
from shapely.geometry import Polygon,Point
from shapely.strtree import STRtree
from PIL import Image,ImageDraw
import terrace_cp2 as T
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof';E=json.load(gzip.open(D/'actual_distal_exterior_geometry_cp65.json.gz','rt'));J=json.load(gzip.open(F/'distal_exterior_gap_diagnosis_cp65.json.gz','rt'));M=np.load(D/'distal_exterior_grade_tin_cp65.npz');V=M['vertices'].astype(float);SC=M['station_cross'];ff=M['faces'];old=[];polys=[]
for f in E['objects']['IGN terrain, 25 m grid, ground datum at tower']['local_faces']:
 a=np.array(f['xyz']);p=Polygon(a[:,:2])
 if not p.is_valid or p.area<1e-8:continue
 coef=np.linalg.solve(np.c_[a[:,:2],np.ones(3)],a[:,2]);old.append((f['face_id'],coef,f['material_index']));polys.append(p)
tree=STRtree(polys);ids=np.full(len(V),-1);dz=np.full(len(V),np.nan)
for i,p in enumerate(V):
 h=[]
 for j in tree.query(Point(p[:2]),predicate='intersects'):
  id,w,mi=old[int(j)];h.append((float(np.r_[p[:2],1]@w),id,mi))
 if h:
  z,id,mi=max(h);ids[i]=id;dz[i]=p[2]-z
np.savez_compressed(D/'distal_exterior_vertex_deficits_cp66.npz',source_vertex_ids=np.arange(len(V)),existing_top_face_ids=ids,source_minus_actual_z_m=dz)
# Registered plan visualization in station/cross: red >.25m, orange >.15m,
# grey +/- .10m, blue existing higher. Targets magenta and bright controls green.
size=22;b=[13,177.5,36.5,207];W=round((b[2]-b[0])*size);H=round((b[3]-b[1])*size);im=Image.new('RGB',(W,H),'white');d=ImageDraw.Draw(im)
def xy(s,c):return ((c-b[0])*size,(s-b[1])*size)
for i,(s,c)in enumerate(SC):
 x,y=xy(s,c);z=dz[i];col='#000000'if not np.isfinite(z)else('#c50000'if z>.40 else'#ed480a'if z>.25 else'#f5a42b'if z>.15 else'#d9d966'if z>.10 else'#b5b5b5'if z>=-.1 else'#2377e8')
 d.rectangle((x-3,y-3,x+3,y+3),fill=col)
for k,c in J['cameras'].items():
 for r in c['records']:
  if r['source_depth_advantage_m']<=.05 or r['source_front_cosine']<=0:continue
  s,t=r['source_station_cross_m'];x,y=xy(s,t);d.ellipse((x-2,y-2,x+2,y+2),fill='#00dd00'if r['control']else'#d000cd')
for s in range(180,207,5):
 yy=xy(s,b[0])[1];d.line((0,yy,W,yy),fill='#808080');d.text((0,yy),str(s),fill='black')
for c in range(15,37,5):
 xx=xy(b[1],c)[0];d.line((xx,0,xx,H),fill='#808080');d.text((xx,0),str(c),fill='black')
im.save(F/'distal_exterior_grade_deficit_map_cp66.png')
for id in (20405,20406,20407,20408,20409,20061,20063,20065):
 a=dz[ids==id];print(id,len(a),np.quantile(a,[0,.1,.5,.9,1]) if len(a)else None)
