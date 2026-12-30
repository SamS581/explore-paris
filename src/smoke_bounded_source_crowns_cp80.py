import sys,types,numpy as np,json,math
class Vector(np.ndarray):
 def __new__(cls,a):return np.asarray(tuple(a),float).view(cls)
 @property
 def length(self):return float(np.linalg.norm(self))
 def normalize(self):self[:]/=self.length
 def normalized(self):return Vector(self/self.length)
 def cross(self,z):return Vector(np.cross(self,z))
 @property
 def x(self):return self[0]
 @x.setter
 def x(self,v):self[0]=v
 @property
 def y(self):return self[1]
 @y.setter
 def y(self,v):self[1]=v
 @property
 def z(self):return self[2]
 @z.setter
 def z(self,v):self[2]=v
sys.modules['mathutils']=types.SimpleNamespace(Vector=Vector)
import measured_paulownia_geometry_cp34 as PAUL
import bounded_source_crown_geometry_cp80 as PLANE
from scipy.spatial import cKDTree
class Batch:
 def __init__(self):self.v=[];self.f=[]
 def add(self,v,f):self.v.extend(tuple(q)for q in v);self.f.extend(f)
J=json.load(open('data/distal_source_trees_cp80.json'));K=json.load(open('proof/distal_tree_exact_removal_preflight_cp80.json'));z={q['municipal_id']:q['actual_ground_support_z_m']for q in K['records']}
for q in J['records']:
 i=q['municipal_id'];ground=z[i];meas=q['source_genus']=='Paulownia';keys=(['paulownia_bark_cp34']+[f'paulownia_spray_cp34_{j}'for j in range(3)])if meas else (['plane_bark_cp31']+[f'plane_spray_cp31_{j}'for j in range(4)]);b={k:Batch()for k in keys};wood=[]
 def beam(k,a,b,r,sides=6,r2=None):
  wood.append((list(a),list(b)));a=Vector(a);b0=Vector(b);d=b0-a
  if d.length<.001:return
  d.normalize();u=d.cross(Vector((0,0,1)))
  if u.length<.01:u=d.cross(Vector((0,1,0)))
  u.normalize();v=d.cross(u).normalized();r2=r if r2 is None else r2
  vs=[p+(u*math.cos(j*math.tau/sides)+v*math.sin(j*math.tau/sides))*rr for p,rr in ((a,r),(b0,r2))for j in range(sides)];batches0[k].add(vs,[])
 batches0=b;
 try:
  if meas:
   r=PAUL.draw_tree(q,np.array(J['measured_paulownia_anchors_xyz_m']),ground,b,beam);d=cKDTree(r['actual_card_centers_m']).query(q['held_points_xyz_m'])[0];print(i,'measured',r['cards'],len(r['active_anchor_indices']),np.mean(d<=.85),r['modeled_leaf_bounds_m'])
  else:
   r=PLANE.draw_tree(q,ground,b,beam);bounds=np.array(r['actual_generated_bounds_m']);leafpts=np.array([v for k,bt in b.items()if k!=keys[0]for v in bt.v]);woodpts=np.array(b[keys[0]].v);limit=r['modeled_horizontal_crown_limit_m'];lr=float(np.max(np.linalg.norm(leafpts[:,:2]-q['osm_xy_m'],axis=1)));wr=float(np.max(np.linalg.norm(woodpts[:,:2]-q['osm_xy_m'],axis=1)));assert lr<=limit+.0001 and wr<=limit+.25;print(i,q['source_genus'],r['cards'],len(wood),'h',round(bounds[1,2]-ground,3),'xy extent',np.round(bounds[1,:2]-bounds[0,:2],2),'radius leaf/wood/limit',np.round([lr,wr,limit],3))
 except Exception as e:print('FAIL',i,repr(e))
