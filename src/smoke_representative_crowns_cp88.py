"""Read-only CP88 geometry smoke using exact old bounds + inferred ground.
This is NumPy vector mock, not Blender scene proof or actual current ground.
"""
import sys,types,numpy as np,json,math,pathlib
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
from representative_crown_geometry_cp88 import draw
R=pathlib.Path(__file__).resolve().parents[1];J=json.load(open(R/'data'/'representative_osm_context_cp88.json'))
class Batch:
 def __init__(self):self.v=[];self.f=[]
 def add(self,v,f):self.v.extend(tuple(q)for q in v);self.f.extend(f)
rows=[]
for q in J['candidate_records']:
 lo,hi=np.array(q['CP79_exact_component']['component_bounds_m']);x,y=q['osm_xy_m'];h=(hi[2]-lo[2])/(2*.24*1.17);g=(hi[2]+lo[2])/2-h*.71
 rec={'osm_id':q['osm_id'],'osm_xy_m':[x,y],'actual_ground_support_z_m':g,'original_crown_bounds_m':[lo.tolist(),hi.tolist()],'original_crown_center_m':[x,y,(lo[2]+hi[2])/2],'original_crown_semiaxes_m':[h*.24,h*.24*.86,h*.24*1.17],'original_inferred_height_m':h,'old_trunk_radius_m':max(.12,h*.026)}
 b={k:Batch()for k in ('bark','spray0','spray1','spray2','spray3')}
 nwood=[]
 def beam(*a,**kw):nwood.append(a)
 r=draw(rec,b,beam);assert r['woody_segments']==len(nwood);rows.append(r);print(q['osm_id'],r['cards'],[round(v,3)for v in r['actual_new_leaf_span_ratio']],flush=True)
 print('',end='',flush=True)
print('PASS original CP79 old-bound math only',len(rows),'cards',sum(r['cards']for r in rows),'min span',min(min(r['actual_new_leaf_span_ratio'])for r in rows),flush=True)
