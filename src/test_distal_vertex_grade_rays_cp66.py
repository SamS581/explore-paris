"""Exact local mesh offline original/candidate ray check at frozen CP63 pixels.
Independent source grade verifies changed controls only when improvement.
"""
import pathlib,json,gzip,numpy as np,collections
from shapely.geometry import Polygon,Point
from shapely.strtree import STRtree
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
Q=json.load(gzip.open(D/'actual_distal_exterior_geometry_cp65.json.gz','rt'));K=json.load(gzip.open(F/'distal_exterior_identity_cp63.json.gz','rt'));C=json.load(open(D/'distal_vertex_grade_cp66.json'));old=[];new=[];meta=[]
name0='IGN terrain, 25 m grid, ground datum at tower'
for name,o in Q['objects'].items():
 for f in o['local_faces']:
  a=np.array(f['xyz']);b=np.array(C['candidate_face_xyz'].get(str(f['face_id']),f['xyz']))if name==name0 else a
  for i in range(1,len(a)-1):old.append(a[[0,i,i+1]]);new.append(b[[0,i,i+1]]);meta.append((name,f['face_id'],f['material_index']))
old=np.array(old);new=np.array(new)
class Rays:
 def __init__(self,tri):
  self.tri=tri;self.e1=tri[:,1]-tri[:,0];self.e2=tri[:,2]-tri[:,0];self.N=np.cross(self.e1,self.e2);n=np.linalg.norm(self.N,axis=-1);self.N/=np.maximum(n[:,None],1e-15)
 def hit(self,ori,d):
  h=np.cross(d,self.e2);z=np.sum(self.e1*h,axis=1);s=ori-self.tri[:,0];u=np.divide((s*h).sum(1),z,out=np.zeros(len(z)),where=abs(z)>1e-10);q=np.cross(s,self.e1);v=np.divide((q*d).sum(1),z,out=np.zeros(len(z)),where=abs(z)>1e-10);t=np.divide((self.e2*q).sum(1),z,out=np.zeros(len(z)),where=abs(z)>1e-10);ok=(abs(z)>1e-10)&(u>=-1e-8)&(v>=-1e-8)&(u+v<=1.00000001)&(t>0)
  if not ok.any():return None
  i=np.flatnonzero(ok)[np.argmin(t[ok])];return {'object':meta[i][0],'face':meta[i][1],'material_index':meta[i][2],'depth_m':float(t[i]),'point_m':(ori+t[i]*d).tolist(),'front_cosine':float(self.N[i]@-d)}
A=Rays(old);B=Rays(new);M=np.load(D/'distal_exterior_grade_tin_cp65.npz');SV=M['vertices'][M['faces']].astype(float);P=[Polygon(f[:,:2])for f in SV];tree=STRtree(P)
oldface={f['face_id']:np.array(f['xyz'])for f in Q['objects'][name0]['local_faces']};affected=C['affected_incident_face_ids']
def sourcez(xy):
 h=[]
 for i in tree.query(Point(xy),predicate='intersects'):
  f=SV[int(i)];w=np.linalg.solve(np.c_[f[:,:2],np.ones(3)],f[:,2]);h.append(float(np.r_[xy,1]@w))
 return float(np.mean(h))if h else None
out={};fail=[];counter=collections.Counter()
for key,c in K['cameras'].items():
 rows=[]
 for r in c['records']:
  d=np.array(r['direction']);ori=np.array(r['origin_m']);a=A.hit(ori,d);b=B.hit(ori,d);act=r['actual_first'];same=bool(a and a['object']==act['object'] and abs(a['depth_m']-act['depth_m'])<.003)
  if not same:fail.append({'camera':key,'pixel_xy':r['pixel_xy'],'old_offline':a,'actual':act})
  if not b:status='lost'
  elif not a:status='new'
  elif b['object']==a['object'] and b['face']==a['face'] and abs(b['depth_m']-a['depth_m'])<.002:status='identical'
  elif b['front_cosine']>0:status='changed_front'
  else:status='changed_back'
  g=None
  if b and status.startswith('changed') and b['object']==name0 and b['face']in affected:
   xy=b['point_m'][:2];v=oldface[b['face']];w=np.linalg.solve(np.c_[v[:,:2],np.ones(3)],v[:,2]);z0=float(np.r_[xy,1]@w);z1=b['point_m'][2];zs=sourcez(xy)
   if zs is not None:g={'source_z_m':zs,'old_z_m':z0,'new_z_m':z1,'old_error_m':abs(zs-z0),'new_error_m':abs(zs-z1),'improved':abs(zs-z1)<abs(zs-z0)}
  counter[(key,r['label'],status)]+=1
  rows.append({'label':r['label'],'pixel_xy':r['pixel_xy'],'control':r['control'],'original_offline_actual_match':same,'old':a,'candidate':b,'status':status,'independent_source_grade_at_new_hit':g})
 out[key]=rows
assert len(fail)<=3,fail[:3]
summary={};changed_controls=[]
for key,rows in out.items():
 summary[key]={}
 for label in sorted(set(r['label']for r in rows)):
  rr=[r for r in rows if r['label']==label];g=[r['independent_source_grade_at_new_hit']for r in rr if r['independent_source_grade_at_new_hit']]
  counts=collections.Counter(r['status']for r in rr);s={'counts':dict(counts),'source_qualified_changes':len(g),'source_grade_improved_changes':sum(x['improved']for x in g),'source_grade_old_median_error_m':float(np.median([x['old_error_m']for x in g]))if g else None,'source_grade_new_median_error_m':float(np.median([x['new_error_m']for x in g]))if g else None}
  summary[key][label]=s
  changed_controls+= [r for r in rr if r['control']and r['status']!='identical']
print(json.dumps(summary,indent=2));print('offline old replay failures',len(fail),'changed controls',len(changed_controls),'qualified',sum(r['independent_source_grade_at_new_hit']is not None for r in changed_controls),'improved',sum(bool(r['independent_source_grade_at_new_hit']and r['independent_source_grade_at_new_hit']['improved'])for r in changed_controls))
O={'actual_old_replay_failures':fail,'summary':summary,'records':out,'all_frozen_rays':sum(len(r)for r in out.values()),'limits':'Offline exact local geometry, actual original CP62 hit replay checked within 3mm. Source ground at changed new hit independent of old coarse mesh; not rendered radiance. Candidate not accepted unless actual clear controls and source grade verified.'}
(F/'distal_vertex_grade_ray_test_cp66.json.gz').write_bytes(gzip.compress(json.dumps(O,separators=(',',':')).encode(),mtime=0))
