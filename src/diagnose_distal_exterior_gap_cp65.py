"""Offline exact actual local mesh comparison to earlier qualified source TIN.
No scene mutation. Quantify uncovered or discrepant source ground at front hits.
"""
import pathlib,json,gzip,numpy as np,collections,hashlib
from shapely.geometry import Polygon,Point
from shapely.strtree import STRtree
import terrace_cp2 as T
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof';Q=json.load(gzip.open(D/'actual_distal_exterior_geometry_cp65.json.gz','rt'));K=json.load(gzip.open(F/'distal_exterior_identity_cp63.json.gz','rt'));M=np.load(D/'distal_exterior_grade_tin_cp65.npz');tri=M['vertices'][M['faces']].astype(float);e1=tri[:,1]-tri[:,0];e2=tri[:,2]-tri[:,0];N=np.cross(e1,e2);N/=np.linalg.norm(N,axis=-1)[:,None]
old=[];polys=[]
for name,o in Q['objects'].items():
 for f in o['local_faces']:
  a=np.array(f['xyz']);p=Polygon(a[:,:2])
  if not p.is_valid or p.area<1e-8:continue
  # triangulate convex quads for plane interpolation; nearly vertical XY skipped.
  for i in range(1,len(a)-1):
   t=a[[0,i,i+1]];p=Polygon(t[:,:2])
   if p.area<1e-8:continue
   w=np.linalg.solve(np.c_[t[:,:2],np.ones(3)],t[:,2]);old.append((name,f['face_id'],f['material_index'],w));polys.append(p)
tree=STRtree(polys)
def ground(xy):
 p=Point(xy);hits=[]
 for i in tree.query(p,predicate='intersects'):
  name,f,m,w=old[int(i)];z=float(np.r_[xy,1]@w);hits.append({'object':name,'face_id':f,'material_index':m,'z_m':z})
 return sorted(hits,key=lambda a:-a['z_m'])
def source_hit(ori,d):
 h=np.cross(d,e2);z=np.sum(e1*h,axis=1);s=ori-tri[:,0];u=np.divide((s*h).sum(1),z,out=np.zeros(len(z)),where=abs(z)>1e-9);q=np.cross(s,e1);vv=np.divide(q@d,z,out=np.zeros(len(z)),where=abs(z)>1e-9);t=np.divide((e2*q).sum(1),z,out=np.zeros(len(z)),where=abs(z)>1e-9);ok=(abs(z)>1e-9)&(u>=-1e-8)&(vv>=-1e-8)&(u+vv<=1.00000001)&(t>0)
 if not ok.any():return None
 i=np.flatnonzero(ok)[np.argmin(t[ok])];return i,t[i],ori+t[i]*d,float(N[i]@-d)
out={}
for k,c in K['cameras'].items():
 rows=[];count=collections.Counter()
 for r in c['records']:
  a=r['actual_first'];ori=np.array(r['origin_m']);d=np.array(r['direction']);hit=source_hit(ori,d)
  if hit is None:count[(r['label'],'source_no_hit')]+=1;continue
  i,t,p,v=hit;delta=a['depth_m']-t;g=ground(p[:2]);top=g[0]if g else None;dz=float(p[2]-top['z_m'])if top else None
  status='source_earlier_front' if delta>.05 and v>0 else 'source_not_earlier_front'
  category='uncovered_xy'if not top else ('source_above_actual_gt_0.20'if dz>.20 else 'source_below_actual_gt_0.20'if dz<-.20 else 'source_agrees_actual_within_0.20')
  count[(r['label'],status,category)]+=1
  rows.append({'label':r['label'],'pixel_xy':r['pixel_xy'],'control':r['control'],'source_tin_face_id':int(i),'source_point_m':p.tolist(),'source_station_cross_m':list(T.station(p[:2])),'source_front_cosine':v,'source_depth_advantage_m':delta,'existing_terrain_top_at_source_xy':top,'existing_all_hits_at_source_xy':g[:8],'source_minus_actual_z_m':dz,'existing_actual_camera_hit':a})
 out[k]={'counts':[{'category':list(x),'count':n}for x,n in count.most_common()],'records':rows};print(k,out[k]['counts'])
O={'source_actual_mesh_sha256':hashlib.sha256((D/'actual_distal_exterior_geometry_cp65.json.gz').read_bytes()).hexdigest(),'source_grade_tin_sha256':hashlib.sha256((D/'distal_exterior_grade_tin_cp65.npz').read_bytes()).hexdigest(),'actual_local_triangle_count':len(polys),'cameras':out,'limits':'Source TIN nearest front-hit compared to exact existing primary surface and vertical supports. Intersections only, not scene replacement. No source extrapolation, no arbitrary fill or render.'}
(F/'distal_exterior_gap_diagnosis_cp65.json.gz').write_bytes(gzip.compress(json.dumps(O,separators=(',',':')).encode(),mtime=0))
