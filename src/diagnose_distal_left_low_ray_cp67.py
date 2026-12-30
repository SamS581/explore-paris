"""Diagnostic only: observed low ground lies behind residual source high platform.
No geometry correction authorized by this evidence."""
import pathlib,numpy as np,gzip,json,collections,terrace_cp2 as T
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof';j=json.load(gzip.open(F/'distal_exterior_identity_cp63.json.gz','rt'));p=np.load(D/'distal_left_low_grade_diagnostic_tin_cp67.npz');tri=p['vertices'][p['faces']].astype(float);e1=tri[:,1]-tri[:,0];e2=tri[:,2]-tri[:,0];N=np.cross(e1,e2);N/=np.linalg.norm(N,axis=-1)[:,None];out={}
for k,c in j['cameras'].items():
 C=collections.Counter();rows=[]
 for r in c['records']:
  if r['label']!='left_black_patch':continue
  a=r['actual_first'];ori=np.array(r['origin_m']);d=np.array(r['direction']);h=np.cross(d,e2);z=np.sum(e1*h,axis=1);s=ori-tri[:,0];u=np.divide((s*h).sum(1),z,out=np.zeros(len(z)),where=abs(z)>1e-9);q=np.cross(s,e1);vv=np.divide((q*d).sum(1),z,out=np.zeros(len(z)),where=abs(z)>1e-9);t=np.divide((e2*q).sum(1),z,out=np.zeros(len(z)),where=abs(z)>1e-9);ok=(abs(z)>1e-9)&(u>=-1e-8)&(vv>=-1e-8)&(u+vv<=1.00000001)&(t>0)
  if not ok.any():C['no_low_source_hit']+=1;rows.append({'pixel_xy':r['pixel_xy'],'actual_first':a,'source_low_hit':None});continue
  i=np.flatnonzero(ok)[np.argmin(t[ok])];delta=a['depth_m']-t[i];front=N[i]@-d>0;status=('earlier'if delta>.05 else'later')+'_'+('front'if front else'back');C[status]+=1;rows.append({'pixel_xy':r['pixel_xy'],'actual_first':a,'source_low_hit':{'point':(ori+t[i]*d).tolist(),'source_face':int(i),'delta_m':float(delta),'status':status}})
 out[k]={'counts':dict(C),'records':rows}
assert sum(v['counts'].get('earlier_front',0)for v in out.values())==0
(F/'distal_left_low_ray_diagnostic_cp67.json.gz').write_bytes(gzip.compress(json.dumps({'cameras':out,'selection':'Rejected geometry. Existing source low grade behind original high event-like platform or lacks support. Preserve current CP66 left defect explicitly; no unsupported ground replacement.'},separators=(',',':')).encode(),mtime=0));print({k:v['counts']for k,v in out.items()})
