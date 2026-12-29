"""Bounded source-constrained lateral retaining/stair front and actual cap.
Do not join uncovered sectors or infer concealed full architectural volumes."""
import pathlib,json
import numpy as np
import terrace_cp2 as t
ROOT=pathlib.Path(__file__).resolve().parents[1]
D=np.load(ROOT/'data/lidar_trocadero_crop_cp5_05m_open.npz');P=D['local_xyz_m'].astype(float);cl=D['classification'];s,c=((P[:,:2]-t.A)@np.array([t.U,t.V]).T).T;z=P[:,2]
rng=np.random.default_rng(369);v=[];f=[];proof={}
def xyz(st,q,h):return (*t.xy(st,q),h)
def quad(a):i=len(v);v.extend(a);f.append([i,i+1,i+2,i+3])
# Each mapped wall only defines search ROI, not its measured station.
for name,st,a,b in [('northwestern',20.45,-53,-28),('southeastern',19.4,19,51)]:
 ids=[]
 for q in np.arange(a,b,2):
  m=(c>=q)&(c<q+2);hi=m&(abs(s-(st-2))<.8)&(cl==2);lo=m&(abs(s-(st+2))<.8)&(cl==2)
  if min(hi.sum(),lo.sum())<5:continue
  h,l=np.median(z[hi]),np.median(z[lo]);mid=m&(abs(s-st)<1.6)&(z>l+.25)&(z<h-.25)&np.isin(cl,[1,2,6,65,67]);ids.extend(np.flatnonzero(mid))
 ids=np.array(ids);X=np.column_stack([np.ones(len(ids)),c[ids],z[ids]-16]);Y=s[ids]
 rng=np.random.default_rng(369);perm=rng.permutation(len(ids));H,T=perm[:len(ids)//5],perm[len(ids)//5:];best=None
 for i in range(2000):
  ix=rng.choice(T,3,replace=False);w=np.linalg.lstsq(X[ix],Y[ix],rcond=None)[0]
  if abs(w[1])>.08 or abs(w[2])>.15:continue
  r=np.abs(X[T]@w-Y[T]);n=(r<.15).sum()
  if best is None or n>best[0]:best=(n,w)
 w=best[1]
 for i in range(4):
  r=np.abs(X[T]@w-Y[T]);ix=T[r<.15];w=np.linalg.lstsq(X[ix],Y[ix],rcond=None)[0]
 tr=ids[T[np.abs(X[T]@w-Y[T])<.15]];ho=ids[H[np.abs(X[H]@w-Y[H])<.15]]
 def fr(q,h):return w[0]+w[1]*q+w[2]*(h-16)
 assert len(tr)>60 and len(ho)>15
 # Bound adjacent-sector points and direct, independently reserved side
 # grades. Source cap not assumed wall-top where no front return observed.
 centers=np.arange(a+1.5,b-1.0,3)
 records=[]
 for j,q in enumerate(centers):
  mid=(abs(c-q)<=1.5);fq=fr(q,16)
  direct=tr[abs(c[tr]-q)<=1.5];rv=ho[abs(c[ho]-q)<=1.5]
  lo=np.flatnonzero(mid&(s>fq+1.25)&(s<fq+2.6)&(cl==2));hi=np.flatnonzero(mid&(s<fq-1.25)&(s>fq-2.6)&(cl==2))
  rec={'center_cross_m':float(q),'front_train':len(direct),'front_reserved':len(rv),'upper_ground_count':len(hi),'lower_ground_count':len(lo),'qualified':False}
  if len(direct)<4 or len(rv)<1 or min(len(lo),len(hi))<12:records.append(rec);continue
  def fit_side(I):
   a=rng.permutation(I);hold,train=a[:max(1,len(a)//5)],a[max(1,len(a)//5):];xx=np.column_stack([np.ones(len(train)),c[train]-q]);coef=np.linalg.lstsq(xx,z[train],rcond=None)[0]
   err=np.abs(z[hold]-(coef[0]+coef[1]*(c[hold]-q)));return coef, float(np.median(err))
  lower,le=fit_side(lo);upper,ue=fit_side(hi)
  rec.update(lower_ground_center_m=float(lower[0]),upper_ground_center_m=float(upper[0]),lower_ground_held_m=le,upper_ground_held_m=ue)
  if max(le,ue)>.28 or upper[0]-lower[0]<.65 or np.ptp(z[direct])<.7:
   records.append(rec);continue
  # Cap eligible points near actual front, elevated above the upper-side bare earth.
  upper_at=upper[0]+upper[1]*(c-q);cap=np.flatnonzero(mid&(abs(s-fr(c,z))<.5)&(z>upper_at+.35)&(z<upper_at+1.65)&np.isin(cl,[1,2,6,65,67]))
  rec['cap_source_count']=len(cap)
  if len(cap)<3:records.append(rec);continue
  capfit,ce=fit_side(cap)
  rec.update(cap_center_m=float(capfit[0]),cap_held_m=ce)
  if ce>.30 or not upper[0]+.35<capfit[0]<upper[0]+1.65:
   records.append(rec);continue
  # Gate also requires observed intermediate vertical face source occupying
  # at least 35% of the local grade height and withheld point inside extent.
  live=(z[rv]>=lower[0]-.35)&(z[rv]<=capfit[0]+.35)
  if np.ptp(z[direct])/(capfit[0]-lower[0])<.35 or not live.any():
   records.append(rec);continue
  rec.update(qualified=True,vertical_face_z_span_m=float(np.ptp(z[direct])),front_train_range_m=[float(z[direct].min()),float(z[direct].max())],inside_reserved_count=int(live.sum()))
  records.append(rec)
 drawn=0
 for L,R in zip(records,records[1:]):
  if not L['qualified']or not R['qualified']:continue
  q0,q1=L['center_cross_m'],R['center_cross_m'];h0,h1=L['cap_center_m'],R['cap_center_m'];b0,b1=L['lower_ground_center_m'],R['lower_ground_center_m']
  quad([xyz(fr(q,h),q,h)for q,h in [(q0,b0),(q1,b1),(q1,h1),(q0,h0)]])
  drawn+=1
 proof[name]={'station_plane_coefficients':w.tolist(),'source_roi_station_m':st,'train_candidates':len(T),'held_candidates':len(H),'train_inliers':len(tr),'held_inliers':len(ho),'held_median_abs_station_m':float(np.median(abs(s[ho]-fr(c[ho],z[ho])))),'sectors':records,'drawn_adjacent_qualified_segments':drawn}
proof['limitations']='Constrained completion in adjacent independently qualified sectors only; cap and side ground gradients separately reserved, actual face point support required. No geometry interpolated through failed/unobserved sectors. Same-flight point holdouts are not independent survey accuracy. Street photo used qualitatively only, no photographic texture or protected ornament copied.'
np.savez_compressed(ROOT/'data/measured_lateral_walls_cp7.npz',vertices=np.array(v,dtype=np.float32),faces=np.array(f,dtype=np.int32))
(ROOT/'proof/lateral_wall_fit_cp7.json').write_text(json.dumps(proof,indent=2)+'\n')
for k in ('northwestern','southeastern'):
 p=proof[k];print(k, p['held_inliers'],p['held_median_abs_station_m'],'qualified',sum(q['qualified']for q in p['sectors']),'drawn',p['drawn_adjacent_qualified_segments'])
print('total quads',len(f))
