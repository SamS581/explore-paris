"""Source PVP wall plan geometry as independent x/y prior. Retain only
locally observed vertical extent with train and reserved LiDAR interior-height
support. Wall/fence class missing; do not infer solid wall from plan alone."""
import json,gzip,math,pathlib,numpy as np
from scipy.spatial import cKDTree
from acquire_terrain import to_xy
import terrace_cp2 as T
ROOT=pathlib.Path(__file__).resolve().parents[1];D=ROOT/'data';F=ROOT/'proof'
r=json.load(gzip.open(D/'survey_walls_cp16_60m.json.gz','rt'))['records']
A=np.load(D/'lidar_fountain_crop_cp8_05m_open.npz')
P=A['local_xyz_m'].astype(float);cl=A['classification'];st,cr=((P[:,:2]-np.array(T.A))@np.array([T.U,T.V]).T).T
ok=np.isin(cl,[1,2,6])&~((st>=97)&(st<=183.7)&(cr>=-18.7)&(cr<=13.95)&(P[:,2]>15)&(cl==6))
P=P[ok]
rng=np.random.default_rng(1629);hold=rng.random(len(P))<.2
train=P[~hold];reserved=P[hold]
tr=cKDTree(train[:,:2]);ht=cKDTree(reserved[:,:2])
out=[];reasons={}
def reject(k):reasons[k]=reasons.get(k,0)+1
for row in r:
 g=row['geo_shape']['geometry']
 if g['type']!='LineString':continue
 xy=np.array([to_xy(*p[:2]) for p in g['coordinates']])
 for a,b in zip(xy[:-1],xy[1:]):
  L=np.linalg.norm(b-a)
  if L<3:continue
  U=(b-a)/L;V=np.array([-U[1],U[0]])
  for j in range(int(np.floor(L/3))):
   x=a+U*j*3;y=x+U*3;mid=(x+y)/2
   def slab(tree,p):
    q=p[tree.query_ball_point(mid,1.66)]
    s=(q[:,:2]-x)@U;d=(q[:,:2]-x)@V
    good=(s>=.02)&(s<=2.98)&(abs(d)<.28)
    return np.column_stack([s[good],d[good],q[good,2]])
   Q=slab(tr,train);H=slab(ht,reserved)
   if len(Q)<35 or len(H)<6:reject('not_enough_points');continue
   # Vertical profile robust per .5m segment; require measured midlevel
   # support, excluding mere two horizontal tier edge layers.
   bins=np.arange(0,3.01,.5);parts=[];bad=False
   for lo,hi in zip(bins[:-1],bins[1:]):
    qq=Q[(Q[:,0]>=lo)&(Q[:,0]<hi)]
    if len(qq)<5:bad=True;break
    zl,zh=np.quantile(qq[:,2],[.05,.95]);span=zh-zl
    if span<.55 or span>5:bad=True;break
    midp=qq[(qq[:,2]>zl+.2*span)&(qq[:,2]<zh-.2*span)]
    if len(midp)<3 or np.ptp(midp[:,2])<.15:bad=True;break
    parts.append((zl,zh,float(np.median(midp[:,1]))))
   if bad:reject('incomplete_vertical_coverage');continue
   z=np.array(parts)
   if np.ptp(z[:,2])>.18 or np.ptp(z[:,0])>.75 or np.ptp(z[:,1])>.75:reject('noncoherent_wall');continue
   off=float(np.median(z[:,2]));zl,zh=np.median(z[:,:2],axis=0);span=zh-zl
   h=H[(H[:,2]>zl+.15*span)&(H[:,2]<zh-.15*span)]
   if len(h)<5 or len(set((h[:,0]//.5).astype(int)))<3 or np.ptp(h[:,2])<.25:reject('reserved_interior_insufficient');continue
   err=abs(h[:,1]-off)
   if np.median(err)>.10 or np.quantile(err,.95)>.22:reject('reserved_plane_error');continue
   out.append({'source_wall':row['objectid'],'start_xy':(x+V*off).tolist(),'end_xy':(y+V*off).tolist(),'length_m':3,'z_low_rel_m':float(zl),'z_high_rel_m':float(zh),'source_plan_offset_m':off,'training_count':len(Q),'held_interior_count':len(h),'held_plane_abs_median_m':float(np.median(err)),'held_plane_p95_m':float(np.quantile(err,.95)),'span_all_six_bins_m':z[:,:2].tolist()})
result={'plan_wall_records':len(r),'qualified_segments':len(out),'qualified_length_m':3*len(out),'rejections':reasons,'records':out,'limit':'Only local 3m observed strip; source line type unspecified. Candidate may overlap previously measured walls, not yet selected. No extended inferred wall across unsupported grade.'}
(F/'survey_wall_fit_cp16.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({k:v for k,v in result.items() if k!='records'},indent=2))
