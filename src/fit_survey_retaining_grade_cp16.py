"""Use exact independently mapped wall-plan lines with two-sided observed
ground planes; the resulting retaining vertical face would be inferred.
No source labels or isolated vertical points are used to select the fit.
Survey altitude labels are an independent reserved absolute height check.
"""
import numpy as np, json,gzip,math,pathlib
from scipy.spatial import cKDTree
from acquire_terrain import to_xy
import terrace_cp2 as T
ROOT=pathlib.Path(__file__).resolve().parents[1];D=ROOT/'data';F=ROOT/'proof'
S=json.load(gzip.open(D/'survey_walls_cp16_60m.json.gz','rt'))['records']
labels=json.load(gzip.open(D/'survey_altitudes_cp16_60m.json.gz','rt'))['records']
A=np.load(D/'lidar_fountain_crop_cp8_05m_open.npz');P=A['local_xyz_m'][A['classification']==2].astype(float)
st,cr=((P[:,:2]-np.array(T.A))@np.array([T.U,T.V]).T).T
P=P[~((st>=97)&(st<=183.7)&(cr>=-18.7)&(cr<=13.95)&(P[:,2]>6)&(P[:,2]<7.1))]
# Predeclared random split independent of numeric survey labels. Retain measured
# grade only; do not use held points to tune thresholds or candidate heights.
rng=np.random.default_rng(1640);h=rng.random(len(P))<.25;train=P[~h];held=P[h]
tr=cKDTree(train[:,:2]);ht=cKDTree(held[:,:2])
LP=np.array([(*to_xy(x['geo_point_2d']['lon'],x['geo_point_2d']['lat']),x['altitude_en_metre']-33.88) for x in labels]);lt=cKDTree(LP[:,:2]);records=[];reject={}
def rej(k):reject[k]=reject.get(k,0)+1
for row in S:
 g=row['geo_shape']['geometry']
 if g['type']!='LineString':continue
 xy=np.array([to_xy(*p[:2])for p in g['coordinates']])
 for a,b in zip(xy[:-1],xy[1:]):
  L=np.linalg.norm(b-a)
  if L<3:continue
  u=(b-a)/L;v=np.array([-u[1],u[0]])
  for j in range(int(L//3)):
   x=a+u*j*3;mid=x+u*1.5
   def crop(tree,p,sign):
    q=p[tree.query_ball_point(mid,2.5)];s=(q[:,:2]-x)@u;c=(q[:,:2]-x)@v
    good=(s>=0)&(s<=3)&(sign*c>=.35)&(sign*c<=1.55)
    return np.column_stack([s[good],c[good],q[good,2]])
   fits=[];metrics=[];good=True
   for sign in (-1,1):
    Q=crop(tr,train,sign);H=crop(ht,held,sign)
    if len(Q)<12 or len(H)<5 or len(set((Q[:,0]//.75).astype(int)))<4 or np.ptp(Q[:,1])<.6:
     rej('insufficient_side_coverage');good=False;break
    X=np.column_stack([Q[:,:2],np.ones(len(Q))]);w=np.linalg.lstsq(X,Q[:,2],rcond=None)[0]
    err=abs(X@w-Q[:,2]);Hpred=np.column_stack([H[:,:2],np.ones(len(H))])@w;herr=abs(Hpred-H[:,2])
    if np.linalg.norm(w[:2])>.35 or np.quantile(err,.90)>.16 or np.median(herr)>.10 or np.quantile(herr,.9)>.23:
     rej('side_plane_not_coherent');good=False;break
    fits.append(w);metrics.append({'train_points':len(Q),'held_points':len(H),'held_abs_median_m':float(np.median(herr)),'held_abs_p90_m':float(np.quantile(herr,.9))})
   if not good:continue
   e=np.array([[0,0,1],[3,0,1]])@np.array(fits).T;diff=e[:,1]-e[:,0]
   if min(abs(diff))<.55 or max(abs(diff))>5 or diff[0]*diff[1]<=0 or abs(diff[0]-diff[1])>.5:
    rej('no_consistent_jump');continue
   # Verify independent survey label absolute elevations on each side where
   # same side geometry is not ambiguous; no label used during training.
   sides=[]
   for sign,w in zip((-1,1),fits):
    Q=crop(lt,LP,sign);err=abs(np.column_stack([Q[:,:2],np.ones(len(Q))])@w-Q[:,2])
    sides.append({'label_count':len(Q),'median_m':float(np.median(err))if len(Q)else None,'all_abs_errors_m':err.tolist()})
   records.append({'source_wall':row['objectid'],'start_xy':x.tolist(),'end_xy':(x+3*u).tolist(),'length_m':3,'side_plane_coefficients':np.array(fits).tolist(),'end_grade_m':e.tolist(),'height_jump_m':diff.tolist(),'side_metrics':metrics,'independent_survey_labels':sides})
out={'plan_wall_records':len(S),'qualified_3m_segments':len(records),'qualified_length_m':len(records)*3,'rejections':reject,'records':records,'limits':'Plan x/y source; independent train/held LiDAR side surfaces. Wall-face shape itself modeled inference, not observed. Survey labels outside fit; uncertain datum/curb semantics for individual points. No new surface until overlap and actual visual checks.'}
(F/'survey_retaining_grade_fit_cp16.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({k:v for k,v in out.items() if k!='records'},indent=2))
