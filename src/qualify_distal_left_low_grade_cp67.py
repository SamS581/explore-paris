"""Bounded actual LiDAR exterior ground TIN. Held source blocks and municipal checks.
No interpolation across source rim, steep grade jumps or sparse unsupported cells.
"""
import pathlib,json,gzip,hashlib,numpy as np
from scipy.spatial import Delaunay,cKDTree
import terrace_cp2 as T
from acquire_terrain import to_xy
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof';sf=D/'lidar_distal_exterior_cp65_05m_open.npz';old=D/'lidar_fountain_crop_cp8_05m_open.npz';N=np.load(sf);P=np.load(old);v=N['local_xyz_m'].astype(float);p=P['local_xyz_m'].astype(float);dist,_=cKDTree(p).query(v,distance_upper_bound=.002);assert sum(np.isfinite(dist))>20000
g=v[N['classification']==2];sc=(g[:,:2]-T.A)@np.array([T.U,T.V]).T;q=json.load(open(D/'distal_basin_fit_cp62.json'));C=np.array(q['center_sc_m']);radius=q['outer_catch_outer_radius_m']+.35
# Left residual lower grade only; high event-like flat platform omitted.
mask=(sc[:,0]>198.0)&(sc[:,0]<213)&(sc[:,1]>-8)&(sc[:,1]<20)&(np.linalg.norm(sc-C,axis=1)>radius)&(g[:,2]>2.85)&(g[:,2]<3.55)
g=g[mask];sc=sc[mask];cells=np.floor(sc/.5).astype(int);unique,idx=np.unique(cells,axis=0,return_inverse=True);pts=[];cc=[];support=[]
for i,key in enumerate(unique):
 m=idx==i;gg=g[m]
 if len(gg)<3 or np.quantile(gg[:,2],.9)-np.quantile(gg[:,2],.1)>.24:continue
 pts.append(np.median(gg,axis=0));cc.append(key);support.append(int(m.sum()))
V=np.array(pts);SC=(V[:,:2]-T.A)@np.array([T.U,T.V]).T;cc=np.array(cc);support=np.array(support)
# Hold dispersed entire .5m source cells; repeat by grouped 1.5m block as
# a more difficult independent same-flight test. Tune neither on candidate images.
def evaluate(hold,maxedge):
 tri=Delaunay(SC[~hold]);ind=np.flatnonzero(~hold);ss=tri.simplices
 Z=V[ind[ss],2];vv=SC[ind[ss]];ed=np.linalg.norm(vv-np.roll(vv,1,axis=1),axis=2);dz=abs(Z-np.roll(Z,1,axis=1))
 good=(ed.max(1)<maxedge)&(np.max(dz/np.maximum(ed,.001),axis=1)<.72)&(np.linalg.norm(vv.mean(1)-C,axis=1)>radius)
 h=np.flatnonzero(hold);si=tri.find_simplex(SC[h]);ok=si>=0;vi=np.flatnonzero(ok);ok[vi]=good[si[vi]];h=h[ok];si=si[ok]
 M=tri.transform[si,:2];head=np.einsum('nij,nj->ni',M,SC[h]-tri.transform[si,2]);bary=np.c_[head,1-head.sum(1)];pred=(Z[si]*bary).sum(1);err=abs(pred-V[h,2]);return {'held_cell_count':int(hold.sum()),'qualified_held_cell_count':len(h),'held_median_abs_m':float(np.median(err)),'held_p90_abs_m':float(np.quantile(err,.9)),'held_p95_abs_m':float(np.quantile(err,.95)),'held_max_abs_m':float(max(err))}
held1=((cc[:,0]*37+cc[:,1]*17)%5)==0;block=np.floor(cc/3).astype(int);held2=((block[:,0]*37+block[:,1]*17)%5)==0
A=evaluate(held1,1.5);B=evaluate(held2,2.25);source_gate=A['qualified_held_cell_count']>100 and A['held_p90_abs_m']<.12 and B['qualified_held_cell_count']>60 and B['held_p90_abs_m']<.16;print('original CP65 source sample gate',source_gate,A,B)
tri=Delaunay(SC);ss=tri.simplices;Z=V[ss,2];vv=SC[ss];ed=np.linalg.norm(vv-np.roll(vv,1,axis=1),axis=2);dz=abs(Z-np.roll(Z,1,axis=1))
good=(ed.max(1)<1.3)&(np.max(dz/np.maximum(ed,.001),axis=1)<.72)&(np.linalg.norm(vv.mean(1)-C,axis=1)>radius)
# Exact whole source TIN triangle outside the known curved municipal crest.
for i in np.flatnonzero(good):
 a=vv[i]
 for x,y in zip(a,np.roll(a,1,axis=0)):
  e=y-x;t=min(1,max(0,(C-x)@e/(e@e)))
  if np.linalg.norm(x+t*e-C)<=radius:good[i]=False;break
faces=ss[good];# make upward orientation in actual world x/y
norm=np.cross(V[faces[:,1]]-V[faces[:,0]],V[faces[:,2]]-V[faces[:,0]]);flip=norm[:,2]<0;faces[flip]=faces[flip][:,[0,2,1]]
# Independent municipal labels, only ground-level nearest source, exclude
# crest paired upper labels/steps where label meaning differs from terrain.
L=[]
for r in json.load(gzip.open(D/'distal_basin_survey_altitudes_cp62.json.gz','rt'))['records']:
 p=r['geo_point_2d'];s,c=T.station(to_xy(p['lon'],p['lat']));z=r['altitude_en_metre']-T.DATUM;scq=np.array([s,c]);i=int(tri.find_simplex(scq))
 if i<0 or not good[i] or not(198<s<213 and -8<c<20):continue
 f=tri.transform[i];u=f[:2]@(scq-f[2]);b=np.r_[u,1-u.sum()];pred=float(b@V[ss[i],2]);L.append({'id':r['id'],'station_cross_m':[s,c],'municipal_label_rel_z_m':z,'lidar_surface_predicted_z_m':pred,'abs_delta_m':abs(pred-z)})
err=[r['abs_delta_m']for r in L];municipal_gate=len(err)>=5 and np.median(err)<.10 and np.quantile(err,.9)<.30;print('municipal gate',municipal_gate,len(err))
np.savez_compressed(D/'distal_left_low_grade_diagnostic_tin_cp67.npz',vertices=V.astype(np.float32),faces=faces.astype(np.int32),station_cross=SC,source_cell_support=support)
O={'diagnostic_only':True,'original_cp65_hold_gate':bool(source_gate),'original_municipal_gate':bool(municipal_gate),'source_archive':sf.name,'source_sha256':hashlib.sha256(sf.read_bytes()).hexdigest(),'original_source_overlap_2mm':int(np.isfinite(dist).sum()),'original_overlap_max_residual_m':float(max(dist[np.isfinite(dist)])),'class2_qualified_domain_points':len(g),'source_cell_vertices':len(V),'qualified_upward_tin_triangles':len(faces),'held_cell_test':A,'held_1_5m_block_test':B,'municipal_independent_height_labels':L,'municipal_label_median_abs_m':float(np.median(err)),'municipal_label_p90_abs_m':float(np.quantile(err,.9)),'limits':'Same flight holdout, not independent absolute survey. Municipal labels distinct static source, ambiguous upper/lower labels retained rather than tuned. Ground class and low spread support only, exact outside CP62 crest, no high event-like platform, no geometry replacement yet.'}
(F/'distal_left_low_grade_diagnostic_fit_cp67.json').write_text(json.dumps(O,indent=2)+'\n');print({k:v for k,v in O.items()if k!='municipal_independent_height_labels'})
