"""Exact municipal source stair noses and source-held inferred tread heights.
No rendering. Preserve source-grade evidence; physical stair profile distinct
from smoothed bare-earth returns, no undocumented stairs or route expansion.
"""
import pathlib,json,gzip,collections
import numpy as np
from shapely.geometry import Polygon
from shapely.ops import unary_union
from acquire_terrain import to_xy
import terrace_cp2 as T
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
J=json.load(gzip.open(D/'upper_stair_details_cp55.json.gz','rt'));lines=[]
for r in J['records']:
 p=np.array(r['geo_shape']['geometry']['coordinates'])
 if p.shape!=(2,2):continue
 sc=(np.array([to_xy(*q)for q in p])-T.A)@np.array([T.U,T.V]).T;sc=sc[np.argsort(sc[:,0])];mi,ma=sc.min(0),sc.max(0)
 if 8.1<=mi[0]<=8.9 and 19.8<=ma[0]<=20.1 and ma[1]-mi[1]<.15 and 19.3<=mi[1]<=40:lines.append((r['objectid'],float(np.interp(14.,sc[:,0],sc[:,1])),sc))
lines.sort(key=lambda q:q[1]);assert len(lines)==54
spacing=np.diff([x[1]for x in lines]);assert .38<spacing.min() and spacing.max()<.39
L=np.load(D/'lidar_trocadero_crop_cp5_05m_open.npz');P=L['local_xyz_m'];cl=L['classification'];s,c=((P[:,:2]-T.A)@np.array([T.U,T.V]).T).T;z=P[:,2]
edges=np.array([np.interp(s,x[2][:,0],x[2][:,1])for x in lines]).T;idx=(c[:,None]>edges).sum(1)-1
safe=(s>9)&(s<19)&(idx>=0)&(idx<53)&(cl==2)&(z>13)&(z<20.1)
H=(np.floor((s-8)/.5).astype(int)*13+np.floor((c-19)/.5).astype(int)*19)%5==0
margin=np.zeros(len(s));ii=np.flatnonzero(safe);margin[ii]=np.minimum(c[ii]-edges[ii,idx[ii]],edges[ii,idx[ii]+1]-c[ii]);safe=safe&(margin>.04)
X=np.c_[np.ones(len(s)),idx,s-14];tr=safe&~H;he=safe&H
w=np.linalg.lstsq(X[tr],z[tr],rcond=None)[0];e=abs(X[he]@w-z[he]);assert .115<w[1]<.125 and np.quantile(e,.9)<.06
Xp=np.c_[np.ones(len(s)),c-29.4,s-14];wp=np.linalg.lstsq(Xp[tr],z[tr],rcond=None)[0];ep=abs(Xp[he]@wp-z[he])
per=[]
for i in range(53):
 m=tr&(idx==i);h=he&(idx==i);assert m.sum()>=20 and h.sum()>=3
 per.append({'interval':i,'train':int(m.sum()),'held':int(h.sum()),'held_p90_m':float(np.quantile(abs(z[h]-X[h]@w),.9)),'train_median_residual_m':float(np.median(z[m]-X[m]@w))})
def height(i,s):return w[0]+i*w[1]+w[2]*(s-14.)
def xyz(sc,i):
 t,c=sc;return (*T.xy(t,c),height(i,t))
V=[];FF=[];K=[];rings=[]
def face(v,k):
 n=len(V);V.extend(v);FF.extend([[n,n+a,n+a+1]for a in range(1,len(v)-1)]);K.extend([k]*(len(v)-2))
for i in range(53):
 a=lines[i][2];b=lines[i+1][2];v=[xyz(a[0],i),xyz(a[1],i),xyz(b[1],i),xyz(b[0],i)];face(v,'tread')
 rings.append(Polygon([p[:2]for p in v]))
 if i>0:face([xyz(a[0],i-1),xyz(a[0],i),xyz(a[1],i),xyz(a[1],i-1)],'internal_riser')
# Exact edge lines also delimit low/high transition risers. Heights are
# inferred from one adjacent riser, cross-checked against independent
# municipal labels and source bare-earth landings; no extension beyond line.
for j,lo,hi in [(0,-1,0),(53,52,53)]:
 a=lines[j][2];face([xyz(a[0],lo),xyz(a[0],hi),xyz(a[1],hi),xyz(a[1],lo)],'boundary_riser')
poly=unary_union(rings);assert poly.geom_type=='Polygon' and poly.is_valid
G=json.load(gzip.open(D/'upper_survey_altitudes_cp21.json.gz','rt'));labels=[]
for q in G['records']:
 p=q['geo_point_2d'];ss,cc=T.station(to_xy(p['lon'],p['lat']))
 if not(7.8<=ss<=21 and 18.5<=cc<=40.2):continue
 # Use nearest interval (or inferred boundary riser at source label edge).
 # Labels at mapped nose can be either adjacent grade, report both.
 cr=np.array([np.interp(ss,x[2][:,0],x[2][:,1])for x in lines]);i=int((cc>cr).sum()-1);z0=q['altitude_en_metre']-33.88;pr=[height(i,ss)]
 if min(abs(cr-cc))<.12:
  j=int(np.argmin(abs(cr-cc)));pr=[height(j-1,ss),height(j,ss)]
 labels.append({'id':q['id'],'stc':[ss,cc],'source_z_m':z0,'adjacent_source_edge_inferred_z_m':pr,'nearest_abs_residual_m':float(min(abs(z0-a)for a in pr))})
assert len(labels)==6 and max(q['nearest_abs_residual_m']for q in labels)<.12
# Analytic intersection with actual CP48 residual raw camera rays.
v=np.array(V);f=np.array(FF);tri=v[f];v0=tri[:,0];e1=tri[:,1]-v0;e2=tri[:,2]-v0
RAYS=json.load(gzip.open(F/'low_gap_actual_identity_cp48.json.gz','rt'));inter=[]
for ca,rows in RAYS['cameras'].items():
 for r in rows['records']:
  a=r['actual_first'];old=a['depth_m']if a else 3000
  o=np.array(r['origin_m']);d=np.array(r['direction']);h=np.cross(np.broadcast_to(d,e2.shape),e2);det=(e1*h).sum(1);ok=abs(det)>1e-10
  inv=np.zeros(len(det));inv[ok]=1/det[ok];ss=o-v0;u=(ss*h).sum(1)*inv;q=np.cross(ss,e1);vv=(q*d).sum(1)*inv;dist=(q*e2).sum(1)*inv
  hit=ok&(u>=-1e-7)&(vv>=-1e-7)&(u+vv<=1+1e-7)&(dist>0)&(dist<old-.001)
  if hit.any():
   i=np.flatnonzero(hit)[np.argmin(dist[hit])];inter.append({'camera':ca,'label':r['label'],'pixel_xy':r['pixel_xy'],'control':r['control'],'prior_object':a['object']if a else 'miss','prior_depth_m':old,'candidate_depth_m':float(dist[i]),'candidate_kind':K[i],'candidate_hit':(o+dist[i]*d).tolist()})
np.savez_compressed(D/'upper_flank_stair_cp55.npz',vertices=v.astype(np.float32),faces=f.astype(np.int32),face_kind=np.array(K))
O={'source':'PVP exact 54 line edges ODbL official municipal Plan de Voirie, IGN LiDAR HD Open Licence 2.0 CP5 classified ground, source municipal elevations independent. OSM way79749380 mapped 9m generalized width; actual municipal nosing widths 11.6–11.77m, first shorter. Documentary source photos show real staircase.','lines':[{'id':x[0],'cross_at_s14':x[1],'endpoints_station_cross_m':x[2].tolist()}for x in lines],'spacing_range_m':[float(spacing.min()),float(spacing.max())],'treads':53,'risers':54,'tread_height_coef_interval_station':w.tolist(),'train_count':int(tr.sum()),'held_count':int(he.sum()),'held_abs_median_m':float(np.median(e)),'held_abs_p90_m':float(np.quantile(e,.9)),'smooth_ground_comparison_p90_m':float(np.quantile(ep,.9)),'per_tread':per,'municipal_label_checks':labels,'footprint_area_m2':poly.area,'footprint':{'outer':list(poly.exterior.coords)[:-1],'holes':[list(q.coords)[:-1]for q in poly.interiors]},'triangles':len(f),'analytical_prior_dark_ray_intersections':inter,'limits':'Mapped step nose geometry exact plan source; inferred nearly uniform 0.1196m risers from smoothed classified ground, independent source held p90 5.1cm. Smooth fit is more precise for smoothed source returns, not actual treads. No implied new route accessibility or invented ornaments/railings. Terrain clipping/actual clearance pending.'}
(F/'upper_flank_stair_fit_cp55.json').write_text(json.dumps(O,indent=2)+'\n')
print('area',poly.area,'tread',len(lines)-1,'held p90',np.quantile(e,.9),'labels',[(q['id'],round(q['nearest_abs_residual_m'],3))for q in labels]);print(collections.Counter((x['camera'],x['label'])for x in inter))
