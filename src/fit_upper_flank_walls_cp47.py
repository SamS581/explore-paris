"""Actual CP45 diagnostic + source-supported flanking terrace retaining faces.
No rendering. Full source-held geometric fitting, then ray/polygon intersection
against actual prior scene first hits. Model cap width only along paired mapped lines.
"""
import json,gzip,pathlib,numpy as np
from acquire_terrain import to_xy
import terrace_cp2 as T
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
L=np.load(D/'lidar_trocadero_crop_cp5_05m_open.npz');P=L['local_xyz_m'];cl=L['classification'];s,c=((P[:,:2]-T.A)@np.array([T.U,T.V]).T).T;z=P[:,2]
M={r['objectid']:r for r in json.load(gzip.open(D/'upper_survey_walls_cp21.json.gz','rt'))['records']}
def line(id):
 a=(np.array([to_xy(*q[:2])for q in M[id]['geo_shape']['geometry']['coordinates']])-T.A)@np.array([T.U,T.V]).T
 return a[np.argsort(a[:,1])]
J=json.load(open(F/'palace_void_actual_identity_cp45.json'));cam=np.array(J['camera']['position_m']);cs,cc=T.station(cam[:2]);o=np.array([cs,cc,cam[2]])
records=[];V=[];faces=[];kinds=[]
def face(v,kind):
 i=len(V);V.extend(v)
 faces.extend([[i,i+j,i+j+1]for j in range(1,len(v)-1)]);kinds.extend([kind]*(len(v)-2))
def xyz(st,cr,zz):return (*T.xy(st,cr),zz)
for side,front_id,rear_id,clip,guess in [('right',4292901,4651297,(19.5,39.32),8.04),('left',4705100,4705100,(-45.08,-25.08),8.31)]:
 fr,re=line(front_id),line(rear_id);lo,hi=fr[:,1];cent=(lo+hi)/2
 p=np.interp(c,fr[:,1],fr[:,0]);A=np.column_stack([np.ones(len(c)),c-cent,z-20]);H=(np.floor((c+60)/.5).astype(int)*13+np.floor(z/.5).astype(int)*19)%5==0
 m=(c>=lo)&(c<=hi)&(abs(s-p)<.6)&(z>13)&(z<24.6)&(cl==1)
 tr=np.flatnonzero(m&~H);he=np.flatnonzero(m&H);rng=np.random.default_rng(47);best=None
 for _ in range(1000):
  ix=rng.choice(tr,3,False);co=np.linalg.lstsq(A[ix],s[ix],rcond=None)[0]
  if abs(co[1])>.08 or abs(co[2])>.1:continue
  e=abs(A[tr]@co-s[tr]);n=(e<.13).sum()
  if best is None or n>best[0]:best=(n,co)
 _,co=best
 for _ in range(3):
  sel=abs(A[tr]@co-s[tr])<.13;co=np.linalg.lstsq(A[tr[sel]],s[tr[sel]],rcond=None)[0]
 e=abs(A[tr]@co-s[tr]);eh=abs(A[he]@co-s[he]);assert np.quantile(eh,.9)<.11
 low,high=clip;c0=(low+high)/2
 # Spatial XY holdout for adjacent ground and cap, with measured source
 # cap-height band isolated from underlying upper terrace and visitors.
 H2=(np.floor((c+60)/.5).astype(int)*13+np.floor(s/.5).astype(int)*19)%5==0
 fits={}
 for n,m in [('cap',(abs(s-guess)<.22)&(z>25.65)&(z<25.98)&(cl==1)),('lower',(s>9)&(s<14)&(cl==2)&(z<22))]:
  m=m&(c>=low)&(c<=high);X=np.column_stack([np.ones(len(c)),c-c0]);tr2=m&~H2;he2=m&H2;w=np.linalg.lstsq(X[tr2],z[tr2],rcond=None)[0]
  for _ in range(3):
   tt=tr2&(abs(X@w-z)<.12);w=np.linalg.lstsq(X[tt],z[tt],rcond=None)[0]
  h=abs(X[he2]@w-z[he2]);assert np.quantile(h,.9)<.09
  fits[n]={'coef':w.tolist(),'train':int(tr2.sum()),'held':int(he2.sum()),'held_median_m':float(np.median(h)),'held_p90_m':float(np.quantile(h,.9))}
 def top(k):return fits['cap']['coef'][0]+fits['cap']['coef'][1]*(k-c0)
 def bottom(k):return fits['lower']['coef'][0]+fits['lower']['coef'][1]*(k-c0)
 def st(k,h):return co[0]+co[1]*(k-cent)+co[2]*(h-20)
 def rear(k):return np.interp(k,re[:,1],re[:,0])
 # Confirm each full source bounded two-meter band is directly observed;
 # final short remainder joins final band with actual same-region support.
 sections=[]
 for a,b in zip(np.r_[low,np.arange(low+2,high-1.,2)],np.r_[np.arange(low+2,high-1.,2),high]):
  n1=(e<.13)&(c[tr]>=a)&(c[tr]<b);n2=(eh<.13)&(c[he]>=a)&(c[he]<b);assert n1.sum()>=3 and n2.sum()>=1 and np.ptp(z[tr[n1]])>1.5,(side,a,b,n1.sum(),n2.sum())
  sections.append({'cross':[float(a),float(b)],'train_in':int(n1.sum()),'held_in':int(n2.sum()),'vertical_direct_extent_m':float(np.ptp(z[tr[n1]]))})
 j=np.r_[low,np.arange(low+.5,high,.5),high]
 widths=[]
 for a,b in zip(j,j[1:]):
  za,zb=bottom(a)-.04,bottom(b)-.04;ta,tb=top(a),top(b)
  fa,fb=st(a,ta),st(b,tb);ra,rb=rear(a),rear(b);widths.extend([fa-ra,fb-rb])
  # Front plane below cap, back cap strip bounded by actual mapped rear;
  # no opaque whole stair volume and no inferred rear vertical wall.
  face([xyz(st(a,za),a,za),xyz(st(b,zb),b,zb),xyz(fb,b,tb),xyz(fa,a,ta)],side+'_front')
  face([xyz(fa,a,ta),xyz(fb,b,tb),xyz(rb,b,tb),xyz(ra,a,ta)],side+'_cap')
 assert min(widths)>.25 and max(widths)<.85
 # Exact candidate intersection before prior hit for the existing fixed raw rays.
 hits=[]
 for q in J['records']:
  a=q['actual_first']
  if not a:continue
  hit=np.array([*T.station(a['hit_m'][:2]),a['hit_m'][2]]);d=hit-o
  den=d[0]-co[1]*d[1]-co[2]*d[2]
  if abs(den)<1e-9:continue
  t=(co[0]+co[1]*(o[1]-cent)+co[2]*(o[2]-20)-o[0])/den
  if not 0<t<1-1e-5:continue
  st0,cr0,z0=o+t*d
  if low<=cr0<=high and bottom(cr0)-.04<=z0<=top(cr0):
   hits.append({'pixel_xy':q['pixel_xy'],'label':q['label'],'wall_stcz':[float(st0),float(cr0),float(z0)],'old_depth_m':a['depth_m'],'old_first_object':a['object'],'new_depth_m':float(a['depth_m']*t)})
 records.append({'side':side,'source_front_line':front_id,'source_rear_line':rear_id,'cross_extent_m':[low,high],'full_source_plane_center_cross_m':float(cent),'front_plane_s_coef_c_z':co.tolist(),'direct_train':len(tr),'direct_held':len(he),'direct_train_in':int((e<.13).sum()),'direct_held_in':int((eh<.13).sum()),'direct_held_p90_m':float(np.quantile(eh,.9)),'fit_center_cross_m':c0,'fits':fits,'direct_sections':sections,'cap_width_range_m':[float(min(widths)),float(max(widths))],'predicted_prior_ray_occlusion':hits,'predicted_dark_count':sum(x['label'].endswith('dark')for x in hits),'predicted_control_count':sum(x['label']=='central_control'for x in hits),'wall_height_range_m':[float(min(top(k)-bottom(k)for k in j)),float(max(top(k)-bottom(k)for k in j))]})
np.savez_compressed(D/'upper_flank_retaining_cp47.npz',vertices=np.array(V,np.float32),faces=np.array(faces,np.int32),face_kind=np.array(kinds))
Q={'source':'IGN LiDAR HD Open Licence 2.0 CP5 crop; municipal PVP ODbL mapped front/rear lines CP21; documentary CC BY photo confirms actual stone upper terrace retaining geometry.','held_split':'Direct face 0.5m cross/z blocks; cap and adjacent bare-earth 0.5m cross/station blocks. Same source acquisition, not absolute geographic accuracy.','sides':records,'triangles':len(faces),'limits':'Front face between observed cap and adjacent lower stair grade only. Right starts beyond existing CP6 central wall end c19.45m; left end c-25.08 before existing central. Rear planar cap bounded from plan line not separate measured rear vertical wall. Prior ray occlusion analytical from actual CP45 first intersections, not yet Blender scene validation. No stairs authorized or changed.'}
(F/'upper_flank_retaining_fit_cp47.json').write_text(json.dumps(Q,indent=2)+'\n');print([(x['side'],x['direct_held_p90_m'],x['wall_height_range_m'],x['predicted_dark_count'],x['predicted_control_count'])for x in records])
