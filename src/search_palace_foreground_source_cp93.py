"""CP93 source-only search for actual nearer up-facing terrain.
Uses exact 2023-03-03 classified IGN class2 source CP5/CP8 (same flight),
same-flight held 1.5m blocks, existing mapped basins as exclusions,
municipal altitude labels for independent diagnostic context only.
No Blender/network; no new geometry placement or source claim.
"""
import pathlib,json,gzip,hashlib,collections,math
import numpy as np
from scipy.spatial import cKDTree,Delaunay
from acquire_terrain import to_xy
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def gitblob(p):
 q=p.read_bytes();return hashlib.sha1(b'blob '+str(len(q)).encode()+b'\0'+q).hexdigest()
src={'lidar_trocadero_crop_cp5_05m_open.npz':'7450c88acf275f833fd6ea1873814d9d79e24b871b4b7b6d0fdc453207234f8f','lidar_fountain_crop_cp8_05m_open.npz':'4368df5bde198f46a0e46eca419dd13f67e2993e521b05484b0043a4f88a1959'}
raw=[]
for p,h in src.items():
 assert sha(D/p)==h
 a=np.load(D/p);raw.append(a['local_xyz_m'][a['classification']==2].astype(np.float64))
assert [len(q)for q in raw]==[130359,112630]
# Actual same-flight overlap must not count twice. Existing 2mm rule.
dist,_=cKDTree(raw[0]).query(raw[1],distance_upper_bound=.002)
allp=np.vstack([raw[0],raw[1][~np.isfinite(dist)]])
A=np.array([-423.273,415.303]);B=np.array([[.713898831883992,-.7002488542187496],[.7002488542187496,.713898831883992]])
def sc(p):return (np.asarray(p)[...,:2]-A)@B.T
s,c=sc(allp).T
stage=(s>=97)&(s<=183.7)&(c>=-18.7)&(c<=13.95)&(allp[:,2]>=6)&(allp[:,2]<=7.1)
p=allp[~stage];q=sc(p)
cells=np.floor(q/.5).astype(int);cell,inv=np.unique(cells,axis=0,return_inverse=True);idx=np.argsort(inv,kind='stable');counts=np.bincount(inv);end=np.cumsum(counts);start=np.r_[0,end[:-1]]
V=[];K=[];N=[]
for k,a,b in zip(cell,start,end):
 if b-a<3:continue
 x=p[idx[a:b]];z=np.quantile(x[:,2],[.1,.9])
 if z[1]-z[0]>.24:continue
 V.append(np.median(x,axis=0));K.append(k);N.append(b-a)
V=np.array(V);K=np.array(K);N=np.array(N);assert len(V)>10000
# Source mapped basin footprint exclusion, not a precise water level.
MP=D/'terrace_osm_odbl.json';assert gitblob(MP)=='5c996531a0620958976ed17a94554ccbef624d0c'
G=json.load(open(MP));rings=[np.array(q['points_m'])[:,:2]for q in G['basins'] if len(q['points_m'])>=3]
def outside_basin(x):
 # Conservative .30m mapped edge buffer plus literal polygon containment,
 # applied to vertices, midpoints and centroid of each short source triangle.
 b=np.zeros(len(x),bool)
 for ring in rings:
  inside=np.zeros(len(x),bool);near=np.zeros(len(x),bool)
  for a,z in zip(ring,np.roll(ring,-1,axis=0)):
   e=z-a;den=float(e@e)
   if den<1e-12:continue
   between=(a[1]>x[:,1])!=(z[1]>x[:,1])
   if abs(e[1])>1e-12:inside^=between&(x[:,0]<a[0]+(x[:,1]-a[1])*e[0]/e[1])
   t=np.clip((x-a)@e/den,0,1);near|=np.sum((x-a-t[:,None]*e)**2,axis=1)<.30**2
  b|=inside|near
 return ~b
def triangles(v,maxedge):
 tri=Delaunay(v[:,:2]);f=tri.simplices;vv=v[f];edge=np.linalg.norm(vv[:,:,:2]-np.roll(vv[:,:,:2],1,axis=1),axis=2);dz=abs(vv[:,:,2]-np.roll(vv[:,:,2],1,axis=1))
 good=(edge.max(1)<maxedge)&(np.max(dz/np.maximum(edge,1e-6),axis=1)<.72)
 j=np.flatnonzero(good);w=vv[j,:,:2];keep=np.ones(len(j),bool)
 for xyz in [w[:,0],w[:,1],w[:,2],(w[:,0]+w[:,1])/2,(w[:,1]+w[:,2])/2,(w[:,2]+w[:,0])/2,w.mean(1)]:keep&=outside_basin(xyz)
 good[j]=keep
 return tri,good
# Same-flight grouped holdout only, report support fraction and error;
# not independent survey or source accuracy. No threshold tuned to pixels.
block=np.floor_divide(K,3);held=(block[:,0]*37+block[:,1]*17)%5==0
tr=V[~held];he=V[held];tri,good=triangles(tr,2.25)
si=tri.find_simplex(he[:,:2]);ok=(si>=0);j=np.flatnonzero(ok);ok[j]=good[si[j]]
ids=np.flatnonzero(ok);s0=si[ids];M=tri.transform[s0,:2];b=np.einsum('nij,nj->ni',M,he[ids,:2]-tri.transform[s0,2]);b=np.c_[b,1-b.sum(1)];pred=(tr[tri.simplices[s0],2]*b).sum(1);e=pred-he[ids,2]
hv={'held_cells':int(held.sum()),'qualified_held_cells':len(ids),'median_abs_m':float(np.median(abs(e))),'p90_abs_m':float(np.quantile(abs(e),.9)),'max_abs_m':float(np.max(abs(e)))}
tri,good=triangles(V,1.3);f=tri.simplices[good];q=V[f]
norm=np.cross(q[:,1]-q[:,0],q[:,2]-q[:,0]);flip=norm[:,2]<0;f[flip]=f[flip][:,[0,2,1]];q=V[f]
n=np.cross(q[:,1]-q[:,0],q[:,2]-q[:,0]);n/=np.maximum(np.linalg.norm(n,axis=1)[:,None],1e-12)
assert np.all(n[:,2]>0)
v0=q[:,0];e1=q[:,1]-v0;e2=q[:,2]-v0
# Independent municipal labels are diagnostics only, never assign nearest
# label to a slope or wall by XY alone. Keep all local possible grades.
labels=[]
for name,bh in [('upper_survey_altitudes_cp21.json.gz','801ec50ca49367db3430951cc5a1ac65f8a97f48'),('survey_altitudes_cp16_60m.json.gz','29c394b2f5293d561f40ce1fcbd6cccd713b3fc1')]:
 assert gitblob(D/name)==bh
 for r in json.load(gzip.open(D/name,'rt'))['records']:
  a=r.get('geo_point_2d');z=r.get('altitude_en_metre')
  if not a or z is None:continue
  try:xy=to_xy(a['lon'],a['lat']);zz=float(z)-33.88
  except (ValueError,TypeError,KeyError):continue
  labels.append({'archive':name,'id':r.get('id'),'xyz_m':[*xy,zz]})
L=np.array([a['xyz_m']for a in labels]);assert len(L)>0
p=F/'palace_foreground_identity_cp92.json.gz';assert sha(p)=='6620ab33599a890e4ff739185da631ec82faf295468b895dfd7e1b780270912b'
J=json.load(gzip.open(p));rows=[]
for r in J['rows']:
 old=r['actual_first']
 target=r['label']=='dark' and old and old['object'].startswith('IGN terrain') and not old['front_facing']
 if not target and r['label']!='control':continue
 o=np.array(r['origin_m']);d=np.array(r['direction']);dist0=old['distance_m'] if old else 3000
 # Exact intersection against every conservatively retained triangle.
 h=np.cross(np.broadcast_to(d,e2.shape),e2);det=(e1*h).sum(1);ok=abs(det)>1e-10;iv=np.zeros(len(det));iv[ok]=1/det[ok];sx=o-v0;u=(sx*h).sum(1)*iv;qq=np.cross(sx,e1);vv=(qq*d).sum(1)*iv;t=(qq*e2).sum(1)*iv
 hit=ok&(u>=-1e-7)&(vv>=-1e-7)&(u+vv<=1+1e-7)&(t>0)&(t<dist0-.08)&((n@d)<-.01)
 rec={'camera':r['camera'],'region':r['region'],'label':r['label'],'pixel_xy':r['pixel_xy'],'source_target_old_backface':bool(target),'old':old,'candidate':None}
 if hit.any():
  j=np.flatnonzero(hit)[np.argmin(t[hit])];xyz=o+t[j]*d;dd=np.linalg.norm(L[:,:2]-xyz[:2],axis=1);ii=np.flatnonzero(dd<3.0)
  # Existing class2 cell source support and exact raw source triangle; no
  # inferred grade beyond detected triangle and no mesh exported.
  rec['candidate']={'xyz_m':xyz.tolist(),'distance_m':float(t[j]),'old_minus_new_depth_m':float(dist0-t[j]),'normal':n[j].tolist(),'scene_triangle_xyz_m':q[j].tolist(),'source_cell_indices':K[f[j]].tolist(),'source_cell_return_counts':N[f[j]].tolist(),'municipal_labels_within3m':[dict(labels[k],xy_dist_m=float(dd[k]))for k in ii]}
 rows.append(rec)
assert len(rows)==725 and sum(r['source_target_old_backface']for r in rows)==224
a=[r for r in rows if r['candidate']and r['source_target_old_backface']];b=[r for r in rows if r['candidate']and r['label']=='control'];counts=collections.Counter((r['camera'],r['region'])for r in a)
# Predeclared relevance only, not physical qualification or repair.
relevance=len(a)>=30 and all(sum(r['camera']==c for r in a)>=10 for c in ('fixed','translated'))and len(b)<=10
O={'source_CP92_sha':sha(p),'source_raw_shas':src,'source_same_flight_removed_duplicate_returns':int(np.isfinite(dist).sum()),'source_stage_removed_returns':int(stage.sum()),'source_qualified_cell_count':len(V),'source_conservative_triangles':len(f),'source_same_flight_block_holdout':hv,'tested_dark_backface':224,'tested_bright_control':501,'nearer_source_front_hits':len(a),'bright_control_nearer_source_hits':len(b),'source_relevance_counts':{str(k):v for k,v in counts.items()},'predeclared_relevance_gate':bool(relevance),'rows':rows,'limits':'Diagnostic same-flight source TIN rays only, no repair selected or new walkability. Municipal labels are nearest-context, may refer to distinct wall/step grades; mapped basin exclusion and slope/density do not by themselves establish structural ground continuity. Any future localized geometry requires actual boundary, source holdout local and independent plan/grade support; no extrapolation or normal flips.'}
with gzip.open(F/'palace_foreground_source_search_cp93.json.gz','wt')as f0:json.dump(O,f0,separators=(',',':'))
print('CP93 held',hv,'source cells',len(V),'triangles',len(f),flush=True)
print('CP93 candidate dark',len(a),'control',len(b),'region',counts,'relevance',relevance,flush=True)
