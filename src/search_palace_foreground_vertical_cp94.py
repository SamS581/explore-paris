"""CP94 source-only vertical structure plausibility for CP92 terrain backfaces.
No scene mutation/render/network. Search exact same-flight class1/6 returns
ahead of actual rays and associate only existing municipal mapped wall lines.
A point tube/line match is not a wall mesh or a verified grade. Broad source
correction requires substantial two-view support, not isolated returns.
"""
import pathlib,json,gzip,hashlib,collections
import numpy as np
from scipy.spatial import cKDTree
from acquire_terrain import to_xy
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def gitblob(p):
 q=p.read_bytes();return hashlib.sha1(b'blob '+str(len(q)).encode()+b'\0'+q).hexdigest()
S={'lidar_trocadero_crop_cp5_05m_open.npz':'7450c88acf275f833fd6ea1873814d9d79e24b871b4b7b6d0fdc453207234f8f','lidar_fountain_crop_cp8_05m_open.npz':'4368df5bde198f46a0e46eca419dd13f67e2993e521b05484b0043a4f88a1959'}
raw=[];cc=[]
for name,h in S.items():
 assert sha(D/name)==h;z=np.load(D/name);p=z['local_xyz_m'];c=z['classification'];m=(c==1)|(c==6);raw.append(p[m].astype(float));cc.append(c[m])
dis,_=cKDTree(raw[0]).query(raw[1],distance_upper_bound=.002)
P=np.vstack([raw[0],raw[1][~np.isfinite(dis)]]);C=np.concatenate([cc[0],cc[1][~np.isfinite(dis)]])
N=(P*P).sum(1)
# Existing official municipal Plan de Voirie wall geometry, compact archives.
files={'survey_walls_cp16_60m.json.gz':'217fcc5ffac0d72547d1ab3402364a20b72a0808','upper_survey_walls_cp21.json.gz':'bd88974acc1190a168d884fcaeffa0de92422085','cluster_survey_walls_cp22.json.gz':'9f549ccb504d9105dc8194a5b64079fd3da5f6cf'}
line={};seen=set()
for name,h in files.items():
 assert gitblob(D/name)==h
 for r in json.load(gzip.open(D/name,'rt'))['records']:
  g=r.get('geo_shape',{}).get('geometry',{});coords=g.get('coordinates',[]);typ=g.get('type');seqs=[coords]if typ=='LineString'else coords if typ=='MultiLineString'else []
  for n,seq in enumerate(seqs):
   w=np.array([to_xy(*q[:2])for q in seq],float)
   for i,(a,b)in enumerate(zip(w,w[1:])):
    d=np.linalg.norm(b-a)
    if d<.4:continue
    key=tuple(np.round(np.array(sorted([a.tolist(),b.tolist()])).ravel(),3))
    if key in seen:continue
    seen.add(key);k=f"{r.get('objectid')}:{n}:{i}";line[k]={'objectid':r.get('objectid'),'archive':name,'segment':[a.tolist(),b.tolist()],'length_m':float(d)}
assert len(line)>100
keys=list(line);a=np.array([line[k]['segment'][0]for k in keys]);b=np.array([line[k]['segment'][1]for k in keys]);e=b-a;den=(e*e).sum(1)
def line_match(x):
 q=np.clip(((x-a)*e).sum(1)/den,0,1);d=np.linalg.norm(x-a-q[:,None]*e,axis=1);j=int(np.argmin(d))
 return (keys[j],float(d[j]))if d[j]<=.35 else (None,float(d[j]))
J=F/'palace_foreground_identity_cp92.json.gz';assert sha(J)=='6620ab33599a890e4ff739185da631ec82faf295468b895dfd7e1b780270912b'
rows=[]
for r in json.load(gzip.open(J))['rows']:
 old=r['actual_first'];target=r['label']=='dark' and old and old['object'].startswith('IGN terrain')and not old['front_facing']
 if not target and r['label']!='control':continue
 o=np.array(r['origin_m']);d=np.array(r['direction']);dist=old['distance_m']if old else 3000
 t=P@d-o@d;ds=N-2*P@o+o@o-t*t
 ix=np.flatnonzero((t>2)&(t<dist-.15)&(ds<.20**2));rec={'camera':r['camera'],'region':r['region'],'label':r['label'],'pixel_xy':r['pixel_xy'],'old':old,'tube':None}
 if len(ix)>=3:
  ii=ix[np.argsort(t[ix])];num=np.searchsorted(t[ii],t[ii]+.5,'right')-np.arange(len(ii));good=np.flatnonzero(num>=3)
  if len(good):
   j=good[0];sel=ii[j:j+num[j]];xyz=np.median(P[sel],axis=0);k,d0=line_match(xyz[:2])
   rec['tube']={'source_center_xyz_m':xyz.tolist(),'source_points_xyz_m':P[sel].tolist(),'source_classes':[int(c)for c in C[sel]],'depth_ahead_of_actual_m':float(dist-np.mean(t[sel])),'line_id':k,'line_residual_m':d0}
 rows.append(rec)
assert len(rows)==725
# Every identified line must be corroborated by a source vertical band
# adjacent to the actual tube height. No nearest-line-only association.
hits=collections.defaultdict(list)
for r in rows:
 if r['tube']and r['tube']['line_id']:hits[r['tube']['line_id']].append(r)
records=[]
for k,rr in hits.items():
 if not any(r['label']=='dark'for r in rr):continue
 q=line[k];p0,p1=np.array(q['segment']);d=(p1-p0)/q['length_m'];x=P[:,:2]-p0;t=x@d;perp=abs(x[:,0]*d[1]-x[:,1]*d[0]);z0=np.median([r['tube']['source_center_xyz_m'][2]for r in rr if r['label']=='dark'])
 m=(t>=0)&(t<=q['length_m'])&(perp<=.18)&(abs(P[:,2]-z0)<=2.)
 X=P[m];zspan=float(np.ptp(X[:,2]))if len(X)>0 else 0
 zband=np.unique(np.floor(X[:,2]/.25).astype(int))if len(X)else []
 a=[r for r in rr if r['label']=='dark'];b=[r for r in rr if r['label']=='control'];views=collections.Counter(r['camera']for r in a)
 # A source-only relevance gate; actual scene support/held planes,
 # independent upper/lower labels and basin/path checks would still be needed.
 ok=len(a)>=12 and all(views[v]>=4 for v in ('fixed','translated'))and len(b)<=4 and len(X)>=20 and zspan>=.7 and len(zband)>=4
 records.append({**q,'line_id':k,'dark':len(a),'controls':len(b),'dark_views':dict(views),'adjacent_vertical_source_returns':len(X),'source_vertical_span_m':zspan,'source_quarter_metre_vertical_bands':len(zband),'coherent_line_relevance_gate':bool(ok)})
summary={'source_CP92_sha':sha(J),'source_raw_shas':S,'wall_archive_git_blobs':files,'class1_6_dedup_removed':int(np.isfinite(dis).sum()),'mapped_line_segment_count':len(line),'tube_dark':sum(r['label']=='dark'and r['tube']is not None for r in rows),'tube_control':sum(r['label']=='control'and r['tube']is not None for r in rows),'mapped_tubes_dark':sum(r['label']=='dark'and r['tube']is not None and r['tube']['line_id']is not None for r in rows),'mapped_tubes_control':sum(r['label']=='control'and r['tube']is not None and r['tube']['line_id']is not None for r in rows),'source_lines_with_dark':records,'source_line_relevant_count':sum(q['coherent_line_relevance_gate']for q in records),'rows':rows,'limits':'Source-only class1/6 camera proximity, no inferred vertical mesh. These classes can include unclassified vegetation, people or temporary items. Municipal wall line match and vertical bands are necessary but not sufficient; no full wall/ground/basin or grade claim; any future candidate requires independent source shape, actual visibility and physical controls.'}
with gzip.open(F/'palace_foreground_vertical_source_cp94.json.gz','wt')as f:json.dump(summary,f,separators=(',',':'))
print({k:v for k,v in summary.items()if k not in ('rows','source_lines_with_dark')},flush=True)
print('line details',records,flush=True)
