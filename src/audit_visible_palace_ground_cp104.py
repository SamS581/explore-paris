"""CP104 whole visible grounded promenade residual audit; no mesh edits.
Distinct objective from CP93 dark-hole rejection. Frozen all899 actual CP102
front-facing terrain rays, same-flight class2 CP5/8 and frozen 1.5m blocks.
Only source comparison; no native calls or new downloads."""
import pathlib,json,gzip,hashlib,collections
import numpy as np
from scipy.spatial import cKDTree,Delaunay
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
src={'lidar_trocadero_crop_cp5_05m_open.npz':'7450c88acf275f833fd6ea1873814d9d79e24b871b4b7b6d0fdc453207234f8f','lidar_fountain_crop_cp8_05m_open.npz':'4368df5bde198f46a0e46eca419dd13f67e2993e521b05484b0043a4f88a1959'}
raw=[]
for p,h in src.items():
 assert sha(D/p)==h
 a=np.load(D/p);raw.append(a['local_xyz_m'][a['classification']==2].astype(float))
assert [len(q) for q in raw]==[130359,112630]
dist,_=cKDTree(raw[0]).query(raw[1],distance_upper_bound=.002)
a=np.vstack([raw[0],raw[1][~np.isfinite(dist)]])
# Freeze actual broad ground extent +/- 3m support halo, not selected by residual.
p=a[(a[:,0]>=-492)&(a[:,0]<=-425)&(a[:,1]>=386)&(a[:,1]<=432)]
# Retain original CP93 rotated same-flight block definition, no new holdout.
A=np.array([-423.273,415.303]);B=np.array([[.713898831883992,-.7002488542187496],[.7002488542187496,.713898831883992]])
K=np.floor((p[:,:2]-A)@B.T/.5).astype(int)
cell,inv=np.unique(K,axis=0,return_inverse=True);idx=np.argsort(inv,kind='stable');n=np.bincount(inv);end=np.cumsum(n);start=np.r_[0,end[:-1]]
V=[];keys=[];N=[]
for k,b,e in zip(cell,start,end):
 if e-b<3:continue
 x=p[idx[b:e]];z=np.quantile(x[:,2],[.1,.9])
 if z[1]-z[0]>.24:continue
 V.append(np.median(x,axis=0));keys.append(k);N.append(e-b)
V=np.array(V);keys=np.array(keys);N=np.array(N)
assert len(V)>300
block=keys//3;held=(block[:,0]*37+block[:,1]*17)%5==0
def surface(v,max_edge):
 t=Delaunay(v[:,:2]);f=t.simplices;q=v[f];edge=np.linalg.norm(q[:,:,:2]-np.roll(q[:,:,:2],1,axis=1),axis=2);dz=abs(q[:,:,2]-np.roll(q[:,:,2],1,axis=1))
 good=(edge.max(1)<max_edge)&(np.max(dz/np.maximum(edge,1e-6),axis=1)<.72)
 # Do not extrapolate beyond actual vertices or above unsupported steps.
 def sample(x):
  s=t.find_simplex(x);ok=s>=0;ii=np.flatnonzero(ok);ok[ii]=good[s[ii]];ii=np.flatnonzero(ok);z=np.full(len(x),np.nan)
  mm=t.transform[s[ii],:2];b=np.einsum('nij,nj->ni',mm,x[ii]-t.transform[s[ii],2]);b=np.c_[b,1-b.sum(1)];z[ii]=(v[f[s[ii]],2]*b).sum(1)
  return z,s,ok
 return sample
tr=V[~held];he=V[held];pred,_,ok=surface(tr,2.25)(he[:,:2]);err=pred[ok]-he[ok,2]
H={'total':len(he),'qualified':int(ok.sum()),'fraction':float(ok.mean()),'p90_m':float(np.quantile(abs(err),.9)),'median_abs_m':float(np.median(abs(err)))}
# Exact native ground ray hits only. Never infer geometry from their materials.
f=F/'west_pavilion_native_identity_cp102.json.gz';assert sha(f)=='a4086ac6e780db7dc442d01157cc05207d6e33491f0bd71ff4c040b8a44a4c06'
J=json.load(gzip.open(f,'rt'));rows=[r for r in J['actual_screen_rows'] if r['region']=='ground' and r['actual'] and r['actual']['object'].startswith('IGN terrain')]
assert len(rows)==899 and all(np.dot(r['actual']['normal'],r['direction'])<0 for r in rows)
xyz=np.array([r['actual']['xyz_m'] for r in rows]);z,_,mask=surface(V,1.3)(xyz[:,:2]);delta=z-xyz[:,2]
# Local source support is conservative; whole source hit groups are never
# labeled a candidate simply because individual deltas cross a threshold.
groups={};qual=[]
for camera,count in [('fixed',461),('translated',438)]:
 m=np.array([r['camera']==camera for r in rows]);assert m.sum()==count
 j=m&mask;e=delta[j];major=(np.abs(delta)>.12)&j
 # Dominant sign of sufficiently large discrepancy per view and >=30%
 # *all frozen* hits, not fraction among only supported subset.
 pos=int((major&(delta>0)).sum());neg=int((major&(delta<0)).sum())
 sign=1 if pos>=neg else -1
 groups[camera]={'tested':count,'qualified':int(j.sum()),'qualified_fraction':float(j.sum()/count),'source_median_signed_m':float(np.median(e)) if len(e) else None,'source_p90_abs_m':float(np.quantile(abs(e),.9)) if len(e) else None,'large_positive':pos,'large_negative':neg,'dominant_sign':sign,'dominant_fraction_all':max(pos,neg)/count}
 qual.append(j&major&(delta*sign>0))
# Require connected adjacent 2m cells of actual support; not isolated points.
sel=qual[0]|qual[1];cells=set(map(tuple,np.floor(xyz[sel,:2]/2).astype(int)));components=[]
while cells:
 stack=[cells.pop()];seen=set(stack)
 while stack:
  a0,b0=stack.pop()
  for k in [(a0+1,b0),(a0-1,b0),(a0,b0+1),(a0,b0-1)]:
   if k in cells:cells.remove(k);seen.add(k);stack.append(k)
 components.append(seen)
largest=max(components,key=len,default=set());per={}
for cam in ('fixed','translated'):
 per[cam]=sum(bool(sel[i] and r['camera']==cam and tuple(np.floor(xyz[i,:2]/2).astype(int))in largest)for i,r in enumerate(rows))
gate=H['fraction']>=.80 and H['p90_m']<=.10 and all(g['qualified_fraction']>=.65 and g['dominant_fraction_all']>=.30 for g in groups.values()) and len({g['dominant_sign']for g in groups.values()})==1 and len(largest)>=8 and min(per.values())>=100
out={'source_raw_sha256':src,'native_CP102_sha256':sha(f),'source_extent_local_m':[-492,-425,386,432],'source_local_ground_returns':len(p),'source_cells':len(V),'same_flight_holdout':H,'views':groups,'largest_connected_2m_cell_count':len(largest),'largest_component_hits':per,'predeclared_broad_residual_gate':bool(gate),'rows':[{'camera':r['camera'],'pixel_xy':r['pixel_xy'],'native_face':r['actual']['face'],'native_xyz_m':r['actual']['xyz_m'],'source_grade_m':float(z[i]) if mask[i] else None,'source_minus_native_m':float(delta[i]) if mask[i] else None}for i,r in enumerate(rows)],'limits':'Source train/holdout is same-flight, not independent survey. This diagnostic tests broad front-facing terrain only, no ground assertion for unsupported points, no new geometry/route or materials. Any physical candidate needs municipal grade and exact affected parent/incident faces, source seam, prior route and support controls.'}
with gzip.open(F/'visible_palace_ground_residual_cp104.json.gz','wt')as g:json.dump(out,g,separators=(',',':'))
print(json.dumps({k:v for k,v in out.items() if k!='rows'},indent=2),flush=True)
