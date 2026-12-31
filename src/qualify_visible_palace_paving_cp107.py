"""CP107 nominal-map approximate permanent geometric paving, no registration fit.
CP105/106 exact registration rejected; this is a separate source-relative
geometric study, not exact surveyed motif positioning. No native or scene edits."""
import pathlib,json,gzip,hashlib
import numpy as np
from scipy.ndimage import map_coordinates
from scipy.signal import find_peaks
from PIL import Image
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof';REF=R/'references'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def gitblob(p):
 q=p.read_bytes();return hashlib.sha1(b'blob '+str(len(q)).encode()+b'\0'+q).hexdigest()
refs={'2016-2020':'f497a32edb32caae480658eaa2db3dba022e7bdf85f7c036be79f5f0ba5c3b28','2021-2023':'a4015081f2e11220c0d96c57058e4a481f481f2003060a6decaeb595a72fa52f'}
ims={}
for epoch,h in refs.items():
 p=REF/f'visible_palace_ground_context_ortho_{epoch}_cp106.jpg';assert sha(p)==h
 a=np.asarray(Image.open(p).convert('RGB'),float)/255.;assert a.shape==(700,825,3)
 ims[epoch]=a@np.array([.2126,.7152,.0722])
# Fixed coarse visual centers established before fitting, exclude fifth motif
# obscured by 2021–23 construction. Same source map pixel frame, no shifts.
centers=[(358,413),(418,352),(475,293),(587,177)]
r=np.arange(1,22.01,.5);t=np.linspace(-.82,.82,19)
# Median perimeter intensity on four sides; use fixed angular/radial grid.
# Opposed side consistency rejects transient people/shadow stripes.
def profiles(im,c,angle):
 th=np.deg2rad(angle);rot=np.array([[np.cos(th),-np.sin(th)],[np.sin(th),np.cos(th)]])
 q=np.stack([np.tile(r[:,None],(1,len(t))),r[:,None]*t],axis=2);s=np.stack([q,q[:,:,[1,0]]*[-1,1],-q,q[:,:,[1,0]]*[1,-1]],axis=0)
 v=s@rot.T+np.array(c);z=map_coordinates(im,[v[...,1],v[...,0]],order=1,mode='nearest')
 return np.median(z,axis=2)
def fit(im,c0):
 best=None
 for dx in range(-3,4):
  for dy in range(-3,4):
   for a in range(42,49):
    c=(c0[0]+dx,c0[1]+dy);side=profiles(im,c,a);med=np.median(side,axis=0)
    # Genuine repeated band edges should show concordant radial gradient
    # across all four sides, not merely a high contrast single shadow.
    g=np.diff(side,axis=1);gm=np.median(g,axis=0)
    coh=np.mean(np.sign(g)==np.sign(gm[None,:]),axis=0)
    valid=(r[:-1]>=3)&(r[:-1]<=20)
    score=np.sort((abs(gm)*coh)[valid])[-10:].sum()
    if best is None or score>best[0]:best=(float(score),c,a,side,med)
 score,c,a,side,p=best;g=np.diff(p);rad=r[:-1]+.25
 peaks,_=find_peaks(abs(g),distance=3,prominence=.008)
 peaks=[i for i in peaks if 3<=rad[i]<=20]
 # Require at least four visible edges; retain strongest six independent
 # gradient transitions, ordered inward to outward, no matching optimization.
 peaks=sorted(sorted(peaks,key=lambda i:abs(g[i]),reverse=True)[:6])
 return {'center_px':list(c),'center_world_m':[-520+c[0]*.2,495-c[1]*.2],'angle_deg_image':a,'score':score,'profile_radius_px':r.tolist(),'profile_median_luminance':p.tolist(),'four_side_profiles':side.tolist(),'strongest_edge_radii_px':[float(rad[i])for i in peaks],'edge_signed_contrast':[float(g[i])for i in peaks],'edge_count':len(peaks)}
results=[]
for c in centers:
 fits={e:fit(im,c)for e,im in ims.items()};a,b=fits.values();dc=np.linalg.norm(np.array(a['center_px'])-b['center_px'])*.2
 ra=np.array(a['strongest_edge_radii_px']);rb=np.array(b['strongest_edge_radii_px'])
 # Same number/order not a posteriori pairing; compare corresponding edges.
 rs=float(np.max(abs(ra-rb))*.2) if len(ra)==len(rb) and len(ra)>=4 else None
 angle=abs(a['angle_deg_image']-b['angle_deg_image'])
 sign=len(ra)==len(rb) and len(ra)>=4 and all(np.sign(a['edge_signed_contrast'])==np.sign(b['edge_signed_contrast']))
 gate=dc<=1 and rs is not None and rs<=1 and angle<=5 and sign
 results.append({'coarse_center':c,'epochs':fits,'center_difference_m':float(dc),'max_corresponding_radial_edge_difference_m':rs,'angle_difference_degrees':angle,'edge_sign_agreement':bool(sign),'nominal_cross_epoch_gate':bool(gate)})
# Strict source polygon and exact native foreground view area. Source bounding
# quadrilateral is the mapped open apron section between the two epochs'
# clearly persistent large motif group; exclude southern event-covered half.
# Broad surface relevance and actual motif band hits are separate.
# Bounds here frozen from independently reviewed open region of source, not fit.
poly=np.array([[300,365],[510,155],[643,288],[432,499]],float)
# Actual empty apron common area must also be inside exact official/OSM polygon.
m=D/'terrace_osm_odbl.json';assert gitblob(m)=='5c996531a0620958976ed17a94554ccbef624d0c'
P=np.array(next(r['points_m']for r in json.load(open(m))['paving_areas']if r['source']=='way/79749382'))
def inside(poly,X,margin=0):
 b=np.zeros(len(X),bool);d=np.full(len(X),np.inf)
 for a,z in zip(poly,np.roll(poly,-1,axis=0)):
  e=z-a;den=e@e
  if den<1e-12:continue
  if e[1]!=0:b^=((a[1]>X[:,1])!=(z[1]>X[:,1]))&(X[:,0]<a[0]+(X[:,1]-a[1])*e[0]/e[1])
  f=np.clip((X-a)@e/den,0,1);d=np.minimum(d,np.linalg.norm(X-a-f[:,None]*e,axis=1))
 return b&(d>=margin)
f=F/'west_pavilion_native_identity_cp102.json.gz';assert sha(f)=='a4086ac6e780db7dc442d01157cc05207d6e33491f0bd71ff4c040b8a44a4c06'
J=json.load(gzip.open(f,'rt'));rows=[r0 for r0 in J['actual_screen_rows']if r0['region']=='ground'and r0['actual']and r0['actual']['object'].startswith('IGN terrain')]
assert len(rows)==899
X=np.array([q['actual']['xyz_m'][:2]for q in rows]);pix=(X-[-520,495])*[5,-5]
qualified=inside(P,X,1.)&inside(poly,pix,3.)&np.array([q['actual']['material']=='Stone paving approximation'for q in rows])
motif=np.zeros(len(X),bool)
for q in results:
 if not q['nominal_cross_epoch_gate']:continue
 a,b=q['epochs'].values();c=(np.array(a['center_px'])+b['center_px'])/2;angle=np.deg2rad((a['angle_deg_image']+b['angle_deg_image'])/2)
 rot=np.array([[np.cos(angle),-np.sin(angle)],[np.sin(angle),np.cos(angle)]])
 radial=np.max(abs((pix-c)@rot),axis=1);rr=(np.array(a['strongest_edge_radii_px'])+b['strongest_edge_radii_px'])/2
 motif|=radial<=max(rr)
counts={}
for e,n in [('fixed',461),('translated',438)]:
 s=np.array([q['camera']==e for q in rows]);assert s.sum()==n
 counts[e]={'actual_upper_open_stone_hits':int((s&qualified).sum()),'actual_motif_extent_hits':int((s&qualified&motif).sum()),'total_ground_hits':n}
gate=sum(q['nominal_cross_epoch_gate']for q in results)>=2 and all(q['actual_upper_open_stone_hits']>=200 for q in counts.values())
out={'CP105_CP106_registration_failed':True,'nominal_mapping_only_no_registration_transform':True,'source_refs':refs,'source_mapped_parvis_blob':gitblob(m),'source_independent_nominal_motif_fits':results,'conservative_common_open_apron_polygon_pixels':poly.tolist(),'actual_view_counts':counts,'predeclared_nominal_pattern_source_gate':bool(gate),'limits':'Simple geometric stone bands modeled approximately from nominal IGN map coordinates; not geodetically registered or surveyed layout, no copied imagery or ornamental artwork. Source contrasts are lighting-conditioned, not measured reflectance. Native roof/event excluded; no geometry edits, material or rendering selected.'}
(F/'visible_palace_paving_nominal_source_cp107.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({k:v for k,v in out.items()if k!='source_independent_nominal_motif_fits'},indent=2))
for q in results:print(q['coarse_center'],q['center_difference_m'],q['max_corresponding_radial_edge_difference_m'],q['edge_sign_agreement'],q['nominal_cross_epoch_gate'])
