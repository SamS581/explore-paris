"""CP97 source-bounded left cornice broad sloping ledge and original fascia.
Separate source width held gate before any mesh. Last sector width predicted
from prior training knot; no fitting to whole-end-sector held. Height fit
CP97 already qualified. Two documentary photo approximate thicknesses,
lower section explicitly inferred, no ornament or mirror.
"""
import pathlib,json,gzip,hashlib,numpy as np
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
p=D/'lidar_left_palace_facade_cp96_native_open.npz';assert sha(p)=='c93f93ff33854cd4ec4e3f889d638d4433ed6a9cad3441d452c5b8b6ea5b8d7a'
q=F/'left_palace_cornice_whole_sector_cp97.json';assert sha(q)=='c5f459c79b48088bb4102e591e9052efcdc2a5923c312012f7a50d1e275090e2'
J=json.load(open(q));assert J['predeclared_distinct_gate_pass'] and J['train']==106
j=D/'left_palace_mns_tier_fit_cp91.json';assert sha(j)=='1925a80e59b14163f6148675850759c0d86b34fc4134f58793c28383ce876b68'
g=D/'palace_glazing_fit_cp42.json';assert sha(g)=='4c0e7deac388252536d440fabaa67402a71c4e6ca646d824e41d5577a93f5c7f'
left=next(x for x in json.load(open(g))['facades']if x['side']=='left')
Q=np.load(p);v=Q['local_xyz_m'];cl=Q['classification'];z=v[:,2]
A=np.array([-423.273,415.303]);B=np.array([[.713898831883992,-.7002488542187496],[.7002488542187496,.713898831883992]])
s,c=((v[:,:2]-A)@B.T).T;ring=np.array(json.load(open(j))['source_polygon_world_xy_m']);front=(ring[44:62]-A)@B.T;lo,hi=front[0,1],front[-1,1];dr=s-np.interp(c,front[:,1],front[:,0])
m=(c>=lo)&(c<=hi)&(z>=48.65)&(z<=49.35)&np.isin(cl,[1,6])&(dr>=0)&(dr<=2.5);H=(np.floor((c+60)/.5).astype(int)*13+np.floor(dr/.5).astype(int)*19)%5==0;end=m&(c>=lo+14);train=m&~H&~end;held0=m&H;held1=end
assert train.sum()==106 and held0.sum()==21 and held1.sum()==14
knots=[];width=[];sectors=[]
# Freeze conservative 95th percentile training outward extent +3cm closure
# margin, no entire source profile from sparse returns. Last sector is
# extrapolated only to the last source-supported span and separately held.
for i,a in enumerate(np.arange(lo,hi,2)):
 b=min(a+2,hi);ss=(c>=a)&(c<b);tr=train&ss
 w=float(np.quantile(dr[tr],.95)+.03)if i<7 else width[-1]
 knots.append(float((a+b)/2));width.append(w)
 sectors.append({'sector':i,'cross':[float(a),float(b)],'train':int(tr.sum()),'width_m':w,'whole_end_prediction':i==7})
assert min(width)>1.0 and max(width)<2.5
pred=np.interp(c,knots,width)
def cover(mask):return float(np.mean(dr[mask]<=pred[mask]+.10))
# Same prior conservative width comparison tolerance, not a surveyed edge.
coverage={'combined_held_with_10cm':cover(held0|held1),'original_held_with_10cm':cover(held0),'whole_end_held_with_10cm':cover(held1),'actual_exact_inside_count':int(((held0|held1)&(dr<=pred-1e-5)).sum())}
ok=coverage['combined_held_with_10cm']>=.90 and coverage['original_held_with_10cm']>=.90 and coverage['whole_end_held_with_10cm']>=.80 and coverage['actual_exact_inside_count']>=28
O={'source_height_crossvalidation_sha':sha(q),'native_source_sha':sha(p),'width_knots_cross_m':knots,'width_knots_m':width,'width_sectors':sectors,'predeclared_width_gate':bool(ok),'coverage':coverage,'limits':'Width is bounded training point extent, not exact outer edge. Last sector width predicted from last training knot; observed original same-flight held and whole-end returns never fit to width. If gate fails no geometry.'}
(F/'left_palace_cornice_width_gate_cp97.json').write_text(json.dumps(O,indent=2)+'\n');print('CP97 WIDTH',json.dumps(O),flush=True)
if not ok:raise SystemExit(1)
# Documented broad visible horizontal band on original left pavilion,
# approximate ratios only; independent 2022 view held against 2017 model.
ref1=R/'references/left_palace_xiquinho_2017_cp96.jpg';ref2=R/'references/distal_palais_discoa340_2022_cp68.jpg'
assert sha(ref1)=='f5a97cb8065ff3def0f9e55581a9dffbeb025d8261bab026553e1dfbcdd474b3' and sha(ref2)=='3bead98b107828bbcac77be3e5cdb6e253c8d33e7d3c151510c5dc3553639e5e'
ap=left['modeled_lintel_rel_m']-left['modeled_sill_rel_m'];assert abs(ap-22.05)<.001
doc=[{'file':ref1.name,'split':'documentary_train','approx_band_y_px':[184.5,189.0],'approx_visible_glass_y_px':[192.,242.]},{'file':ref2.name,'split':'independent_documentary_held','approx_band_y_px':[306.,312.],'approx_visible_glass_y_px':[318.,378.]}]
for r in doc:r['approx_band_thickness_m']=(r['approx_band_y_px'][1]-r['approx_band_y_px'][0])/(r['approx_visible_glass_y_px'][1]-r['approx_visible_glass_y_px'][0])*ap
thick=doc[0]['approx_band_thickness_m'];assert 1.6<thick<2.4 and abs(doc[1]['approx_band_thickness_m']-thick)<.4
co=np.array(J['source_plane_coef_z_center_dr1'])
def top(c,d):return float(co@np.array([1,c-(lo+hi)/2,d-1]))
# Original restrained stepped fascia, NOT a measured lower section or
# copied relief. Broad concave source wall followed exactly, lower profile
# enclosed above actual pre-existing central glass lintel.
profile=np.array([(0,0),(1,0),(1,-.22),(.88,-.22),(.88,-.40),(.70,-.40),(.70,-.68),(.45,-.68),(.45,-1.15),(.22,-1.50),(0,-thick)])
cross=np.unique(np.r_[front[:,1],knots,np.arange(lo,hi,.25),hi]);V=[];faces=[];mats=[]
for c0 in cross:
 s0=np.interp(c0,front[:,1],front[:,0]);w=float(np.interp(c0,knots,width))
 for frac,dz in profile:
  d=-.04+frac*(w+.04);xy=np.array([s0+d,c0])@B+A;V.append([float(xy[0]),float(xy[1]),top(c0,d)+float(dz)])
n=len(profile)
for i in range(len(cross)-1):
 for j0 in range(n):
  a=i*n+j0;b=i*n+(j0+1)%n;d=(i+1)*n+j0;e=(i+1)*n+(j0+1)%n
  faces.extend([[a,b,e],[a,e,d]]);mats.extend([0,0])
# Profile monotone inward with height; ray fan from wall/top vertex stays
# inside. Verify exact signed area and nonzero triangles before cap.
sa=lambda q:float(np.sum(q[:,0]*np.roll(q[:,1],-1)-q[:,1]*np.roll(q[:,0],-1))*.5)
area=sa(profile);triangles=[[0,i,i+1]for i in range(1,n-1)]
assert area<0 and all(sa(profile[t])< -1e-8 for t in triangles)and abs(sum(sa(profile[t])for t in triangles)-area)<1e-9
for f in triangles:faces.append(f[::-1]);mats.append(0)
for f in triangles:faces.append([(len(cross)-1)*n+i for i in f]);mats.append(0)
from collections import Counter
E=Counter(tuple(sorted((a,b)))for f in faces for a,b in zip(f,f[1:]+f[:1]));assert all(v==2 for v in E.values())
V=np.array(V);assert V[:,2].min()>left['modeled_lintel_rel_m']+.15
probes=[]
for a in J['actual_independent_refit_source_probes']:
 c0,dd=a['cross_m'],a['outward_station_offset_m']
 if dd<=np.interp(c0,knots,width)-1e-5:probes.append(a)
assert len(probes)==coverage['actual_exact_inside_count']
G={'source_width_gate_sha':sha(F/'left_palace_cornice_width_gate_cp97.json'),'source_height_crossvalidation_sha':sha(q),'source_left_front_segment_indices':list(range(44,61)),'source_wall_ring_xy_m':ring.tolist(),'source_front_sc':front.tolist(),'source_left_eave_rel_m':left['source_eave_rel_m'],'source_existing_central_lintel_m':left['modeled_lintel_rel_m'],'source_height_plane_coef':co.tolist(),'width_knots_cross_m':knots,'width_knots_m':width,'documentary_original_profile':doc,'original_inferred_fascia_thickness_m':thick,'profile_fraction_dz':profile.tolist(),'vertices':V.tolist(),'faces':faces,'closed_edges':len(E),'actual_held_top_probes_inside_width':probes,'limits':'Source-qualified broad top plane and bounded sampled width; last sector width predicted from previous knot and independently refit-held source, not exact physical edge. Inward wall contact 4cm, lower fascia thickness and step cross-section are original inferred architecture informed by two photos. No copying ornament, inscriptions, source pixels, or exact underside. Existing glass lintel physically protected, native actual old geometry/scene gates still pending.'}
with gzip.open(D/'left_palace_cornice_geometry_cp97.json.gz','wt')as f:json.dump(G,f,separators=(',',':'))
print('PASS CP97 source geometry only',len(V),len(faces),len(probes),'thickness',thick,'zmin',float(V[:,2].min()),flush=True)
