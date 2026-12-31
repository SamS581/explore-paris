"""CP102 distinct physical source-plan jamb occlusion hypothesis.
CP101 prior uncorrected apparent aperture-width gate failed and remains rejected.
Exact BD TOPO polygon defines 8 piers / 7 bays. Two geolocated documentary
views (2014 oblique and 2016 direct) have frozen manual traces already observed.
Fit *only* one bounded inferred rear glazing depth to 3 predeclared bay widths;
hold the other4 for cross-validation, not untouched survey/photographic evidence.
No camera solve, no source pixel texture, no native scene mutation.
"""
import pathlib,json,hashlib,numpy as np
from acquire_terrain import to_xy
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
q=D/'left_palace_mns_tier_fit_cp91.json';a=F/'west_pavilion_aperture_source_gate_cp101.json'
assert sha(q)=='1925a80e59b14163f6148675850759c0d86b34fc4134f58793c28383ce876b68'
assert sha(a)=='b5239a8106facfca814606b1bd739a53ac7fc9a0682e8374257e14f38d4ff9a2'
J=json.load(open(q));S=json.load(open(a));assert S['source_aperture_gate']==False and len(S['source_views'])==2
poly=np.array(J['source_polygon_world_xy_m']);BAY=[70,74,78,82,86,90,94];PIER=[68,72,76,80,84,88,92,96];assert len(poly)==158
v0=poly;v1=np.roll(poly,-1,axis=0);edges=v1-v0
signed_area=np.sum(v0[:,0]*v1[:,1]-v0[:,1]*v1[:,0])/2
assert abs(signed_area)>1000
center=(v0[BAY]+v1[BAY])/2;bays=edges[BAY];width=np.linalg.norm(bays,axis=1);u=bays/width[:,None]
n=np.column_stack([u[:,1],-u[:,0]])*np.sign(signed_area)
pitch=np.empty(7);dd=np.linalg.norm(np.diff(center,axis=0),axis=1);pitch[0]=dd[0];pitch[-1]=dd[-1];pitch[1:-1]=(dd[:-1]+dd[1:])/2
assert np.all((width>3.8)&(width<4.3)) and np.all((pitch>5.0)&(pitch<5.7))
# Actual plan polygon pier fronts and side projection depth lengths,
# as given by the native BD TOPO footprint, not exact decorative dimensions.
piers=[]
for i in PIER:
 pl=np.linalg.norm(edges[i]);left=np.linalg.norm(edges[i-1]);right=np.linalg.norm(edges[i+1]);assert 1<=pl<=1.5 and 1.4<=left<=1.8 and 1.4<=right<=1.8
 piers.append({'source_segment':i,'source_front_edge_xy_m':[v0[i].tolist(),v1[i].tolist()],'source_front_width_m':float(pl),'source_side_projection_lengths_m':[float(left),float(right)],'source_polygon_four_vertices_xy_m':poly[i-1:i+3].tolist()})
view=[np.array(to_xy(2.288567,48.862289)),np.array(to_xy(2.288325,48.862527))]
assert all(np.all(np.sum((p-center)*n,axis=1)>5)for p in view)
obs=[np.array(r['opening_width_over_outer_center_pitch'])for r in S['source_views']]
w=obs[1]*pitch
assert np.all(w<width)and np.all(w>1.5)
# A centered true aperture on mapped rear wall plane, width based on direct
# 2016 image ratio. An additional inferred rear glazing inset depth d along
# inward normal makes actual source jamb/footprint mask occlude a sample ray.
# Full source polygon boundaries are used, not fabricated pier positions.
def cross(x,y):return x[...,0]*y[...,1]-x[...,1]*y[...,0]
samples=np.linspace(-.5,.5,401)
def vis(cam,d,i):
 t=center[i]+samples[:,None]*w[i]*u[i]-d*n[i]
 ray=t-cam;D0=cross(ray[:,None,:],edges[None,:,:]);D=np.where(abs(D0)>1e-10,D0,np.nan)
 e=v0-cam
 tt=cross(e[None,:,:],edges[None,:,:])/D
 ss=cross(e[None,:,:],ray[:,None,:])/D
 hit=(tt>1e-6)&(tt<1-1e-6)&(ss>=-1e-6)&(ss<=1+1e-6)
 tx=np.where(hit,tt,1e6);first=np.argmin(tx,axis=1);dt=tx[np.arange(len(t)),first]
 p=cam+dt[:,None]*ray
 allowed=(first==BAY[i])&(dt<1)&(abs((p-center[i])@u[i])<=w[i]*.5+.001)
 # Fraction of sampled true aperture width physically visible; no image pixel
 # reconstruction. Treat sample intervals uniformly in rectified aperture plane.
 return float(np.mean(allowed))
depths=np.arange(10,151,dtype=float)/100
tr=np.array([0,2,5]);he=np.array([1,3,4,6]);P=[]
for d in depths:
 f=np.array([[vis(cam,d,i)for i in range(7)]for cam in view])
 pred=obs[1]+(f[0]-f[1])*w/pitch
 P.append((float(d),pred,f))
# No offset/intercept, no camera solve, no held tuning.
loss=np.array([np.mean((p[1][tr]-obs[0][tr])**2)for p in P]);k=int(np.argmin(loss));d,pred,f=P[k]
res=pred-obs[0];p90=float(np.quantile(abs(res[he]),.9));maxerr=float(max(abs(res[he])));g=bool(.10<=d<=1.5 and p90<=.060 and maxerr<=.100)
# Record comparison against zero added inner depth (existing source piers still
# physically block rays); this is diagnostic only, not a tunable alternate.
zero=np.array([[vis(cam,0.0001,i)for i in range(7)]for cam in view]);zpred=obs[1]+(zero[0]-zero[1])*w/pitch
rows=[]
for i in range(7):
 b={'index_1based':i+1,'source_wall_segment':BAY[i],'plan_wall_edge_xy_m':[v0[BAY[i]].tolist(),v1[BAY[i]].tolist()],'plan_center_xy_m':center[i].tolist(),'wall_width_m':float(width[i]),'pitch_m':float(pitch[i]),'source_outward_unit_xy':n[i].tolist(),'source_direct_aperture_width_m':float(w[i]),'direct_2016_apparent_width_ratio':float(obs[1][i]),'oblique_2014_apparent_width_ratio':float(obs[0][i]),'predicted_oblique_ratio':float(pred[i]),'predicted_visible_fraction':[float(f[0,i]),float(f[1,i])],'residual_ratio':float(res[i]),'train_depth_fit':bool(i in tr),'zero_extra_depth_predicted_ratio':float(zpred[i]),'source_camera_tangent_over_normal':[float(abs((cam-center[i])@u[i])/((cam-center[i])@n[i]))for cam in view]}
 rows.append(b)
O={'source_CP91_footprint_sha256':sha(q),'source_CP101_failed_aperture_sha256':sha(a),'source_CP101_gate_unchanged':False,'official_polygon_source_id':'BATIMENT0000000253247092','actual_source_pier_segments':piers,'source_bay_geometry':rows,'source_geotag_local_xy_m':[x.tolist()for x in view],'depth_grid_m':[.10,1.50,.01],'depth_train_bays_1based':[1,3,6],'depth_held_bays_1based':[2,4,5,7],'fit_additional_inferred_inner_depth_m':d,'train_rmse_ratio':float(np.sqrt(loss[k])),'held_p90_abs_width_ratio_residual':p90,'held_max_abs_width_ratio_residual':maxerr,'held_zero_depth_p90_error':float(np.quantile(abs(zpred[he]-obs[0][he]),.9)),'source_depth_crossvalidation_gate':g,'limits':'Source polygon gives plan wall/pier geometry, but wall outline may vary by height. Documentary aperture width measured approximately from front photo, not surveyed. One bounded inferred glazing return depth from prior-observed photo widths, not independent unobserved acquisition. Camera geotags approximate, orientation not fitted. No precise artwork or source-image texture; native actual geometry/contact/visibility separate; reject depth if gate false.'}
(F/'west_pavilion_source_pier_occlusion_cp102.json').write_text(json.dumps(O,indent=2)+'\n')
print('CP102 source depth gate',g,'d',d,'held p90',p90,'max',maxerr,'zero-held',O['held_zero_depth_p90_error'],'ratios',[(r['index_1based'],round(r['predicted_oblique_ratio'],4),round(r['oblique_2014_apparent_width_ratio'],4))for r in rows])
