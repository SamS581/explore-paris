"""Permanent main basin distal catch crescent from source survey/ortho/LiDAR.
No current liquid measurement, no event platform, no jets.
"""
import json,pathlib,gzip,hashlib,numpy as np,math
from scipy.optimize import least_squares
from PIL import Image
from acquire_terrain import to_xy
import terrace_cp2 as T
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof';P=R/'references'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
wallfile=D/'distal_basin_survey_walls_cp62.json.gz';rows=json.load(gzip.open(wallfile,'rt'))['records']
arcs=[]
for id in(4236818,4593828):
 r=next(r for r in rows if r['objectid']==id);g=r['geo_shape']['geometry'];assert g['type']=='LineString'and r['lib_level']=='MUR-CLOTURE'
 a=np.array([T.station(to_xy(x,y))for x,y in g['coordinates']]);assert len(a)==37
 hold=np.arange(len(a))%5==2;tr=a[~hold];m=np.column_stack([2*tr[:,0],2*tr[:,1],np.ones(len(tr))]);v=np.linalg.lstsq(m,np.sum(tr*tr,axis=1),rcond=None)[0];c=v[:2];radius=(v[2]+c@c)**.5;err=abs(np.linalg.norm(a[hold]-c,axis=1)-radius)
 assert max(err)<.01
 arcs.append({'id':id,'source_type':r['lib_level'],'points_sc_m':a.tolist(),'train_n':len(tr),'held_n':int(hold.sum()),'fit_center_sc_m':c.tolist(),'radius_m':float(radius),'held_max_radial_residual_m':float(max(err))})
center=np.mean([a['fit_center_sc_m']for a in arcs],axis=0);outer=arcs[0]['radius_m'];inner=arcs[1]['radius_m'];assert .45<outer-inner<.65
# Source municipal altitude labels on outer inner rim and main side-wall return.
af=D/'distal_basin_survey_altitudes_cp62.json.gz';Z=json.load(gzip.open(af,'rt'))['records'];labels=[]
for r in Z:
 p=r['geo_point_2d'];s,c=T.station(to_xy(p['lon'],p['lat']));rad=math.hypot(s-center[0],c-center[1]);z=r['altitude_en_metre']-T.DATUM
 if s>178 and abs(rad-inner)<.22 and 2.<z<2.6:
  labels.append({'id':r['id'],'sc_m':[s,c],'radius_m':rad,'relative_z_m':z})
assert len(labels)>=7
labels.sort(key=lambda q:q['id']);H=labels[::3];A=[r for i,r in enumerate(labels)if i%3!=0];crest=float(np.median([r['relative_z_m']for r in A]));assert max(abs(r['relative_z_m']-crest)for r in H)<.10
returns=[r for r in Z if r['id'] in(1248020,1248051)];mainz=[r['altitude_en_metre']-T.DATUM for r in returns];assert len(mainz)==2 and abs(mainz[0]-mainz[1])<.02
# Two independently acquired orthophoto visual conditions: dry trace
# training, wet reserved inner and outer lip boundaries. Dry and wet
# registered separately by outer crest shape with fixed s~178.3 return
# (pixel y144 in the 14px/m displayed crop). This is diagnostic alignment
# not survey-grade photogrammetry. Candidate radius determined only dry.
epochs=json.load(open(F/'main_basin_ortho_epochs_cp62.json'));assert len(epochs)==3
for r in epochs:assert sha(P/r['file'])==r['sha256']
measurements=[
 ('dry_2017',[(60,150),(98,292),(154,351),(210,379),(266,394),(322,397),(378,392),(434,375),(490,348),(546,304),(602,220)],[(153,145),(169,210),(210,260),(266,291),(322,303),(378,297),(434,272),(490,224),(526,153)],None),
 ('wet_2016_2020',[(37,144),(57,204),(95,280),(154,350),(210,388),(266,411),(322,422),(378,420),(434,405),(490,367),(546,311),(598,233),(612,146)],[(154,145),(164,205),(203,264),(257,297),(322,315),(374,312),(425,288),(477,244),(505,145)],[(142,145),(151,211),(194,272),(250,310),(322,329),(378,324),(434,300),(490,252),(518,145)])]
O=[];Rmid=(outer+inner)/2
for role,o,i,j in measurements:
 o=np.array(o);i=np.array(i);cy=144.
 fun=lambda p:np.sqrt(((o[:,0]-p[0])/p[1])**2+((o[:,1]-cy)/p[2])**2)-1
 f=least_squares(fun,[330,285,270],bounds=([290,240,200],[360,330,350]),loss='soft_l1').x
 def radii(p):
  p=np.array(p);return np.sqrt(((p[:,0]-f[0])/f[1])**2+((p[:,1]-cy)/f[2])**2)*Rmid
 rr=radii(i);r={'role':role,'display_sc_bounds_m':[-25,168,20,202],'display_wh':[630,476],'outer_trace_px':o.tolist(),'inner_water_edge_px':i.tolist(),'outer_registration_center_px':[float(f[0]),cy],'outer_registration_ellipse_radii_px':f[1:].tolist(),'outer_registration_median_proxy_residual_m':float(np.median(abs(fun(f)))*Rmid),'inner_radius_proxy_m':rr.tolist(),'inner_radius_median_m':float(np.median(rr))}
 if j:r.update({'outer_lip_trace_px':j,'outer_lip_radius_proxy_m':radii(j).tolist(),'outer_lip_radius_median_m':float(np.median(radii(j)))})
 O.append(r)
Rin=round(O[0]['inner_radius_median_m']/.05)*.05
# conservative rounded 0.90m band based on the visible dry inner dark crest
# strip, photograph relatively broad roll, not inferred hydraulic profile.
Rout=Rin+.90
assert abs(O[1]['inner_radius_median_m']-Rin)<.30 and abs(O[1]['outer_lip_radius_median_m']-Rout)<.40
# Source low catch floor returns; separate higher event platform, not used
# as true floor. Spatial block holdout (same flight, not independent survey).
pf=D/'lidar_fountain_crop_cp8_05m_open.npz';p=np.load(pf);xyz=p['local_xyz_m'].astype(float);cl=p['classification'];s,c=((xyz[:,:2]-T.A)@np.array([T.U,T.V]).T).T;z=xyz[:,2];rad=np.hypot(s-center[0],c-center[1]);th=np.degrees(np.arctan2(c-center[1],s-center[0]))
inside=(s>178.40)&(rad>Rout+.15)&(rad<inner-.3)&(cl==2);lo=inside&(z>1.20)&(z<1.53);xy=xyz[lo,:2];zz=z[lo];blocks=np.floor(xy/1.5).astype(int);held=((blocks[:,0]*37+blocks[:,1]*17)%5)==0;train=~held;fit=float(np.median(zz[train]));err=abs(zz[held]-fit);assert held.sum()>70 and train.sum()>250 and np.quantile(err,.9)<.15
sectors=[]
for a in range(-90,90,15):
 m=lo&(th>=a)&(th<a+15);sectors.append({'angle_deg':[a,a+15],'low_source_points':int(m.sum()),'median_floor_z_m':float(np.median(z[m]))if m.any()else None})
assert sum(r['low_source_points']>10 for r in sectors)==12
# Freeze actual-scene ray target controls by source plan, not post-hoc.
probes=[]
for th0 in np.linspace(-82,82,17):
 for r in(14.1,15.3,16.5,17.7,18.8,19.4):
  a=math.radians(th0);ss=center[0]+r*math.cos(a);cc=center[1]+r*math.sin(a);probes.append({'sc_m':[ss,cc],'xy_m':list(T.xy(ss,cc)),'radial_position_m':r,'angle_deg':float(th0)})
control=[]
for th0 in np.linspace(-80,80,9):
 for r in(11.5,21.3):
  a=math.radians(th0);ss=center[0]+r*math.cos(a);cc=center[1]+r*math.sin(a);control.append({'sc_m':[ss,cc],'xy_m':list(T.xy(ss,cc)),'radial_position_m':r})
J={'baseline_cp61':'d8747479b78952a30f96c3e461754c2171b0c639','municipal_source':{'wall_file':wallfile.name,'wall_sha256':sha(wallfile),'altitudes_file':af.name,'altitudes_sha256':sha(af),'license':'ODbL Ville de Paris PVP, historic geospatial transform limits, not survey-grade absolute precision','paired_outer_walls':arcs,'outer_crest_labels':labels,'held_outer_crest_labels':H,'outer_crest_fit_z_m':crest,'main_side_return_crest_z_m':float(np.mean(mainz))},
'center_sc_m':center.tolist(),'outer_catch_inner_radius_m':inner,'outer_catch_outer_radius_m':outer,'orthophotos':epochs,'ortho_relative_trace':O,'candidate_inner_water_boundary_radius_m':Rin,'candidate_outer_inner_lip_radius_m':Rout,'actual_ground_floor_source':{'file':pf.name,'sha256':sha(pf),'license':'IGN LiDAR HD Open Licence 2.0, 2023-03-03','class2_low_train':int(train.sum()),'class2_low_held':int(held.sum()),'held_spatial_1_5m_blocks':int(len(np.unique(blocks[held],axis=0))),'fit_floor_z_m':fit,'held_median_error_m':float(np.median(err)),'held_p90_error_m':float(np.quantile(err,.9)),'sector_low_support':sectors,'high_event_like_points_class2_gt_3_55':int((inside&(z>3.55)).sum())},'candidate_inferred_catch_water_z_m':2.05,'existing_inferred_main_water_z_m':3.42,'actual_scene_predeclared_catch_probe_targets':probes,'actual_scene_predeclared_control_targets':control,'limits':'Municipal 37-point paired outer wall lines exact circular source representation, holdout same line not independent survey. Wet vintage vs dry epoch visibly distinct, different registration. Dry inner trace and candidate 0.90m broad visual roll, wet held ratios; main/outer crest elevations from municipal labels, actual low floor source only. Catch water level inferred from 2.29m crest, 1.35m observed floor; not measured current water or jets. 2024 temporary construction and high 2023 event surface excluded. No baked orthophotos or copied sculpture.'}
(D/'distal_basin_fit_cp62.json').write_text(json.dumps(J,indent=2)+'\n')
print(json.dumps({'center':center.tolist(),'outer_walls':[(r['id'],r['radius_m'],r['held_max_radial_residual_m'])for r in arcs],'outer_crest':crest,'crest_labels':len(labels),'main_crest':float(np.mean(mainz)),'dry_inner_radius':Rin,'dry_lip_outer':Rout,'wet_inner':O[1]['inner_radius_median_m'],'wet_lip_outer':O[1]['outer_lip_radius_median_m'],'low_floor':J['actual_ground_floor_source'],'probe_n':len(probes)},indent=2))
