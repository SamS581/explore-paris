"""Calibrate only projected vertical landmarks, then test independent deck widths.
Source photos are not model textures. Digital crops/perspective and capture grounds
are uncertain; report fitted reprojection, not a survey-grade photo match.
"""
import json,math,pathlib,hashlib,numpy as np
from acquire_terrain import ROOT,to_xy
refs=ROOT/'references'; heights=[57,115,276,324] # historic photo epochs 2001/2005 before 2022 antenna height change
T=json.load(open(ROOT/'data/terrain_terrace_ign_open.json'));M=T['measurements'];camg=M['source_camera_ground']['elevation_m'];base=json.load(open(ROOT/'data/terrain_ign_open.json'))['anchors']['tower']['elevation_m']
# Hand-annotated normalized coordinates from full-resolution source display.
# 2001: Peter L Svendsen; 2005: J M Schomburg. Widths are separate from vertical pose fit.
records=[dict(name='svendsen_2001',source='https://commons.wikimedia.org/wiki/File:Eiffel_Tower_from_Place_du_Trocad%C3%A9ro.jpg',author='Peter L. Svendsen',license='CC BY-SA 3.0',file='svendsen_2001_cc_by_sa_3.jpg',size_wh=[2100,3490],lonlat=[2.288778,48.861889],source_y=[.590,.477,.162,.085],widths=[.252,.140,.054],width_role='training'),dict(name='schomburg_2005',source='https://commons.wikimedia.org/wiki/File:Eiffel_trocadero_i.jpg',author='J.M. Schomburg',license='CC BY-SA 3.0',file='schomburg_2005_cc_by_sa_3.jpg',size_wh=[1000,1504],lonlat=[2.288748,48.861946],source_y=[.604,.494,.194,.127],widths=[.224,.125,.047],width_role='reserved independent horizontal widths')]

def pose(r,ground):
 Cxy=np.array(to_xy(*r['lonlat']));distance=np.linalg.norm(Cxy);dir=-Cxy/distance;right=np.array([dir[1],-dir[0]]);Z=np.array(heights)-(ground-base+1.65);y=np.array(r['source_y']);best=None
 for p in np.radians(np.linspace(-10,35,1801)):
  q=(Z*np.cos(p)-distance*np.sin(p))/(distance*np.cos(p)+Z*np.sin(p));A=np.column_stack([np.ones(len(q)),-q]);cy,f=np.linalg.lstsq(A,y,rcond=None)[0];err=np.mean((A@np.array([cy,f])-y)**2)
  if f>0 and (best is None or err<best[0]):best=(err,p,cy,f)
 err,p,cy,f=best;return {'camera_xy_m':Cxy.tolist(),'ground_elevation_m':ground,'camera_z_rel_m':ground-base+1.65,'pitch_deg':math.degrees(p),'focal_norm_height':f,'principal_y_norm':cy,'vertical_RMSE_px':math.sqrt(err)*r['size_wh'][1],'distance_m':distance,'direction':dir.tolist(),'right':right.tolist()}
def width(pose,r,z,w):
 C=np.array(pose['camera_xy_m']);d=np.array(pose['direction']);rt=np.array(pose['right']);pitch=math.radians(pose['pitch_deg']);f=pose['focal_norm_height']*r['size_wh'][1]/r['size_wh'][0];Z=z-pose['camera_z_rel_m'];points=[np.array([x-y,x+y])/math.sqrt(2) for x in (-w/2,w/2)for y in (-w/2,w/2)]
 vals=[]
 for p in points:
  gp=(p-C).dot(d);dx=(p-C).dot(rt);depth=gp*math.cos(pitch)+Z*math.sin(pitch);vals.append(f*dx/depth)
 return max(vals)-min(vals)
# Camera locations are approximate: the directly sampled 2001 geotag falls
# on a much lower level than its visible terrace viewpoint. Use source-ground
# 59.01m for primary fit, and report direct-geotag altitude fits sensitivity.
for i,r in enumerate(records):
 r['sha256']=hashlib.sha256((refs/r['file']).read_bytes()).hexdigest();r['fit']=pose(r,59.01);r['geotag_ground_elevation_m']=camg[i];r['geotag_direct_ground_fit']=pose(r,camg[i]);r['notes']='The top terrace 59.01m ground height is a visually motivated prior; exact source camera cropping/location/elevation unverified.'
prior=[73,42,17];tr=records[0];new=[]
for z,target,w0 in zip(heights[:3],tr['widths'],prior):
 candidates=np.linspace(w0*.8,w0*1.35,451);w=min(candidates,key=lambda x:abs(width(tr['fit'],tr,z,x)-target));new.append(round(float(w),2))
for r in records:
 for label,ws in [('prior',prior),('train_width_fit',new)]:
  pred=[width(r['fit'],r,z,w)for z,w in zip(heights[:3],ws)];r[label]={'projected_horizontal_widths_norm':pred,'absolute_width_residual_norm':np.abs(np.array(pred)-r['widths']).tolist(),'mean_abs_width_residual_px':float(np.mean(np.abs(np.array(pred)-r['widths']))*r['size_wh'][0])}
print('prior',prior,'fit',new)
for r in records:print(r['name'],'vertical RMSE',r['fit']['vertical_RMSE_px'],'prior width MAE',r['prior']['mean_abs_width_residual_px'],'fit width MAE',r['train_width_fit']['mean_abs_width_residual_px'])
select=records[1]['train_width_fit']['mean_abs_width_residual_px']<records[1]['prior']['mean_abs_width_residual_px']
p=ROOT/'proof/tower_profile_calibration.json';p.write_text(json.dumps({'training':'2001 photograph separate deck-width annotations','validation':'2005 photograph widths not used to tune candidate, vertical landmarks used for pose calibration only; no matched actual render or pixel error claim','current_tower_height_m':330,'historic_photo_antenna_height_m':324,'prior_widths_m':prior,'candidate_widths_m':new,'selected':select,'selected_widths_m':new if select else prior,'records':records,'limits':'Manual feature selection and assumed camera height introduce uncertainty; projected widths use approximate unoccluded geometric deck corners, not rendered image silhouettes. No surveyed modern platform widths.'},indent=2)+'\n');print('selected',select)
