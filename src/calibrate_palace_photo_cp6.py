"""Approximate source photo pose from actual mapped/photogrammetric eave corners.
No photo pixels in any geometry. Manual landmark ambiguities retained.
"""
import pathlib,json,math,hashlib
import numpy as np
from scipy.optimize import least_squares
import terrace_cp2 as t
ROOT=pathlib.Path(__file__).resolve().parents[1];D=json.load(open(ROOT/'data/bdtopo_roof_pilot_cp5_open.json'));F=json.load(open(ROOT/'proof/vertical_wall_fit_cp6.json'));photo=ROOT/'references'/'discoa340_palace_2022_cc_by_sa_4.jpg'
# Marked on 1200x881 display of actual 3750x2753 file. Front eave corners
# approximately correspond to broader cornice silhouette, not raised flag base.
# The exact photogrammetric eave-vs-visible cornice correspondence is uncertain.
# 4 top features + 2 bases train. Other 2 bases and central wall endpoints held.
manual=[('left_pavilion_outer_eave',3,43,(373,345)),('left_pavilion_inner_eave',3,62,(510,344)),('right_pavilion_inner_eave',1,34,(884,321)),('right_pavilion_outer_eave',1,52,(1051,315))]
def world(j,i):
 q=D['measured_roof_pieces'][j]['roof_rings_xyz_m'][0][i];return (*t.station(q[:2]),q[2])
train=[(name,world(j,i),uv)for name,j,i,uv in manual]
# Base corners in source photo use the actual visible upper-terrace level,
# not the wall crest/parapet. They are intentionally reserved in part.
bases=[('left_outer_base',3,43,(374,477)),('left_inner_base',3,62,(506,477)),('right_inner_base',1,34,(885,475)),('right_outer_base',1,52,(1052,475))]
base=[(name,(*world(j,i)[:2],24.77),uv)for name,j,i,uv in bases]
train+=base[:1]+base[2:3];held=base[1:2]+base[3:]
def project(world,p):
 a=np.asarray(world);s,c,z,yaw,pitch,f=p;d=a-np.array([s,c,z]);h=-np.cos(yaw)*d[:,0]+np.sin(yaw)*d[:,1];r=np.sin(yaw)*d[:,0]+np.cos(yaw)*d[:,1];v=d[:,2];depth=h*np.cos(pitch)+v*np.sin(pitch);vv=v*np.cos(pitch)-h*np.sin(pitch);return np.column_stack([600+f*r/depth,440.5-f*vv/depth])
X=np.array([q[1]for q in train]);Y=np.array([q[2]for q in train])
def fun(p):
 uv=project(X,p);r=(uv-Y).ravel()/8
 return np.r_[r,(p[5]-1147)/150]
bounds=([75,-20,1,-.5,-.4,700],[240,60,20,.5,.4,1700]);fits=[]
for s in (100,140,180,220):
 for c in (10,25,40):
  o=least_squares(fun,[s,c,6,0,.15,1100],bounds=bounds,loss='soft_l1',max_nfev=1000);fits.append((np.mean(fun(o.x)**2),o.x))
p=min(fits,key=lambda q:q[0])[1];u=project(X,p);h=project(np.array([r[1]for r in held]),p);e=np.linalg.norm(u-Y,axis=1);he=np.linalg.norm(h-np.array([r[2]for r in held]),axis=1)
coef=F['consensus_plane_station_coefficients'];wall_world=[(coef[0]+coef[1]*q+coef[2]*(z-20),q,z)for q,z in [(-25.0,25.83),(20.,25.83),(-25.,13.36),(20.,13.36)]]
pw=project(wall_world,p)
# The actual central wall extent is visible only partly beneath pavilions and
# foreground occlusion, so do not claim exact lower wall corner match from image.
result={'reference':'https://commons.wikimedia.org/wiki/File:Palais_de_Chaillot_in_July_2022.jpg','author':'DiscoA340','license':'CC BY-SA 4.0','source_sha256':hashlib.sha256(photo.read_bytes()).hexdigest(),'source_size_wh':[3750,2753],'annotation_display_wh':[1200,881],'pose_model':'manual actual eave correspondences, fixed display principal center, no roll, approximate focal prior from EXIF; uncertain eave vs roof visible cornice identity','pose_station_cross_z_yaw_pitch_f':p.tolist(),'train':[{ 'name':q[0],'world_stz':q[1],'marked_px':q[2],'predicted_px':u[i].tolist(),'error_px':float(e[i])}for i,q in enumerate(train)],'reserved':[{ 'name':q[0],'world_stz':q[1],'marked_px':q[2],'predicted_px':h[i].tolist(),'error_px':float(he[i])}for i,q in enumerate(held)],'train_median_px':float(np.median(e)),'held_median_px':float(np.median(he)),'wall_projected_crest_base_px':pw.tolist(),'calibration_selected':bool(np.median(e)<13 and np.median(he)<20),'limits':'Approximate photograph registration only. A source photo license covers the photograph, not all depicted architecture/artwork commercial rights. No pixels reused. Manual source eave/ground landmarks are uncertain and this is not survey/camera EXIF pose.'}
(ROOT/'proof'/'palace_photo_calibration_cp6.json').write_text(json.dumps(result,indent=2)+'\n')
print('pose',p,'train median',np.median(e),'held',he,'selected',result['calibration_selected']);print('wall projected crest/base',pw)
