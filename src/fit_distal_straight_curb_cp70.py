"""Independent source-grade fit on straight north side near exact curb.
Source-only CP70. Do not add disconnected curb to current deficient sidewalk.
"""
import pathlib,numpy as np,json,gzip,hashlib
from scipy.optimize import least_squares
import terrace_cp2 as T
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';S=D/'lidar_distal_exterior_cp65_05m_open.npz';J=json.load(open(D/'distal_curb_diagnostic_cp69.json'))
L=np.load(S);g=L['local_xyz_m'][L['classification']==2];sc=(g[:,:2]-T.A)@np.array([T.U,T.V]).T
# Bounded source-selected straight segment; no extrapolation over blind
# former raised central road/sidewalk region. Upper+lower source data isolated.
sg=(189.,193.4);bounds={'upper':(28.8,31.02),'lower':(31.36,32.3)};out={}
for lab,(cl,ch) in bounds.items():
 a=(sc[:,0]>=sg[0])&(sc[:,0]<=sg[1])&(sc[:,1]>cl)&(sc[:,1]<ch);q=sc[a];z=g[a,2];blocks=np.floor(q/.5).astype(int);h=(blocks[:,0]*37+blocks[:,1]*17)%5==0
 M=np.c_[q[:,0]-191,q[:,1]-31.18,np.ones(len(q))];x=np.linalg.lstsq(M[~h],z[~h],rcond=None)[0];r=least_squares(lambda p:M[~h]@p-z[~h],x,loss='soft_l1',f_scale=.04).x
 e=abs(M@r-z);assert np.quantile(e[h],.9)<.045 and h.sum()>=8
 out[lab]={'source_points':len(q),'held_points':int(h.sum()),'coeff_s_c_intercept_origin_191_31p18':r.tolist(),'held_error_median_p90_p99_m':np.quantile(e[h],[.5,.9,.99]).tolist(),'train_error_median_p90_m':np.quantile(e[~h],[.5,.9]).tolist(),'source_bounds_sc_m':[sg[0],cl,sg[1],ch]}
labels=[]
for r in J['source_paired_levels'][:3]:
 z=[]
 for k,a in zip(('upper','lower'),r['station_cross_m']):
  c=np.array(out[k]['coeff_s_c_intercept_origin_191_31p18']);z.append(float(np.r_[np.array(a)-[191,31.18],1]@c))
 labels.append({'source_ids':r['upper_lower_ids'],'source_label_sc_m':r['station_cross_m'],'source_label_z_m':r['source_label_z_m'],'source_label_predicted_grade_z_m':z,'prior_CP68_grade_z_m':r['actual_CP68_z_m'],'source_grade_abs_residual_m':abs(np.array(z)-r['source_label_z_m']).tolist(),'prior_CP68_abs_residual_m':abs(np.array(r['actual_CP68_z_m'])-r['source_label_z_m']).tolist()})
# Physical discontinuity in new source fit, evaluated on common edge only;
# this is not geometry until adjacent sidewalk contact qualified.
edge=[]
for s in np.linspace(189.843,193.4,20):
 p=np.array([s-191,0,1]);z=[float(p@out[k]['coeff_s_c_intercept_origin_191_31p18'])for k in ('upper','lower')];edge.append({'station_m':float(s),'upper_lower_z_m':z,'predicted_drop_m':z[0]-z[1]})
assert min(r['predicted_drop_m']for r in edge)>.10 and max(r['predicted_drop_m']for r in edge)<.19
O={'source_sha256':hashlib.sha256(S.read_bytes()).hexdigest(),'source_license':'IGN HD Licence Ouverte 2.0','source_side_fits':out,'independent_municipal_label_checks':labels,'source_predicted_straight_edge_profile':edge,'limits':'Source fitted grade planes only, same-flight spatial holdout and independent older municipal levels. Curb height inferred from bilateral grade discontinuity not measured vertical mesh. Do not create floating curb, grade correction must include physically supported sidewalk and adjoining road seam, preserve camera/route/fence or explicitly requalify each affected source anchor.'}
(D/'distal_straight_curb_source_cp70.json').write_text(json.dumps(O,indent=2)+'\n');print(out,labels)
