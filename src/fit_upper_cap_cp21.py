"""Independent blocked-sector validation of continuous narrow cap strip.
Do not infer rear/front faces before source plan/photo opening corroboration."""
import pathlib,json,numpy as np
import terrace_cp2 as T
ROOT=pathlib.Path(__file__).resolve().parents[1];D=ROOT/'data';F=ROOT/'proof'
A=np.load(D/'lidar_trocadero_crop_cp5_05m_open.npz');P=A['local_xyz_m'].astype(float);cl=A['classification']
st,cr=((P[:,:2]-np.array(T.A))@np.array([T.U,T.V]).T).T;z=P[:,2]
# Fixed narrow station band based on all-return cross-sector profile. No prior
# fitted z-plane residual used to select source points. Real cap top, not vegetation.
Q=np.column_stack([st,cr,z]);eligible=(st>=7.)&(st<=7.85)&(cr>=-25.0)&(cr<=19.25)&(z>=25.4)&(z<=26.3)&np.isin(cl,[1,2,6,65,67])
q=Q[eligible];sec=np.floor((q[:,1]+25.)/1.5).astype(int);hold=(sec%5==2);train=q[~hold];test=q[hold]
def design(x):return np.column_stack([np.ones(len(x)),x[:,1],x[:,0]-7.5])
X=design(train);w=np.linalg.lstsq(X,train[:,2],rcond=None)[0]
# Robust train-only refinement.
for i in range(4):
 e=abs(X@w-train[:,2]);m=e<=.19;w=np.linalg.lstsq(X[m],train[m,2],rcond=None)[0]
e=abs(design(test)@w-test[:,2]);et=abs(X@w-train[:,2])
rows=[]
for i in range(int(sec.max()+1)):
 m=sec==i;zq=q[m];er=abs(design(zq)@w-zq[:,2]);rows.append({'sector':i,'cross_interval_m':[-25+1.5*i,-25+1.5*(i+1)],'total_source':len(zq),'withheld':bool(i%5==2),'abs_error_median_m':float(np.median(er))if len(er)else None,'inlier_count':int((er<=.19).sum())})
r={'station_band_m':[7,7.85],'cross_bounds_m':[-25,19.25],'train_points':len(train),'entire_sector_holdout_points':len(test),'train_abs_median_m':float(np.median(et)),'held_abs_median_m':float(np.median(e)),'held_abs_p90_m':float(np.quantile(e,.9)),'held_inlier_count':int((e<=.19).sum()),'plane_z_cross_station_minus7_5':w.tolist(),'sector_count':len(rows),'minimum_sector_source_count':min(x['total_source']for x in rows),'sectors':rows,'limits':'Same-flight whole-sector withheld validation. This supports narrow horizontal cap top only, not exact rear/front wall faces, thickness, or open stair positions. No modeled opaque fill yet.'}
(F/'upper_cap_plane_cp21.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps({k:v for k,v in r.items()if k!='sectors'},indent=2))
