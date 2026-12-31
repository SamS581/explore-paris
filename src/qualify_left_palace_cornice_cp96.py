"""CP96 original frozen source gate, including full each-sector held support.
No geometry output. Original source count failure must remain rejected.
"""
import pathlib,json,hashlib,numpy as np
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
p=D/'lidar_left_palace_facade_cp96_native_open.npz';assert sha(p)=='c93f93ff33854cd4ec4e3f889d638d4433ed6a9cad3441d452c5b8b6ea5b8d7a'
m=D/'lidar_left_palace_facade_cp96_native_meta.json';assert sha(m)=='60c3641d6e5e768c162cf424ff130348cafd9e3c7227140b45a87fa88cc863d7'
j=D/'left_palace_mns_tier_fit_cp91.json';assert sha(j)=='1925a80e59b14163f6148675850759c0d86b34fc4134f58793c28383ce876b68'
Q=np.load(p);v=Q['local_xyz_m'];cl=Q['classification'];z=v[:,2]
A=np.array([-423.273,415.303]);B=np.array([[.713898831883992,-.7002488542187496],[.7002488542187496,.713898831883992]])
s,c=((v[:,:2]-A)@B.T).T;p0=(np.array(json.load(open(j))['source_polygon_world_xy_m'])[44:62]-A)@B.T;lo,hi=p0[0,1],p0[-1,1];dr=s-np.interp(c,p0[:,1],p0[:,0])
m0=(c>=lo)&(c<=hi)&(z>=48.65)&(z<=49.35)&np.isin(cl,[1,6])&(dr>=0)&(dr<=2.5)
H=(np.floor((c+60)/.5).astype(int)*13+np.floor(dr/.5).astype(int)*19)%5==0;tr=m0&~H;he=m0&H
rows=[]
for a in np.arange(lo,hi,2):
 b=min(a+2,hi);i=tr&(c>=a)&(c<b);k=he&(c>=a)&(c<b);rows.append({'cross_interval_m':[float(a),float(b)],'train':int(i.sum()),'held':int(k.sum()),'training_z_min_max_m':[float(z[i].min()),float(z[i].max())]if i.any()else[],'training_offset_min_max_m':[float(dr[i].min()),float(dr[i].max())]if i.any()else[],'sector_frozen_gate':bool(i.sum()>=3 and k.sum()>=1)})
X=np.c_[np.ones(len(c)),c-(lo+hi)/2,dr-1];w=np.linalg.lstsq(X[tr],z[tr],rcond=None)[0];e=abs(X[he]@w-z[he])
ok=all(q['sector_frozen_gate']for q in rows)and np.quantile(e,.9)<.18
O={'native_source_sha256':sha(p),'metadata_sha256':sha(m),'same_flight_original_source_selection':{'band_rel_m':[48.65,49.35],'dr_m':[0,2.5],'cross_extent_m':[float(lo),float(hi)],'classification':[1,6],'held':'0.5m cross/outward grid hash'},'source_returns':int(m0.sum()),'train':int(tr.sum()),'held':int(he.sum()),'sector_diagnostics':rows,'diagnostic_plane_coef_z_center_dr1':w.tolist(),'diagnostic_held_abs_median_m':float(np.median(e)),'diagnostic_held_abs_p90_m':float(np.quantile(e,.9)),'diagnostic_held_abs_max_m':float(e.max()),'original_frozen_source_gate_pass':bool(ok),'limits':'Original full-continuity gate requires >=3 train and >=1 held per every source 2m sector; no threshold relaxation, no geometry output or continuous measured cornice claim if any fails. Same flight split only, not independent acquisition. Candidate plane diagnostics do not select a source geometry.'}
(F/'left_palace_cornice_original_gate_cp96.json').write_text(json.dumps(O,indent=2)+'\n');print(json.dumps(O,indent=2))
