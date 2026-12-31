"""CP97 distinct whole-end-sector source cross-validation after CP96 rejected.
No geometry output. All 14 formerly observed final-sector returns excluded
from refit; original 21 held blocks preserved. Not an untouched survey or
unseen raw dataset, no threshold/extent tuning after results.
"""
import pathlib,json,hashlib,numpy as np
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
p=D/'lidar_left_palace_facade_cp96_native_open.npz';assert sha(p)=='c93f93ff33854cd4ec4e3f889d638d4433ed6a9cad3441d452c5b8b6ea5b8d7a'
j=D/'left_palace_mns_tier_fit_cp91.json';assert sha(j)=='1925a80e59b14163f6148675850759c0d86b34fc4134f58793c28383ce876b68'
orig=F/'left_palace_cornice_original_gate_cp96.json';prior=json.load(open(orig));assert prior['original_frozen_source_gate_pass'] is False and prior['train']==120 and prior['held']==21
Q=np.load(p);v=Q['local_xyz_m'];cl=Q['classification'];z=v[:,2]
A=np.array([-423.273,415.303]);B=np.array([[.713898831883992,-.7002488542187496],[.7002488542187496,.713898831883992]])
s,c=((v[:,:2]-A)@B.T).T;front=(np.array(json.load(open(j))['source_polygon_world_xy_m'])[44:62]-A)@B.T;lo,hi=front[0,1],front[-1,1];dr=s-np.interp(c,front[:,1],front[:,0])
m=(c>=lo)&(c<=hi)&(z>=48.65)&(z<=49.35)&np.isin(cl,[1,6])&(dr>=0)&(dr<=2.5)
H=(np.floor((c+60)/.5).astype(int)*13+np.floor(dr/.5).astype(int)*19)%5==0
end=m&(c>=lo+14);train=m&~H&~end;held0=m&H;held1=end
# Old held blocks entirely independent of refit; every end sample held.
assert m.sum()==141 and train.sum()==106 and held0.sum()==21 and held1.sum()==14 and not np.any(train&(held0|held1))and not np.any(held0&held1)
X=np.c_[np.ones(len(c)),c-(lo+hi)/2,dr-1];co=np.linalg.lstsq(X[train],z[train],rcond=None)[0]
def stats(mask):
 e=abs(X[mask]@co-z[mask]);return {'n':int(mask.sum()),'abs_residual_median_m':float(np.median(e)),'abs_residual_p90_m':float(np.quantile(e,.9)),'abs_residual_max_m':float(e.max())}
a=stats(held0);b=stats(held1);joint=stats(held0|held1)
rows=[]
for i,x in enumerate(np.arange(lo,hi,2)):
 y=min(x+2,hi);seg=(c>=x)&(c<y);tr=train&seg;he=(held0|held1)&seg
 rows.append({'sector':i,'cross_interval_m':[float(x),float(y)],'train':int(tr.sum()),'held':int(he.sum()),'source_offset_training_min_max_m':[float(dr[tr].min()),float(dr[tr].max())]if tr.any()else[],'held_source_offset_min_max_m':[float(dr[he].min()),float(dr[he].max())]if he.any()else[],'held_residual':stats(he),'pass':bool((tr.sum()>=3 and he.sum()>=1)if i<7 else(tr.sum()==0 and he.sum()==14))})
ok=all(q['pass']for q in rows)and a['abs_residual_p90_m']<.18 and b['abs_residual_p90_m']<.18 and joint['abs_residual_p90_m']<.18
# Archive actual measured source targets and frozen fit; no geometry.
probes=[]
for i in np.flatnonzero(held0|held1):
 probes.append({'source_index':int(i),'source_xyz_m':v[i].tolist(),'cross_m':float(c[i]),'outward_station_offset_m':float(dr[i]),'plane_predicted_z_rel_m':float(X[i]@co),'source_z_abs_error_m':float(abs(X[i]@co-z[i])),'split':'whole_end_sector'if held1[i]else'original_block_held'})
O={'prior_CP96_original_gate_sha256':sha(orig),'native_source_sha256':sha(p),'original_source_band_unchanged':[48.65,49.35],'original_offset_band_unchanged':[0,2.5],'original_cross_extent_m':[float(lo),float(hi)],'train':int(train.sum()),'original_block_held':a,'whole_end_sector_held':b,'all_held':joint,'source_plane_coef_z_center_dr1':co.tolist(),'source_sector_diagnostics':rows,'predeclared_distinct_gate_pass':bool(ok),'actual_independent_refit_source_probes':probes,'limits':'Distinct whole-last-sector holdout CP97, not previously unseen dataset, original end returns observed in CP96 training. All14 final sector returns excluded from refit; prior21 original held maintained. Same p90<.18m for original blocks, whole-end and joint. No geometry output, no exact lower profile/ornament or independent survey claim.'}
(F/'left_palace_cornice_whole_sector_cp97.json').write_text(json.dumps(O,indent=2)+'\n');print(json.dumps(O,indent=2))
