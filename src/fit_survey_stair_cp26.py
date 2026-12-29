"""Exact municipal 12 step-detail lines / 11 tread slabs with independently
held cross-width LiDAR blocks. New step heights inferred from measured ground
returns; no copied imagery. Do not fit or flatten adjacent regions."""
import json,gzip,pathlib,numpy as np
from acquire_terrain import to_xy
import terrace_cp2 as T
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';P=R/'proof'
records=json.load(gzip.open(D/'cluster_survey_building_details_cp22.json.gz','rt'))['records']
ids=[14739080,13980268,14413332,14720339,13015830,13931257,14117918,14858598,14697849,13346389,14269439,13685673]
edges=[]
for i in ids:
 r=next(q for q in records if q['objectid']==i);assert r['lib_level']=='DETAIL DE BATI' and r['geo_shape']['geometry']['type']=='LineString'
 xy=np.array([to_xy(*p[:2])for p in r['geo_shape']['geometry']['coordinates']]);assert xy.shape==(2,2)
 sc=np.array([T.station(p)for p in xy]);ix=np.argsort(sc[:,1]);edges.append((xy[ix],sc[ix]))
edges=np.array([e[0] for e in edges]);sc=np.array([e[1] for e in edges]) if False else np.array([[T.station(p) for p in e]for e in edges])
assert np.all(np.diff(sc[:,:,0],axis=0)>.39) and np.all(np.diff(sc[:,:,0],axis=0)<.41)
A=np.load(D/'lidar_trocadero_crop_cp5_05m_open.npz');g=A['local_xyz_m'][A['classification']==2].astype(float);st,cr=((g[:,:2]-np.array(T.A))@np.array([T.U,T.V]).T).T
# Split cross width in 1m blocks; every 4th block reserved, all z from unheld fit.
held=((np.floor((cr+14.06)/1.)).astype(int)%4)==1
verts=[];faces=[];fits=[]
for i in range(11):
 a,b=sc[i],sc[i+1]
 t0=(st-(a[0,0]+(cr-a[0,1])/(a[1,1]-a[0,1])*(a[1,0]-a[0,0])))
 t1=((b[0,0]+(cr-b[0,1])/(b[1,1]-b[0,1])*(b[1,0]-b[0,0]))-st)
 # Avoid step edge returns for actual horizontal treads; 0.07 m margins.
 inside=(cr>max(a[0,1],b[0,1])+.25)&(cr<min(a[1,1],b[1,1])-.25)&(t0>.07)&(t1>.07)
 tr=inside&~held;te=inside&held
 assert tr.sum()>30 and te.sum()>10
 # robust plane along width only (no ramp in tread direction), 2cm datum noise.
 X=np.stack([np.ones(tr.sum()),cr[tr]],axis=1);z=g[tr,2];coef=np.linalg.lstsq(X,z,rcond=None)[0];res=z-X@coef;good=abs(res-np.median(res))<.10
 coef=np.linalg.lstsq(X[good],z[good],rcond=None)[0]
 hz=coef[0]+coef[1]*cr[te];err=abs(hz-g[te,2]);allerr=abs(coef[0]+coef[1]*cr[inside]-g[inside,2])
 pts=np.array([edges[i,0],edges[i+1,0],edges[i+1,1],edges[i,1]])
 xycr=np.array([T.station(p)[1]for p in pts]);vv=np.column_stack([pts,coef[0]+coef[1]*xycr]);base=len(verts);verts.extend(vv);faces.append([base,base+1,base+2,base+3])
 fits.append({'index':i,'source_edges':[ids[i],ids[i+1]],'train':int(tr.sum()),'held':int(te.sum()),'retained_train':int(good.sum()),'z_intercept_m':float(coef[0]),'cross_slope':float(coef[1]),'held_median_abs_m':float(np.median(err)),'held_p90_abs_m':float(np.quantile(err,.90)),'all_tread_interior_p90_m':float(np.quantile(allerr,.9)),'tread_vertices_m':vv.tolist()})
 # Internal vertical faces connect physically bounded two tread levels.
 if i:
  faces.append([base-3,base,base+3,base-2])
verts=np.array(verts);faces=np.array(faces,int);h=np.array([q['z_intercept_m']for q in fits]);ris=-np.diff(h)
outline=np.array([edges[0,0],edges[-1,0],edges[-1,1],edges[0,1]])
print('riser m',np.round(ris,3),'median held p90',np.median([q['held_p90_abs_m']for q in fits]))
for q in fits:print(q['index'],q['train'],q['held'],round(q['z_intercept_m'],3),round(q['cross_slope'],4),round(q['held_median_abs_m'],3),round(q['held_p90_abs_m'],3))
assert np.all((ris>.07)&(ris<.20)),ris
assert all(q['held_p90_abs_m']<.12 and abs(q['cross_slope'])<.02 for q in fits)
np.savez_compressed(D/'mapped_lower_stair_cp26.npz',vertices=verts,faces=faces,outline_xy_m=outline,edge_xy_m=edges)
j={'plan_source_ids':ids,'source_step_designation':'independently mapped DETAIL DE BATI parallel strips, polygon and direction arrow; tread interpretation supported by measured descending grades','line_count':len(edges),'tread_count':len(fits),'source_width_m':float(np.mean(np.linalg.norm(edges[:,1]-edges[:,0],axis=1))),'mean_tread_depth_m':float(np.mean(np.diff(sc[:,:,0],axis=0))),'interior_riser_range_m':[float(ris.min()),float(ris.max())],'training_points':sum(q['train']for q in fits),'heldout_points':sum(q['held']for q in fits),'fits':fits,'outline_xy_m':outline.tolist(),'limits':'Independent spatial held LiDAR block estimates, not direct measured riser faces/precise construction survey. The same source contributed to prior TIN. Fit only treads between mapped line extents and keep adjacent unknown walls; no unobserved rail or steps elsewhere inferred.'}
(P/'mapped_lower_stair_fit_cp26.json').write_text(json.dumps(j,indent=2)+'\n')
