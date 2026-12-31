"""CP99 separate screen-visible crown source gate. No scene mutation.
Nearest mapped-center source occupancy is an association, not exact biology.
Spatial holdout is same-flight, not an independent acquisition.
"""
import sys,pathlib,gzip,json,hashlib,numpy as np
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
from acquire_terrain import to_xy
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
src=D/'lidar_visible_palace_crowns_cp99_native_open.npz';meta=json.load(open(D/'lidar_visible_palace_crowns_cp99_native_meta.json'))
assert sha(src)==meta['archive_sha256'] and meta['strict_transferred_bytes']<=16_000_000 and meta['bbox_epsg2154']==[647711.5,6862604.5,647752.5,6862659.0]
a=np.load(src);xy=a['local_xyz_m'][:,:2].astype(float);z=a['local_xyz_m'][:,2].astype(float);c=a['classification'];X=np.column_stack([xy,z]);assert len(X)==meta['point_count']
target=['node/3098031345','node/3098031333','node/3098031213'];gates=meta['predeclared_source_selection'];assert gates['frozen_OSM_target_ids']==target
p=D/'osm_extract_odbl.json.gz';q=D/'paris_tree_inventory_cp5_odbl.json.gz'
def gitblob(p):
 b=p.read_bytes();return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
assert gitblob(p)=='551811f6106441c385aa446c5014da8eee03f435' and gitblob(q)=='487b62896c64954b222acf7a3fa66001f1ed99b5'
O=json.load(gzip.open(p))['trees'];oxy=np.array([r['xy_m']for r in O]);I={r['source']:i for i,r in enumerate(O)}
inv=json.load(gzip.open(q))['records'];M=[r for r in inv if r.get('geo_point_2d')];mxy=np.array([to_xy(r['geo_point_2d']['lon'],r['geo_point_2d']['lat'])for r in M])
# Include all local competitors in the nearest-center Voronoi association.
# Buffered selection only for computational efficiency; any farther center
# cannot win within 8m of a target.
cmin=xy.min(0)-8;cmax=xy.max(0)+8;near=np.flatnonzero(np.all((oxy>=cmin)&(oxy<=cmax),axis=1));assert all(I[t]in near for t in target)
nearest=np.empty(len(X),int)
for k in range(0,len(X),4096):
 d=np.linalg.norm(xy[k:k+4096,None,:]-oxy[near][None,:,:],axis=2);nearest[k:k+4096]=near[np.argmin(d,axis=1)]
held=((np.floor(xy[:,0]/.75).astype(int)*13+np.floor(xy[:,1]/.75).astype(int)*19)%5)==0
results=[]
for t in target:
 i=I[t];center=oxy[i];local=xy-center;rad=np.linalg.norm(local,axis=1);qm=(nearest==i)
 gm=(c==2)&(rad<=2.5)&qm;gt=gm&~held;gh=gm&held
 issues=[];out={'osm_id':t,'osm_xy_m':center.tolist(),'osm_height_m':O[i]['height_m'],'actual_CP98_screen_hits':gates['target_actual_green_samples_by_view'][target.index(t)],'ground_train':int(gt.sum()),'ground_held':int(gh.sum())}
 if gt.sum()<8 or gh.sum()<3:
  issues.append('insufficient reserved ground source');out['failures']=issues;out['source_gate']=False;results.append(out);continue
 H=np.column_stack([np.ones(len(xy)),local]);pfit=np.linalg.lstsq(H[gt],z[gt],rcond=None)[0];assert np.isfinite(pfit).all();res=z[gh]-H[gh]@pfit;p90=float(np.quantile(abs(res),.90));out.update({'ground_plane_z0_xy_slopes':pfit.tolist(),'ground_held_p90_m':p90,'ground_train_points':X[gt].tolist(),'ground_held_points':X[gh].tolist()})
 if p90>.30:issues.append('ground held p90')
 # Fixed minimum canopy above local measured grade. Max radius and all competing mapped
 # centers constrain association; segmentation is not exact tree identity.
 h=z-H@pfit;cm=(c==5)&(rad<=8)&qm&(h>=4);ct=cm&~held;ch=cm&held
 out.update({'canopy_train':int(ct.sum()),'canopy_held':int(ch.sum())})
 if ct.sum()<30 or ch.sum()<12:issues.append('insufficient canopy source');out['failures']=issues;out['source_gate']=False;results.append(out);continue
 qh=[int(sum(ch&(local[:,0]*sx>=0)&(local[:,1]*sy>=0))) for sx,sy in ((1,1),(1,-1),(-1,1),(-1,-1))]
 if min(qh)<2:issues.append('held canopy quadrant missing')
 # Source envelope based solely on training extrema, then independently test same-flight
 # held source containment; this is an occupancy bounds check not a crown surface fit.
 mn=X[ct].min(0)-.4;mx=X[ct].max(0)+.4;outside=float(np.mean(np.any((X[ch]<mn)|(X[ch]>mx),axis=1)))
 top=float(np.quantile(h[ct],.98));topheld=float(np.quantile(h[ch],.98))
 if abs(top-O[i]['height_m'])>4 or abs(topheld-O[i]['height_m'])>4:issues.append('source height disagreement')
 if outside>.10:issues.append('held canopy outside training envelope')
 dm=np.linalg.norm(mxy-center,axis=1);k,j=np.argsort(dm)[:2];od=np.linalg.norm(oxy-mxy[k],axis=1);u,v=np.argsort(od)[:2];record=M[k];municipal=None
 if dm[k]<2 and dm[j]-dm[k]>.5 and u==i and od[v]-od[u]>.5 and 1<=(record.get('hauteurenm')or 0)<=45 and 5<=(record.get('circonferenceencm')or 0)<=800 and abs(record['hauteurenm']-O[i]['height_m'])<=4:
  municipal={'id':record['idbase'],'genus':record['genre'],'species':record['espece'],'height_m':record['hauteurenm'],'circumference_cm':record['circonferenceencm'],'distance_m':float(dm[k]),'next_margin_m':float(dm[j]-dm[k]),'mutual_margin_m':float(od[v]-od[u])}
 out.update({'held_quadrants':qh,'source_train_height_q98_m':top,'source_held_height_q98_m':topheld,'source_train_envelope_xyz_min_max_m':[mn.tolist(),mx.tolist()],'source_held_outside_fraction':outside,'source_train_canopy_xyz_m':X[ct].tolist(),'source_held_canopy_xyz_m':X[ch].tolist(),'municipal_exact_mutual_source':municipal,'nearest_municipal_distance_m':float(dm[k]),'failures':issues,'source_gate':not issues})
 results.append(out)
gate=any(r['source_gate'] for r in results)
out={'acquisition_sha256':sha(src),'native_source_epoch':meta['tile_acquisition'],'frozen_gates':gates,'results':results,'source_gate':gate,'qualified_count':sum(r['source_gate']for r in results),'limits':'Nearest mapped-center association of class5 returns, not exact crown segmentation or tree species. Same-flight blocked holdout is not separate survey. No geometry or source-exact appearance selected. Native exact trunk/ground/route and visual validation separate. CP98 rejected close objective not altered.'}
with gzip.open(F/'visible_palace_crown_source_gate_cp99.json.gz','wt')as f:json.dump(out,f,separators=(',',':'))
print('CP99 source gate',gate,[(r['osm_id'],r['source_gate'],r['failures'],r.get('ground_held_p90_m'),r.get('canopy_train'),r.get('canopy_held'),r.get('source_train_height_q98_m'),r.get('source_held_outside_fraction'))for r in results])
