"""Post-actual CP34 source check, only executed after scene audit exists.
Verifies the surviving modeled spray anchors against identical held source
points, not rendered-photo error or specific leaf surface correspondence."""
import json,gzip,pathlib,numpy as np
from scipy.spatial import cKDTree
from acquire_terrain import to_xy
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';P=R/'proof'
a=json.load(open(P/'scene_audit_cp34.json'));S=a['isolated_measured_paulownia_cp34']['source_anchor_fit']['records'];Q={q['source_municipal_id']:q for q in a['isolated_measured_paulownia_cp34']['actual_model_audit']['actual_replacements']};A=np.load(D/'lidar_fountain_crop_cp8_05m_open.npz');V=A['local_xyz_m'][A['classification']==5].astype(float);G=A['local_xyz_m'][A['classification']==2].astype(float);GT=cKDTree(G[:,:2])
I=json.load(gzip.open(D/'paris_tree_inventory_cp5_odbl.json.gz','rt'))['records'];M=[r for r in I if r.get('geo_point_2d') and(r.get('hauteurenm')or 0)>0 and(r.get('circonferenceencm')or 0)>0];p=np.array([to_xy(r['geo_point_2d']['lon'],r['geo_point_2d']['lat'])for r in M]);nd,ni=cKDTree(p).query(V[:,:2],k=2);PAX=np.load(D/'measured_paulownia_anchors_cp34.npz')['anchors_xyz_m']
out=[]
for r in S:
 idx=next(i for i,q in enumerate(M)if q['idbase']==r['municipal_id']);x,y=p[idx];h=r['source_height_m'];gd,gi=GT.query([x,y],k=8);z=float(np.median(G[gi,2]));limit=min(8,max(1.5,h*.47));mask=(ni[:,0]==idx)&(nd[:,0]<limit)&(nd[:,1]-nd[:,0]>.25)&(V[:,2]>z+.7)&(V[:,2]<z+h*1.5);v=V[mask]
 cells=np.floor(v[:,:2]/.7).astype(int);held=(cells[:,0]+3*cells[:,1])%4==0;Hq=v[held];assert len(Hq)==r['spatial_held_points']
 q=Q[r['municipal_id']];a0=r['source_anchor_start'];allp=PAX[a0:a0+r['source_anchor_count']];active=allp[np.array(q['active_anchor_indices'],int)]
 dist=cKDTree(np.array(q['actual_card_centers_m'])).query(Hq)[0];cov=float(np.mean(dist<=.85));assert cov>.84
 out.append({'municipal_id':r['municipal_id'],'active_source_anchors':len(active),'candidate_source_anchors':len(allp),'held_source_points':len(Hq),'actual_active_anchor_held_fraction_within_.85m':cov,'median_distance_m':float(np.median(dist)),'p90_distance_m':float(np.quantile(dist,.9)),'root_height_difference_from_local_source_m':q['actual_ground_support_m']-r['source_ground_z_m'],'old_actual_synthetic_component_top_minus_source_98pct_top_m':r['matched_synthetic_top_minus_source_top_m'],'new_modeled_leaf_bounds_top_minus_source_98pct_top_m':q['modeled_leaf_bounds_m'][1][2]-r['source_top_world_m'],'actual_cards':q['cards'],'inward_fallback_count':len(q['inward_fallback_shifts_m']),'max_fallback_shift_m':max(q['inward_fallback_shifts_m'],default=0),'limits':'Occupied source anchor proximity and modeled canopy envelope only; not a validation of exact individual leaves or independent photo similarity.'})
(P/'actual_paulownia_source_validation_cp34.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
