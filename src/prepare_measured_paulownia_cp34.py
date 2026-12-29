"""Only the three actual CP33 visible-source matched Paulownia trees.
Reconstruct same training association and preserve source occupied voxels as
crown anchors; no unassigned vegetation or floating ellipsoid. Use independent
spatial heldout occupancy-nearest distances, not as-built leaf accuracy."""
import json,gzip,pathlib,numpy as np
from scipy.spatial import cKDTree
from acquire_terrain import to_xy
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';P=R/'proof'
S=json.load(open(P/'actual_crown_association_cp33.json'))['selected']
A=np.load(D/'lidar_fountain_crop_cp8_05m_open.npz');V=A['local_xyz_m'][A['classification']==5].astype(float);G=A['local_xyz_m'][A['classification']==2].astype(float);GT=cKDTree(G[:,:2])
I=json.load(gzip.open(D/'paris_tree_inventory_cp5_odbl.json.gz','rt'))['records'];M=[r for r in I if r.get('geo_point_2d') and(r.get('hauteurenm')or 0)>0 and(r.get('circonferenceencm')or 0)>0];p=np.array([to_xy(r['geo_point_2d']['lon'],r['geo_point_2d']['lat'])for r in M]);nd,ni=cKDTree(p).query(V[:,:2],k=2)
out=[];anchors=[]
for r in S:
 i=next(i for i,q in enumerate(M)if q['idbase']==r['municipal_id']);x,y=p[i];h=r['source_height_m'];gd,gi=GT.query([x,y],k=8);z=float(np.median(G[gi,2]));limit=min(8,max(1.5,h*.47));mask=(ni[:,0]==i)&(nd[:,0]<limit)&(nd[:,1]-nd[:,0]>.25)&(V[:,2]>z+.7)&(V[:,2]<z+h*1.5);q=V[mask]
 cells=np.floor(q[:,:2]/.7).astype(int);held=(cells[:,0]+3*cells[:,1])%4==0;t=q[~held];HH=q[held];assert len(t)==r['train_points']and len(HH)==r['spatial_held_points']
 # Fit leaf-spray anchors from direct training occupancy only; original
 # observed neighborhood shape, not inferred uniform hull.
 vox=.68 if h>=10 else .52;key=np.floor(t/vox).astype(int);u,j=np.unique(key,axis=0,return_inverse=True);center=np.array([np.median(t[j==k],0)for k in range(len(u))]);counts=np.bincount(j)
 assert len(center)<1000
 dist=cKDTree(center).query(HH)[0];coverage=float(np.mean(dist<=.85))
 assert coverage>.86,(r['municipal_id'],coverage)
 # Exclude clearly sparse outlier anchors beyond original 05/95 envelope by
 # >0.7m; report source points retained and held distance after this gate.
 lo,hi=np.array(r['canopy_05_95_bounds_m']);outside=np.maximum(np.maximum(lo-center,center-hi),0);ok=np.linalg.norm(outside,axis=1)<.75;center=center[ok];counts=counts[ok]
 dist=cKDTree(center).query(HH)[0];coverage=float(np.mean(dist<=.85));assert coverage>.84
 # Model cards may extend beyond observed cores only to 0.65m source envelope
 # allowance; measured source top robust 98th percentile gives visual max.
 k=len(anchors);anchors.extend(center.tolist())
 rec={**r,'source_anchor_start':k,'source_anchor_count':len(center),'source_anchor_voxel_m':vox,'source_anchor_point_support':counts.tolist(),'held_distance_median_m':float(np.median(dist)),'held_distance_p90_m':float(np.quantile(dist,.9)),'held_fraction_within_.85m':coverage,'source_top_world_m':z+r['canopy_top_above_source_ground_m'],'measured_card_envelope_expansion_m':.65,'source_trunk_radius_assumed_1.3m_m':r['source_circumference_cm']/(200*np.pi)}
 out.append(rec)
np.savez_compressed(D/'measured_paulownia_anchors_cp34.npz',anchors_xyz_m=np.array(anchors))
j={'source_cp33_commit':'c9cf76680686bb82ebe6beced390993039db861b','tree_count':len(out),'training_anchor_total':len(anchors),'records':out,'limits':'Three actual visually matched Paulownia only. Observed class5 source anchors and independently spatial withheld canopy distance metrics, same flight not exact physical leaf scans or current individual species shape. Original branched woody structure and leaf cards remain modeled. No other five-qualified tree replaced.'}
(P/'measured_paulownia_anchors_cp34.json').write_text(json.dumps(j,indent=2)+'\n')
for q in out:print(q['municipal_id'],q['source_anchor_count'],q['spatial_held_points'],q['held_fraction_within_.85m'],q['held_distance_p90_m'])
