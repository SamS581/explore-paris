"""Cross-check municipal tree species/height/circumference and actual LiDAR canopy.
No inferred complete crown where the source is insufficient; retain source-only high-vegetation voxels.
"""
import pathlib,json,gzip,math,statistics
import numpy as np
from scipy.spatial import cKDTree
from acquire_terrain import to_xy
ROOT=pathlib.Path(__file__).resolve().parents[1]
M=json.load(gzip.open(ROOT/'data/paris_tree_inventory_cp5_odbl.json.gz','rt'));D=np.load(ROOT/'data/lidar_trocadero_crop_cp5_05m_open.npz');P=D['local_xyz_m'];C=D['classification'];G=P[C==2];V=P[C==5]
B=(float(G[:,0].min()),float(G[:,1].min()),float(G[:,0].max()),float(G[:,1].max()))
trees=[]
for r in M['records']:
 h=r.get('hauteurenm')or 0;c=r.get('circonferenceencm')or 0;p=r.get('geo_point_2d')
 if not p or h<=0 or c<=0:continue
 x,y=to_xy(p['lon'],p['lat'])
 if not(B[0]-10<=x<=B[2]+10 and B[1]-10<=y<=B[3]+10):continue
 trees.append({'idbase':r['idbase'],'xy_m':[x,y],'genus':r['genre'],'species':r['espece'],'inventory_height_m':h,'inventory_trunk_circumference_cm':c,'within_crop':B[0]<=x<=B[2]and B[1]<=y<=B[3]})
tp=np.array([r['xy_m']for r in trees]);assign=cKDTree(tp);d,i=assign.query(V[:,:2]);ground=cKDTree(G[:,:2]);assigned=np.zeros(len(V),dtype=bool)
result=[]
for j,r in enumerate(trees):
 x,y=r['xy_m'];height=r['inventory_height_m'];d0,ix=ground.query([x,y],k=min(8,len(G)));z=float(np.median(G[ix,2]));r['ground_z_from_nearest_classified_points_m']=z;r['ground_nearest_distance_m']=float(d0[0])
 limit=min(8,max(2,height*.47));mask=(i==j)&(d<=limit)&(V[:,2]>z+1.0)
 q=V[mask];r['assigned_high_vegetation_points']=len(q)
 if len(q)>=20:
  lo,hi=np.quantile(q,[.05,.95],axis=0);top=float(np.quantile(q[:,2],.98)-z);rad=np.maximum((hi[:2]-lo[:2])*.5,.35)
  r['canopy_measured_05_95_bbox_m']=[lo.tolist(),hi.tolist()];r['canopy_top_above_near_ground_m']=top;r['measured_horizontal_radii_m']=rad.tolist();r['crown_offset_xy_m']=(.5*(lo[:2]+hi[:2])-np.array([x,y])).tolist()
  r['canopy_qualified']=(.40*height<=top<=1.7*height and float(d0[0])<2 and float(np.linalg.norm(r['crown_offset_xy_m']))<limit)
 else:r['canopy_qualified']=False
 if r['within_crop']:
  result.append(r)
  # only qualified measured shape inventory assignment removes source points from unassigned source voxels.
  if r['canopy_qualified']:assigned|=mask
# Unassigned points retain their measured locations as occupied 0.65m voxel
# envelopes. No synthetic fill of unknown canopy interiors or underside.
U=V[~assigned];keys=np.floor(U/.65).astype(int);order=np.lexsort((keys[:,2],keys[:,1],keys[:,0]));keys=keys[order];U=U[order];breaks=np.r_[0,1+np.where(np.any(keys[1:]!=keys[:-1],axis=1))[0],len(keys)]
vox=[]
for a,b in zip(breaks,breaks[1:]):
 q=U[a:b];vox.append({'center':np.median(q,axis=0).tolist(),'support':len(q)})
out={'sources':'City tree inventory ODbL; IGN LiDAR HD Licence Ouverte2.0 measured high vegetation source, separate records retained','crop_xy_m':B,'within_crop_tree_count':len(result),'qualified_measured_canopies':sum(r['canopy_qualified']for r in result),'trees':result,'unassigned_high_veg_points':len(U),'unassigned_source_voxel_count':len(vox),'unassigned_source_voxels':vox,'limits':'Nearest spatial assignment is provisional across 2023 scan and current city inventory. Canopy envelopes inferred from observed quantiles, not exact individual branches/species proof. Unassigned voxel envelopes preserve observed locations; no extrapolation of unobserved underside.'}
(ROOT/'data'/'measured_vegetation_pilot_cp5.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
print('actual municipal trees',len(result),'qualified source canopies',out['qualified_measured_canopies'],'unassigned points',len(U),'voxels',len(vox))
for r in result:print(r['genus'],r['species'],r['inventory_height_m'],r['assigned_high_vegetation_points'],round(r.get('canopy_top_above_near_ground_m',0),2),r['canopy_qualified'])
