"""Source-only semantic check for an implausible floating unassigned class5
cluster. Independent open orthophoto + map labels and aerial documentary
context; source occupancy must remain separately available. No vegetation
removal in measured data, only omit the uncertain visual leaf blobs.
"""
import gzip,json,pathlib,numpy as np
from PIL import Image
from acquire_terrain import to_xy
import terrace_cp2 as T
ROOT=pathlib.Path(__file__).resolve().parents[1];D=ROOT/'data';F=ROOT/'proof'
S=json.load(gzip.open(D/'measured_vegetation_pilot_cp5.json.gz','rt'))['unassigned_source_voxels'];V=np.array([r['center']for r in S]);a=np.array([-389.28,394.34]);d=-a/np.linalg.norm(a);n=np.array([-d[1],d[0]])
st=(V[:,:2]-a)@d;cr=(V[:,:2]-a)@n;mask=(st>1)&(st<50)&(abs(cr)<8);idx=np.flatnonzero(mask);q=V[mask]
sc=(q[:,:2]-T.A)@np.array([T.U,T.V]).T
im=np.asarray(Image.open(ROOT/'references/central_cluster_ign_ortho_cp22.jpg')).astype(float);px=np.clip(np.round((q[:,0]+384)/24*480).astype(int),0,479);py=np.clip(np.round((392-q[:,1])/27*540).astype(int),0,539);rgb=im[py,px,:3];green=(rgb[:,1]>rgb[:,0]+5)&(rgb[:,1]>rgb[:,2]+5)
labels=[]
for r in json.load(gzip.open(D/'cluster_survey_altitudes_cp22.json.gz','rt'))['records']:
 p=r['geo_point_2d'];s,c=T.station(to_xy(p['lon'],p['lat']));z=r['altitude_en_metre']-33.88
 if 54<s<70 and 4<c<12:labels.append({'id':r['id'],'station_cross_m':[s,c],'source_rel_elevation_m':z})
# Explicitly identify mapped basin near source cluster; not all points within
# the water outline, and no inferred water level/structure from photo.
from shapely.geometry import Point,Polygon
basins=[]
for r in T.BASIN_PLANES:
 poly=Polygon(r['ring_m'])
 if poly.is_valid:
  k=sum(poly.intersects(Point(p))for p in q[:,:2])
  if k:basins.append({'source':r['source'],'cluster_voxels_within_polygon':k})
j={'diagnostic_cluster_voxels':len(q),'retained_source_voxel_indices':idx.tolist(),'station_cross_bounds_m':[sc.min(0).tolist(),sc.max(0).tolist()],'source_xyz_bounds_m':[q.min(0).tolist(),q.max(0).tolist()],'orthophoto_sample_rgb_median':np.median(rgb,axis=0).tolist(),'illustrative_green_excess_count':int(green.sum()),'illustrative_green_excess_rule':'G exceeds both R/B by >5 RGB8 (not a validated vegetation classifier)','adjacent_municipal_source_labels':labels,'mapped_basin_overlap':basins,'documentary_context':'Independent 2016 Ibex73 CC BY-SA4 elevated view shows central paved/head fountain area with no matching tall tree; IGN open orthophoto shows linear dark structure/paving not foliage, acquisition date unverified. Sufficient to reject synthetic green blobs; not enough to resolve exact structure, season, stairs or transient event identity. Source labels nearly level and basin adjacency contradict stair-flight interpretation; no inferred descending stair build.','scope':'Omit only uncertain visual leaf blobs in this bounded region in experimental coherent view. Preserve original raw classified LiDAR and all source indices; not a deletion or claim class5 data invalid. No new surface/unsupported opaque fill.'}
(F/'central_cluster_semantic_cp22.json').write_text(json.dumps(j,indent=2)+'\n');print(json.dumps({k:v for k,v in j.items()if k!='retained_source_voxel_indices'},indent=2))
