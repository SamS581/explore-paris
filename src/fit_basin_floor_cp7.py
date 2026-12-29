"""Actual low basin floor patches versus overlapping higher apron.
Water level itself is inferred, not claimed measured (March 2023 LiDAR)."""
import pathlib,json
import numpy as np
from scipy.spatial import Delaunay
from shapely.geometry import Polygon,box
from shapely.ops import triangulate
import shapely
import terrace_cp2 as t
ROOT=pathlib.Path(__file__).resolve().parents[1]
D=np.load(ROOT/'data/lidar_trocadero_crop_cp5_05m_open.npz');P=D['local_xyz_m'].astype(float);cl=D['classification'];s,c=((P[:,:2]-t.A)@np.array([t.U,t.V]).T).T;z=P[:,2]
ground=np.load(ROOT/'data/lidar_ground_mesh_cp5_05m.npz')['vertices'];crop=box(float(ground[:,0].min()-.02),float(ground[:,1].min()-.02),float(ground[:,0].max()+.02),float(ground[:,1].max()+.02))
rng=np.random.default_rng(7017);vertices=[];faces=[];proof=[];fallback=[]
# Main basin lower head zones only; remaining inferred water outside actual
# measured crop preserved from prior geometry. No source apron raised/submerged.
ring=t.BASIN_PLANES[0]['ring_m'];ring2=t.BASIN_PLANES[1]['ring_m']
m=shapely.contains_xy(Polygon(ring).union(Polygon(ring2)),P[:,0],P[:,1])&(cl==2)
for name,rough in [('upper_low_floor',7.8),('lower_low_floor',5.4)]:
 I=np.flatnonzero(m&(abs(z-rough)<.24))
 a=rng.permutation(I);held,train=a[:len(I)//5],a[len(I)//5:]
 assert len(train)>30 and len(held)>8
 center=float(np.median(z[train]));err=np.abs(z[held]-center);assert np.median(err)<.12
 surface=center+.12 # Explicit shallow still-water inference, not measured level.
 xy=P[train,:2];_,ix=np.unique(np.round(xy/.08).astype(int),axis=0,return_index=True);xy=xy[ix];tri=Delaunay(xy);F=tri.simplices;Q=xy[F];L=np.linalg.norm(np.roll(Q,-1,axis=1)-Q,axis=2);d1=Q[:,1]-Q[:,0];d2=Q[:,2]-Q[:,0];area=.5*abs(d1[:,0]*d2[:,1]-d1[:,1]*d2[:,0])
 ok=(L.max(1)<1.05)&(area>.002);inside=tri.find_simplex(P[held,:2]);heldsupport=(inside>=0)&ok[np.maximum(inside,0)]
 assert heldsupport.mean()>.55
 # Do not span any observed higher apron vertices or unobserved long edge.
 offset=len(vertices);vertices.extend(np.column_stack([xy,np.full(len(xy),surface)]));faces.extend((F[ok]+offset).tolist())
 proof.append({'name':name,'training_floor_returns':len(train),'reserved_floor_returns':len(held),'actual_floor_rel_z_m':center,'held_median_abs_floor_z_m':float(np.median(err)),'held_supported_fraction':float(heldsupport.mean()),'inferred_water_z_m':surface,'supported_candidate_area_m2':float(area[ok].sum()),'source_surface_triangles':int(ok.sum())})
# Clipping the old inferred head-basin planes exactly to measured crop exterior,
# including perimeter walls only outside measured region, leaves source apron untouched.
for p in t.BASIN_PLANES:
 P0=Polygon(p['ring_m'])
 if p['source']!='way/79738429' or p.get('station_interval_m',[88])[0]>=88:
  continue
 outside=P0.difference(crop);z0=p['level_rel_m'];ts=[]
 for tri in triangulate(outside):
  if outside.covers(tri):ts.append([list(q)for q in list(tri.exterior.coords)[:3]])
 fallback.append({'station_interval_m':p['station_interval_m'],'water_z_m':z0,'triangles_xy':ts,'outside_area_m2':float(outside.area)})
np.savez_compressed(ROOT/'data/measured_basin_floor_cp7.npz',vertices=np.array(vertices,dtype=np.float32),faces=np.array(faces,dtype=np.int32))
(ROOT/'data'/'basin_exterior_fallback_cp7.json').write_text(json.dumps(fallback,indent=2)+'\n')
result={'source':'IGN LiDAR HD 0.5m classified ground, bounded 2023 crop; OSM mapped basin outline only defines search and exterior fallback','crop_bbox':list(crop.bounds),'floor_patches':proof,'high_apron_rel_m_median':float(np.median(z[m&(abs(z-9.7)<.3)])),'fallback_exterior_area_m2':sum(x['outside_area_m2']for x in fallback),'limits':'LiDAR captures actual low floor-like elevation strata, not necessarily liquid surface. The shallow water level is an explicitly inferred visualization. Ground classification and mapped polygon may include adjacent dry paving; no water is drawn over high apron or unsupported measured-crop areas. Prior inferred exterior still needs independent source.'}
(ROOT/'proof/basin_floor_fit_cp7.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
