"""Actual mapped ornamental positions and source-conditioned supporting
grade. Temporary roof hides 2023 canopy; no direct measured shrub claim."""
import pathlib,json,gzip
import numpy as np
from scipy.spatial import Delaunay,cKDTree
import terrace_cp2 as t
ROOT=pathlib.Path(__file__).resolve().parents[1]
p=ROOT/'data/osm_extract_odbl.json';G=json.load(open(p))if p.exists()else json.load(gzip.open(str(p)+'.gz','rt'))
R=json.load(open(ROOT/'proof/joined_ground_fit_cp8.json'))['crop_rectangles_scene_xy_m']
trees=[r for r in G['trees']if r['height_m']==2.0 and r['height_basis']=='OSM height' and any(q[0]<=r['xy_m'][0]<=q[2]and q[1]<=r['xy_m'][1]<=q[3]for q in R)]
assert len(trees)==24
M=np.load(ROOT/'data/lidar_joined_ground_cp8.npz');V=M['vertices'].astype(float);F=np.vstack([M['faces'],np.load(ROOT/'data/adaptive_ground_gap_faces_cp9.npz')['faces']]);valid={tuple(q)for q in np.sort(F,axis=1)};tri=Delaunay(V[:,:2]);tree=cKDTree(V[:,:2])
Q=np.load(ROOT/'data/fountain_side_fallback_cp8.npz');FV=Q['vertices'].astype(float);FF=Q['faces'];p=FV[FF]
def fallback_at(xy):
 # Existing CP8 side fallback exact triangle barycentric, no new geometry.
 m=(p[:,:,0].min(1)<=xy[0])&(p[:,:,0].max(1)>=xy[0])&(p[:,:,1].min(1)<=xy[1])&(p[:,:,1].max(1)>=xy[1])
 for i in np.flatnonzero(m):
  a=np.column_stack([p[i,:,:2],np.ones(3)]).T
  if abs(np.linalg.det(a))<1e-10:continue
  w=np.linalg.solve(a,np.r_[xy,1.])
  if np.min(w)>=-1e-6:return float(w@p[i,:,2])
 return None
T=json.load(open(ROOT/'data/terrain_ign_open.json'));DET=json.load(open(ROOT/'data/terrain_detail_ign_open.json'));datum=T['anchors']['tower']['elevation_m']
def grid(p,Q):
 x,y=p;d=Q['step_m'];nx,ny=Q['nx'],Q['ny'];a=(x-Q['x0'])/d;b=(y-Q['y0'])/d
 if not(0<=a<=nx-1 and 0<=b<=ny-1):return None
 i,j=min(nx-2,int(a)),min(ny-2,int(b));u,v=a-i,b-j;Z=Q['z_m'];return ((1-u)*(1-v)*Z[j*nx+i]+u*(1-v)*Z[j*nx+i+1]+(1-u)*v*Z[(j+1)*nx+i]+u*v*Z[(j+1)*nx+i+1])-datum
def prior(p):
 q=grid(p,T);q=t.ground_detail(p,q);d=grid(p,DET)
 if d is None:return q
 n,m=DET['nx'],DET['ny'];k=DET['step_m'];a=(p[0]-DET['x0'])/k;b=(p[1]-DET['y0'])/k;w=min(1,min(a,b,n-1-a,m-1-b)/2)
 return q*(1-w)+d*w
out=[]
for r in trees:
 xy=np.asarray(r['xy_m']);i=tri.find_simplex(xy);z=None;basis=None
 if i>=0 and tuple(sorted(tri.simplices[i]))in valid:
  a=tri.transform[i,:2]@(xy-tri.transform[i,2]);w=np.r_[a,1-a.sum()];z=float(w@V[tri.simplices[i],2]);basis='actual source ground or spatially validated same-level gap'
 if z is None:
  z=fallback_at(xy)
  if z is not None:basis='explicit earlier IGN side-grade fallback surface (unmeasured)'
 if z is None:
  z=prior(xy);basis='earlier IGN elevation at mapped tree position (inferred surface)'
 d,_=tree.query(xy);station,cross=t.station(xy)
 out.append({'source':r['source'],'xy_m':r['xy_m'],'height_osm_m':r['height_m'],'station_cross_m':[station,cross],'ground_rel_m':z,'ground_basis':basis,'nearest_actual_ground_vertex_m':float(d),'crown_radius_m_inferred':.61})
# Official source describes clipped conical yews. OSM height tag and actual
# map rows, not LiDAR canopy, justify exact placement and approximate shape.
left=sorted([r['station_cross_m'][0]for r in out if r['station_cross_m'][1]<0]);right=sorted([r['station_cross_m'][0]for r in out if r['station_cross_m'][1]>0])
proof={'source':'OSM mapped tree points and explicit 2m height, ODbL; Ville de Paris garden official source describes cone-clipped yews','official_reference':'https://www.paris.fr/lieux/jardins-du-trocadero-1789','source_photo_context':'https://commons.wikimedia.org/wiki/File:Eiffel_tower_from_trocadero.jpg (NonOmnisMoriar, CC BY-SA 3.0, no pixels used)','trees':out,'left_count':len(left),'right_count':len(right),'left_median_spacing_m':float(np.median(np.diff(left))),'right_median_spacing_m':float(np.median(np.diff(right))),'actual_source_canopy_claim':False,'limits':'Temporary March 2023 enclosure obscures actual crown returns in rows. OSM positions and stated height used, 0.61m inferred generic cone radius, seasonal original leaf/needle detail; actual individual yew species/shape unverified. Source or prior grade provenance recorded per base.'}
(ROOT/'data'/'mapped_fountain_yews_cp15.json').write_text(json.dumps(proof,indent=2)+'\n')
print('yews',len(out),'spacing',proof['left_median_spacing_m'],proof['right_median_spacing_m'])
from collections import Counter
print(Counter(q['ground_basis']for q in out))
