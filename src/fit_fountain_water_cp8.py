"""Source-supported head pools plus transparently inferred continuous main
basin. Actual LiDAR floor absent under temporary event roof; never call water
surface measured. Main width constrained from observed floor at both ends."""
import pathlib,json,math
import numpy as np
from scipy.spatial import Delaunay
from shapely.geometry import Polygon
import shapely
import terrace_cp2 as t
ROOT=pathlib.Path(__file__).resolve().parents[1]
D=np.load(ROOT/'data/lidar_fountain_crop_cp8_05m_open.npz');P=D['local_xyz_m'].astype(float);cl=D['classification'];s,c=((P[:,:2]-t.A)@np.array([t.U,t.V]).T).T;z=P[:,2]
A=np.load(ROOT/'data/lidar_trocadero_crop_cp5_05m_open.npz');old=A['local_xyz_m'][A['classification']==2]
from scipy.spatial import cKDTree
# CP7 floor points were not full old holdout; no old source reintroduced into
# new source-only verification, even overlap with older known points.
new=(cl==2)&(cKDTree(old).query(P,workers=1)[0]>.005)
head=Polygon(t.BASIN_PLANES[0]['ring_m']).union(Polygon(t.BASIN_PLANES[1]['ring_m']))
m=new&shapely.contains_xy(head,P[:,0],P[:,1]);rng=np.random.default_rng(8030)
vertices=[];faces=[];records=[]
for name,rough in [('upper_floor',7.8),('lower_floor',5.4)]:
 I=np.flatnonzero(m&(abs(z-rough)<.24));a=rng.permutation(I);held,train=a[:len(I)//5],a[len(I)//5:]
 assert len(train)>150 and len(held)>35
 h=float(np.median(z[train]));err=np.abs(z[held]-h);assert np.median(err)<.13
 xy=P[train,:2];_,ix=np.unique(np.round(xy/.08).astype(int),axis=0,return_index=True);xy=xy[ix];tri=Delaunay(xy);F=tri.simplices;Q=xy[F];L=np.linalg.norm(np.roll(Q,-1,axis=1)-Q,axis=2);d1=Q[:,1]-Q[:,0];d2=Q[:,2]-Q[:,0];area=.5*abs(d1[:,0]*d2[:,1]-d1[:,1]*d2[:,0]);ok=(L.max(1)<1.05)&(area>.002);inside=tri.find_simplex(P[held,:2]);h0=(inside>=0)&ok[np.maximum(inside,0)]
 assert h0.mean()>.75
 offset=len(vertices);vertices.extend(np.column_stack([xy,np.full(len(xy),h+.12)]));faces.extend((F[ok]+offset).tolist())
 records.append({'name':name,'new_train':len(train),'new_reserved':len(held),'observed_floor_rel_z_m':h,'held_median_z_error_m':float(np.median(err)),'held_xy_support_fraction':float(h0.mean()),'projected_area_m2':float(area[ok].sum()),'water_level_rel_z_inferred':h+.12})
# Main basin visible low floor at proximal and distal ends. The central
# interval has no true floor source and remains explicitly interpreted.
poly=Polygon(t.BASIN_PLANES[2]['ring_m']);m=new&shapely.contains_xy(poly,P[:,0],P[:,1])&(z>2.65)&(z<3.45)
I=np.flatnonzero(m&(s>=88)&(s<96));a=rng.permutation(I);H,T=a[:len(I)//5],a[len(I)//5:]
glo,ghi=float(c[T].min()),float(c[T].max());prox=float(np.quantile(z[T],.5))
assert len(T)>500 and len(H)>100
# Tail visible low returns, source-conditioned narrowing; do not assume
# rectangular end past the photographed/mapped curvature.
tail=[];all_hold=[]
for st in [185.5,188.5]:
 I=np.flatnonzero(m&(abs(s-st)<1.6));a=rng.permutation(I);h,tr=a[:max(1,len(a)//5)],a[max(1,len(a)//5):]
 assert len(tr)>10
 lo,hi=float(c[tr].min()),float(c[tr].max())
 tail.append([st,lo,hi]);all_hold.extend(h.tolist())
# Continuous water plane is inferred from official 100m basin, prior bare
# earth z3.42m and dimensions corroborated by independently observed end
# floors; center span is not a measured current water bath.
stations=[88.,96.,180.]+[r[0] for r in tail]+[190.35]
left=[glo,glo,glo]+[r[1] for r in tail]+[(tail[-1][1]+tail[-1][2])/2]
right=[ghi,ghi,ghi]+[r[2] for r in tail]+[(tail[-1][1]+tail[-1][2])/2]
# Apply 0.25m source-sampling margin (not extra outer basin) except tip.
left[:-1]=[x-.25 for x in left[:-1]];right[:-1]=[x+.25 for x in right[:-1]]
ring_sc=list(zip(stations,left))+list(zip(stations[::-1],right[::-1]));ring=[t.xy(a,b)for a,b in ring_sc]
unclipped=Polygon(ring)
candidate=unclipped.intersection(poly)
assert candidate.geom_type=='Polygon'
ring=list(candidate.exterior.coords)[:-1]
# Verify held end floor points inside projected perimeter; not current water.
hidx=np.r_[H,np.array(all_hold,dtype=int)]
inferred_width_hold=float(shapely.covers(candidate,shapely.points(P[hidx,:2])).mean())
assert inferred_width_hold>.85
# Existing official bare-earth median prior, separate from observed actual end floors.
wz=t.main_level
result={'head_low_floor_patches':records,'main_inferred_surface':{'ring_xy_m':[list(x)for x in ring],'station_cross_left_right':list(zip(stations,left,right)),'width_at_proximal_train_m':ghi-glo,'proximal_training_floor_count':len(T),'proximal_reserved_floor_count':len(H),'proximal_observed_floor_median_m':prox,'tail_source_sections':tail,'total_reserved_end_points':len(hidx),'held_end_xy_within_inferred_water_perimeter_fraction':inferred_width_hold,'area_m2':float(candidate.area),'source_inferred_area_outside_osm_removed_m2':float(unclipped.difference(poly).area),'source_inferred_outline_iou_with_osm':float(unclipped.intersection(poly).area/unclipped.union(poly).area),'inferred_water_surface_rel_m':wz,'official_source':'https://cdn.paris.fr/paris/2019/07/24/7e2c20470d877e562b6b2971dd950958.pdf (Ville de Paris describes the 100m fountain)','limitations':'Central 96–180m length obscured by likely temporary elevated roof. Continuous width and level interpretation based on observed extents at ends, mapped basin and historic source; no measured central floor or water-surface claim. No source roof used.'},'limits':'Water levels inferred, not directly measured; floor sample holds are same-flight. Exact operation, fountain machinery and protected ornaments not modeled.'}
np.savez_compressed(ROOT/'data/measured_head_water_cp8.npz',vertices=np.array(vertices,dtype=np.float32),faces=np.array(faces,dtype=np.int32))
(ROOT/'data/main_water_shape_cp8.json').write_text(json.dumps(result['main_inferred_surface'],indent=2)+'\n')
(ROOT/'proof/fountain_water_fit_cp8.json').write_text(json.dumps(result,indent=2)+'\n')
print(records);print('main width',ghi-glo,'held end coverage',inferred_width_hold,'area',candidate.area,'water level inferred',wz)
