"""Source-constrained right Palais pavilion roof tiers.
Uses existing valid partial IGN class6 crop; far edge explicitly documentary
inference from two open aerial roof outlines, not measured completion.
Never mirror left pavilion or reconstruct ornaments/flags.
"""
import pathlib,json,math
import numpy as np,shapely
from shapely.geometry import Polygon,box
import terrace_cp2 as T
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
source=json.load(open(D/'bdtopo_roof_pilot_cp5_open.json'));rec=next(r for r in source['measured_roof_pieces']if r['source_id']=='BATIMENT0000000245168717')
ring=np.array(rec['roof_rings_xyz_m'][0]);source_poly=Polygon([T.station(p)for p in ring[:,:2]]);assert source_poly.is_valid
L=np.load(D/'lidar_trocadero_crop_cp5_05m_open.npz');P=L['local_xyz_m'];cls=L['classification']
s0,c0=((P[:,:2]-T.A)@np.array([T.U,T.V]).T).T
m=(cls==6)&shapely.contains_xy(source_poly,s0,c0)
Q=P[m];sc=(Q[:,:2]-T.A)@np.array([T.U,T.V]).T;s,c=sc.T;z=Q[:,2]
H=((np.floor((s+100)/.5).astype(int)*13+np.floor(c/.5).astype(int)*19)%5==0)
def stat(x):
 return [float(y)for y in np.quantile(x,[.05,.5,.9,.95])]
def plane(g,name):
 A=np.column_stack([np.ones(len(s)),s+42,c-40]);tr=g&~H;he=g&H;assert tr.sum()>60 and he.sum()>10
 co=np.linalg.lstsq(A[tr],z[tr],rcond=None)[0];err=abs(A[he]@co-z[he]);return {'name':name,'train':int(tr.sum()),'held':int(he.sum()),'coeff_z_at_s_minus42_c40':co.tolist(),'held_abs_median_m':float(np.median(err)),'held_abs_p90_m':float(np.quantile(err,.9)),'held_abs_max_m':float(err.max()),'train_z_quantiles_m':stat(z[tr])}
# 61.1–61.45m low reflective deck and 61.58–62.05 perimeter rim are
# visibly distinct source height populations; no fit to roof plant/antennas.
cap=(z>=60.7)&(z<62.4)&(s>-50)&(s<-38)&(c>35)
rim=cap&(z>=61.58)&(z<=62.05)&((s<-47.9)|(s>-40.25)|(c<37.4))
deck=cap&(z<61.45)
rimstats=plane(rim,'upper measured perimeter rim');deckstats=plane(deck,'upper roof deck')
assert deckstats['held_abs_p90_m']<.11 and rimstats['held_abs_p90_m']<.13
# Derive supported three plan edges from training rim geometry, not from
# the diagonal crop limitation. The remaining cross-max edge is inferred
# from the conservative older aerial apparent width, corroborated by latest
# aerial form; absolute roof relief displacement is explicitly uncertain.
rs,rc=s[rim&~H],c[rim&~H]
smin=float(np.quantile(rs,.01)-.12);smax=float(np.quantile(rs,.99)+.12);cmin=float(np.quantile(rc,.01)-.12)
# Manual documentary outer silhouette spans in registered SC metres, not
# ground-control-accurate roof corners. Older source has lower displacement
# when compared with observed three rim edges.
aerial={'2016-2020':{'cap_approx_sc_bounds':[-50.05,35.65,-40.12,47.95],'base_approx_cross_edges':[30.9,50.5]},'current':{'cap_approx_sc_bounds':[-48.6,39.8,-38.6,53.4],'base_approx_cross_edges':[35.1,56.0]}}
width_old=aerial['2016-2020']['cap_approx_sc_bounds'][3]-aerial['2016-2020']['cap_approx_sc_bounds'][1]
width_current=aerial['current']['cap_approx_sc_bounds'][3]-aerial['current']['cap_approx_sc_bounds'][1]
cmax=cmin+width_old
cap_poly=box(smin,cmin,smax,cmax);assert source_poly.covers(cap_poly)
holdcap=cap&H;inside=shapely.covers(cap_poly,shapely.points(sc[holdcap]));assert inside.mean()>=.97
# Base terrace grade has two identifiable height bands: observed side strip
# near c32.6–37.1 and broad front terrace. Fit only observed low-height
# bands; report all high points and unsupported far edge, never pretend
# the entire lower roof is a surveyed planar deck.
base=(z>=54.7)&(z<58.5)&(s>-54.5)&(s<-31.8)&(c>=32)&(c<54)
left=base&(z>55.25)&(z<55.75)&(c<37.3)&(s<-39.7)&(s>-53.4)
front=base&(z>55.9)&(z<56.65)&(s>-40.3)&(c>=32.5)
leftstats=plane(left,'source-qualified lower-side terrace');frontstats=plane(front,'source front lower terrace')
assert leftstats['held_abs_p90_m']<.09 and frontstats['held_abs_p90_m']<.24
lower_smin=float(np.quantile(s[base&~H],.005)-.14);lower_smax=float(np.quantile(s[base&~H],.995)+.12);lower_cmin=float(np.quantile(c[base&~H],.005)-.15)
lower_w_old=19.6;lower_w_current=20.9
lower_cmax=lower_cmin+lower_w_old
base_poly=box(lower_smin,lower_cmin,lower_smax,lower_cmax).intersection(source_poly)
assert base_poly.geom_type=='Polygon' and base_poly.covers(cap_poly)
base_hold=base&H;base_inside=shapely.covers(base_poly,shapely.points(sc[base_hold]));assert base_inside.mean()>.94
# Split only the actual low side strip. Elsewhere source front plane is
# extrapolated as a bounded visually modeled intermediate terrace, not
# claimed measured roof deck. No new roof on left building.
side_poly=base_poly.intersection(box(-100,-100,-39.8,37.25))
main_poly=base_poly.difference(side_poly);assert side_poly.geom_type=='Polygon' and main_poly.geom_type=='Polygon'
# Documentary width ratios withheld from geometry fit; compare the two
# independent photos of the visible right pavilion attic rectangles,
# coarse horizontal pixel annotations only, not calibrated camera error.
photo=[{'file':'cascade_xiquinho_2017_01_cp35_preview.jpg','top_span_px':[630,698],'base_span_px':[619,726]}, {'file':'cascade_xiquinho_2017_02_cp35_preview.jpg','top_span_px':[562,622],'base_span_px':[548,645]}]
for q in photo:q['observed_ratio']=(q['top_span_px'][1]-q['top_span_px'][0])/(q['base_span_px'][1]-q['base_span_px'][0])
ratio=(cmax-cmin)/(lower_cmax-lower_cmin);assert max(abs(q['observed_ratio']-ratio)for q in photo)<.07
# Report direct measured coverage of crop fraction; synthetic footprint
# far from training where source absent remains explicitly inferred.
from scipy.spatial import cKDTree
k=cKDTree(sc[cap&~H]);grid=np.array([(x,y)for x in np.arange(smin+.125,smax,.25)for y in np.arange(cmin+.125,cmax,.25)])
dist=k.query(grid)[0]
k0=cKDTree(sc[base&~H]);x,y=np.meshgrid(np.arange(lower_smin+.125,lower_smax,.25),np.arange(lower_cmin+.125,lower_cmax,.25));g=np.c_[x.ravel(),y.ravel()];g=g[shapely.contains_xy(base_poly,*g.T)];d0=k0.query(g)[0]
# Full source data preserves rooftop clutter and uncertain heights; separate
# surface profiles and taper source support from mass geometry.
kind=lambda p:[list(T.xy(*x))for x in list(p.exterior.coords)[:-1]]
# Freeze physically testable held source samples for actual roof object
# ray verification. Do not count inferred far roof area as measured.
probe=[]
paraw=.4
rim_mask=((s-smin>=-.02)&(s-smin<=paraw+.025))|((smax-s>=-.02)&(smax-s<=paraw+.025))|((c-cmin>=-.02)&(c-cmin<=paraw+.025))
def pick(name,mask,stat):
 ids=np.flatnonzero(mask&H);assert len(ids)>=8,(name,len(ids))
 # Fixed index-stride across available source points to bound actual ray count.
 ids=ids[np.linspace(0,len(ids)-1,min(40,len(ids)),dtype=int)]
 co=np.array(stat['coeff_z_at_s_minus42_c40'])
 for i in ids:
  probe.append({'surface':name,'scene_xy_m':Q[i,:2].tolist(),'source_z_m':float(z[i]),'model_z_m':float(co@np.array([1,s[i]+42,c[i]-40]))})
pick('upper_deck',deck&shapely.contains_xy(cap_poly.buffer(-.12),s,c)&~rim_mask,deckstats)
pick('upper_rim',rim&shapely.contains_xy(cap_poly.buffer(-.005),s,c)&rim_mask,rimstats)
pick('base_side',left&shapely.contains_xy(side_poly.buffer(-.12),s,c)&~shapely.contains_xy(cap_poly,s,c),leftstats)
pick('base_front',front&shapely.contains_xy(main_poly.buffer(-.12),s,c)&~shapely.contains_xy(cap_poly,s,c),frontstats)
out={'source_right_roof_piece':rec['source_id'],'old_flat_roof_rel_m':50.32,'source_crop':'CP5 valid IGN LiDAR HD, 2023-03-03; Open Licence 2.0, partial diagonal crop (full CP40 range acquisition unavailable).','source_holdout':'Frozen independent spatial 0.5m blocks, same flight, band masks declared. Not independent flight or photograph registration.','source_aerial_manual_outline':aerial,'aerial_cap_width_m':[width_old,width_current],'aerial_relief_note':'Older apparent rectangle used conservative width; current source shifted, no absolute aerial rooftop scale accuracy claimed. Three supported roof edges from spatial train; far cross max inferred.','upper_cap_bounds_sc_m':[smin,cmin,smax,cmax],'upper_cap_ring_xy_m':kind(cap_poly),'upper_cap_projected_area_m2':cap_poly.area,'source_upper_cap_points':int(cap.sum()),'upper_held_count':int(holdcap.sum()),'upper_held_outline_coverage':float(inside.mean()),'upper_training_grid_fraction_within_85cm':float((dist<.85).mean()),'upper_training_grid_max_distance_m':float(dist.max()),'upper_deck':deckstats,'upper_rim':rimstats,'modeled_parapet_edges':['station_min','station_max','cross_min'],'modeled_parapet_width_m':.4,'base_bounds_sc_m':[lower_smin,lower_cmin,lower_smax,lower_cmax],'base_main_ring_xy_m':kind(main_poly),'base_side_ring_xy_m':kind(side_poly),'base_projected_area_m2':base_poly.area,'base_held_count':int(base_hold.sum()),'base_held_outline_coverage':float(base_inside.mean()),'base_training_grid_fraction_within_85cm':float((d0<.85).mean()),'base_training_grid_max_distance_m':float(d0.max()),'base_side_grade':leftstats,'base_front_grade':frontstats,'source_base_all_points':int(base.sum()),'actual_roof_held_probe_targets':probe,'independent_photo_width_ratio_evidence':photo,'modeled_cap_to_base_cross_width_ratio':ratio,'roof_geometry_limits':'Coarse original stepped mass from actual source bounded heights and conservative documentary far width, not precise surveyed roof architectural design. Base far return/shape inferred; exposed perimeter three source-supported edges only; no left mirror, no protected relief/statue/ornament, no image textures, no roof access route.'}
(D/'right_palace_roof_fit_cp40.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
