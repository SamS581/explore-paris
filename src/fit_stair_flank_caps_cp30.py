"""Identify actual bilateral raised mineral cap bands adjoining source-mapped
pedestrian stair. Separate measured upper planes from inferred vertical faces.
No symmetry mirroring, no sculpture recreation, no actual render yet."""
import pathlib,json,gzip,numpy as np
from acquire_terrain import to_xy
import terrace_cp2 as T
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';P=R/'proof'
src=json.load(gzip.open(D/'cluster_survey_building_details_cp22.json.gz','rt'))
q=next(r for r in src['records']if r['objectid']==13685672)
ring=np.array([T.station(to_xy(*p[:2]))for p in q['geo_shape']['geometry']['coordinates']]);assert ring.shape==(4,2)
A=np.load(D/'lidar_trocadero_crop_cp5_05m_open.npz');g=A['local_xyz_m'][A['classification']==2].astype(float);s,c=((g[:,:2]-T.A)@np.array([T.U,T.V]).T).T
lo,hi=49.65,53.20
# Cap reference support defined prior to holdout fitting; one-half metre
# longitudinal strips withheld wholesale to prevent local interpolation.
held=(np.floor((s-lo)/.5).astype(int)%3)==1
cases=[('positive',1,(9.10,10.25),(10.70,11.60)),('negative',-1,(-15.50,-14.35),(-16.60,-15.65))]
out=[]
for name,sign,band,outer in cases:
 m=(s>=lo)&(s<=hi)&(c>=band[0])&(c<=band[1]);tr=m&~held;te=m&held
 X=np.c_[np.ones(tr.sum()),s[tr]-lo,c[tr]-sum(band)/2];z=g[tr,2];w=np.linalg.lstsq(X,z,rcond=None)[0]
 # robust only train to reject prior source misclass or edge returns
 res=z-X@w;sel=abs(res-np.median(res))<.08
 w=np.linalg.lstsq(X[sel],z[sel],rcond=None)[0]
 pred=lambda ss,cc:w[0]+w[1]*(ss-lo)+w[2]*(cc-sum(band)/2)
 e=g[te,2]-pred(s[te],c[te]);assert te.sum()>=10 and np.quantile(abs(e),.9)<.10
 assert abs(w[1])<.04 and abs(w[2])<.06
 # Compare independently held original outer source grade and lower stair-side
 # class2 heights. The latter is from known mapped stair, not the water cascade.
 m2=(s>=lo)&(s<=hi)&(c>=outer[0])&(c<=outer[1]);tr2=m2&~held;te2=m2&held
 X2=np.c_[np.ones(tr2.sum()),s[tr2]-lo,c[tr2]-sum(outer)/2];w2=np.linalg.lstsq(X2,g[tr2,2],rcond=None)[0]
 e2=abs(g[te2,2]-(w2[0]+w2[1]*(s[te2]-lo)+w2[2]*(c[te2]-sum(outer)/2)))
 assert te2.sum()>=7 and np.quantile(e2,.9)<.12
 # Official plan stair side lines from exact source polygon. Width of cap
 # outward inferred only to bound of consistently occupied top reference band.
 v=ring[np.argsort(ring[:,1])[-2:] if sign>0 else np.argsort(ring[:,1])[:2]]
 v=v[np.argsort(v[:,0])];front=lambda ss:v[0,1]+(ss-v[0,0])/(v[1,0]-v[0,0])*(v[1,1]-v[0,1])
 outeredge=band[1] if sign>0 else band[0]
 widths=[abs(outeredge-front(ss))for ss in [lo,hi]]
 assert 1.1<min(widths)<max(widths)<1.8
 # Source top is measured only in cap-band; extrapolation from the official
 # stair edge to the observed cap band is an explicit bounded inference.
 stepband=(8.0,8.55)if sign>0 else(-13.8,-13.25)
 m3=(s>=lo)&(s<=hi)&(c>=stepband[0])&(c<=stepband[1])
 e3=pred(s[m3],c[m3])-g[m3,2]
 assert np.quantile(e3,.1)>.24
 out.append({'side':name,'front_plan_record':13685672,'front_plan_line_station_cross_m':v.tolist(),'station_extent_m':[lo,hi],'measured_cap_reference_cross_m':list(band),'outer_reference_cross_m':list(outer),'inferred_outer_cap_edge_cross_m':outeredge,'inferred_cap_width_m_at_endpoints':widths,'cap_plane_origin_s_cross_m':[lo,sum(band)/2],'cap_plane_coefficients':w.tolist(),'cap_train_points':int(tr.sum()),'cap_retained_train_points':int(sel.sum()),'cap_held_points':int(te.sum()),'cap_held_median_error_m':float(np.median(abs(e))),'cap_held_p90_error_m':float(np.quantile(abs(e),.9)),'outer_plane_origin_s_cross_m':[lo,sum(outer)/2],'outer_plane_coefficients':w2.tolist(),'outer_train_points':int(tr2.sum()),'outer_held_points':int(te2.sum()),'outer_held_median_error_m':float(np.median(e2)),'outer_held_p90_error_m':float(np.quantile(e2,.9)),'stair_side_source_point_count':int(m3.sum()),'cap_minus_stair_adjacent_height_quantiles_m':np.quantile(e3,[.1,.5,.9]).tolist()})
j={'source':'Actual municipal PVP stair-outline plus IGN classified ground returns. Both sides fitted independently; documentary open aerial supports continuous mineral strips; cap outer edge approximate from observed narrow plateau, no precise facade/railing survey, no protected sculpture geometry.','side_count':len(out),'source_bounds':'Station 49.65..53.20 only, excludes upper beginning and lower uncertain pedestal transitions.','records':out,'limits':'Measured top and adjacent outer ground plane fits, inferred vertical mineral faces; do not flatten detected ridge or infer geometry beyond independent support. Existing stair CP26 is separate geometry basis. No actual face assignment or rendering yet.'}
(P/'stair_flank_cap_fit_cp30.json').write_text(json.dumps(j,indent=2)+'\n');print(json.dumps(j,indent=2))
