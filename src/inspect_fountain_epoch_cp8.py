"""Compare shared capture returns and identify likely temporary high roof.
Aerial source date and event evidence avoid treating time-varying structure as
permanent. No external event images or video used in the scene."""
import pathlib,json
import numpy as np
from scipy.spatial import cKDTree
from shapely.geometry import Polygon
import shapely
import terrace_cp2 as t
ROOT=pathlib.Path(__file__).resolve().parents[1]
A=np.load(ROOT/'data/lidar_trocadero_crop_cp5_05m_open.npz');B=np.load(ROOT/'data/lidar_fountain_crop_cp8_05m_open.npz');a=A['local_xyz_m'];b=B['local_xyz_m'];lo=np.maximum(a.min(0),b.min(0));hi=np.minimum(a.max(0),b.max(0))
ma=np.all((a[:,:2]>=lo[:2]+.2)&(a[:,:2]<=hi[:2]-.2),axis=1);mb=np.all((b[:,:2]>=lo[:2]+.2)&(b[:,:2]<=hi[:2]-.2),axis=1)
d,ix=cKDTree(b[mb]).query(a[ma],workers=1)
overlap={'old_points':int(ma.sum()),'new_points':int(mb.sum()),'matched_under_5mm':int((d<.005).sum()),'median_nearest_m':float(np.median(d)),'p95_nearest_m':float(np.quantile(d,.95)),'classification_agreement':float(np.mean(A['classification'][ma]==B['classification'][mb][ix]))}
assert overlap['classification_agreement']>.99 and overlap['p95_nearest_m']<.003
cl=B['classification'];s,c=((b[:,:2]-t.A)@np.array([t.U,t.V]).T).T;z=b[:,2]
# Anomalous high roof occupies the mapped pool; exclude on semantic and
# epoch grounds rather than treating it as water or permanent architecture.
r=t.BASIN_PLANES[2];m=shapely.contains_xy(Polygon(r['ring_m']),b[:,0],b[:,1]);sections=[]
for st in np.arange(85,190,10):
 q=m&(s>=st)&(s<st+10);classes={str(int(k)):int(v)for k,v in zip(*np.unique(cl[q],return_counts=True))}
 sections.append({'station_range_m':[float(st),float(st+10)],'source_points':int(q.sum()),'class_histogram':classes,'z_quantiles_rel_m':[float(x)for x in np.quantile(z[q],[.1,.5,.9])]if q.any()else []})
roof=m&(s>=105)&(s<175)
assert roof.sum()>10000 and np.all(cl[roof]==6)
proof={'overlap':overlap,'source_acquisition':'2023-03-03 IGN LiDAR HD, Licence Ouverte 2.0','main_basin_sections':sections,'anomalous_high_roof_points_between_105_175':int(roof.sum()),'class6_fraction':float(np.mean(cl[roof]==6)),'high_roof_median_z_rel_m':float(np.median(z[roof])),'epoch_context':[{'source':'https://www.fhcm.paris/media/edition/pdf/pfwr-womenswear-official-calendar-februarymarch-2023.pdf','publisher':'Fédération de la Haute Couture et de la Mode','evidence':'Saint Laurent show on 28 February 2023, 20:00 Paris'}, {'source':'https://www.vogue.co.uk/fashion/gallery/saint-laurent-aw23','publisher':'British Vogue','evidence':'Contemporaneous coverage locates show enclosure at Place de Varsovie'}, {'source':'https://cdn.paris.fr/paris/2023/02/09/carnet-balade-urbaine-climat_ma16_031222_compressed-fWgJ.pdf','publisher':'Ville de Paris','evidence':'Permanent gardens include cascade basins and a large basin with 20 fountain cannons'}, {'source':'https://cdn.paris.fr/paris/2022/02/24/1054e53b732acae1263e43bb808bba3f.pdf','publisher':'Ville de Paris','evidence':'Planned site works 2022-2023, fountain and Place de Varsovie included'}],'decision':'High roof over mapped main fountain is physically observed but likely temporary event/works enclosure. Exclude from modern permanent scene; not independently identified as a particular event structure. No photographic media copied.'}
(ROOT/'proof/fountain_epoch_cp8.json').write_text(json.dumps(proof,indent=2)+'\n')
print('overlap',overlap,'high roof source count',int(roof.sum()),'median rel z',float(np.median(z[roof])))
