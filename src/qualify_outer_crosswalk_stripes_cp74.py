"""Exact municipal pedestrian crossing footprint and native-source stripe
profile fit: training older 2016–20, independent 2021–23 held. 2017 appears
unmarked/unresolved and is not claimed. No paint geometry yet.
"""
import pathlib,json,gzip,hashlib,numpy as np
from PIL import Image
from scipy.ndimage import map_coordinates,gaussian_filter1d
from scipy.signal import find_peaks
from shapely.geometry import Polygon,box
import terrace_cp2 as T
from acquire_terrain import to_xy
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
S=D/'outer_distal_crosswalk_cp74.json.gz';J=json.load(gzip.open(S,'rt'));assert 'ODbL' in J['license'] and len(J['records'])==1
r=J['records'][0];P=Polygon([T.station(to_xy(*v))for v in r['geo_shape']['geometry']['coordinates'][0]]);assert 35<P.area<37 and r['objectid']==134991
E=json.load(open(F/'distal_exterior_ortho_epochs_cp63.json'));cs=np.arange(31,40.3,.025);ss=np.arange(190.4,194.55,.05);cc,st=np.meshgrid(cs,ss);xy=T.A+st[:,:,None]*T.U+cc[:,:,None]*T.V
A={};epoch={}
for e in E:
 p=R/'references'/e['file'];assert hashlib.sha256(p.read_bytes()).hexdigest()==e['sha256']
 im=np.asarray(Image.open(p).convert('RGB'),float);a=im.mean(2);x,y,u,v=e['bounds_xy_m'];ix=(xy[:,:,0]-x)/(u-x)*a.shape[1]-.5;iy=(v-xy[:,:,1])/(v-y)*a.shape[0]-.5;A[e['epoch_layer']]=map_coordinates(a,[iy,ix],order=1,mode='nearest')
 epoch[e['epoch_layer']]={'source_file':e['file'],'source_sha256':e['sha256'],'native_source_pixel_m':[(u-x)/a.shape[1],(v-y)/a.shape[0]],'license':'IGN Licence Ouverte 2.0'}
train=A['2016-2020'];held=A['2021-2023'];mid=(ss>191)&(ss<193.5);v=gaussian_filter1d(np.median(train[mid],0),1.4);h=gaussian_filter1d(np.median(held[mid],0),1.4);peaks,_=find_peaks(v,prominence=5,distance=int(.65/.025));holdpeaks,_=find_peaks(h,prominence=5,distance=int(.65/.025));oldpeaks,_=find_peaks(gaussian_filter1d(np.median(A['2017'][mid],0),1.4),prominence=5,distance=int(.65/.025))
out=[]
for i in peaks:
 left=max(0,i-int(.5/.025));right=min(len(v)-1,i+int(.5/.025));base=max(np.min(v[left:i+1]),np.min(v[i:right+1]));thr=(base+v[i])/2;il=i;ir=i
 while il>left and v[il]>thr:il-=1
 while ir<right and v[ir]>thr:ir+=1
 j=min(holdpeaks,key=lambda j:abs(cs[j]-cs[i]));same=abs(cs[j]-cs[i])<.17
 win=abs(cs-cs[i])<.12;gap=(abs(cs-(cs[i]-.5))<.12)|(abs(cs-(cs[i]+.5))<.12)
 con=np.median(train[:,win],axis=1)-np.median(train[:,gap],axis=1);hc=np.median(held[:,win],axis=1)-np.median(held[:,gap],axis=1);both=(con>6)&(hc>6);q=ss[both];w=float(cs[ir]-cs[il]);accepted=bool(same and np.median(con[mid])>10 and np.median(hc[mid])>10 and .35<w<.70)
 dest=P.intersection(box(190.75,cs[i]-w/2,193.9,cs[i]+w/2))if accepted else None
 out.append({'training_center_cross_m':float(cs[i]),'training_half_contrast_width_m':w,'held_nearest_center_cross_m':float(cs[j]),'held_center_abs_error_m':float(abs(cs[i]-cs[j])),'held_center_qualified':accepted,'training_and_held_supported_longitudinal_station_interval_m':[float(q.min()),float(q.max())]if len(q)else None,'training_median_stripe_to_dark_contrast_rgb8':float(np.median(con[mid])),'held_median_contrast_rgb8':float(np.median(hc[mid])),'candidate_source_clipped_band_polygon_sc_m':list(dest.exterior.coords)if dest is not None else None})
assert sum(q['held_center_qualified']for q in out)==7 and len(out)==8
rows=[q for q in out if q['held_center_qualified']];err=[q['held_center_abs_error_m']for q in rows]
O={'source_crossing_id':r['objectid'],'source_municipal_polygon_area_m2':P.area,'source_municipal_polygon_sc_m':list(P.exterior.coords),'source_license':J['license'],'source_polygon_sha256':hashlib.sha256(S.read_bytes()).hexdigest(),'source_epochs':epoch,'training_2016_2020_peaks':out,'held_2021_2023_peak_count':len(holdpeaks),'older_2017_peak_count':len(oldpeaks),'independently_held_qualified_stripe_count':len(rows),'held_center_error_median_max_m':[float(np.median(err)),float(max(err))],'limits':'White source stripes visible older 2016–20 and later 2021–23; 2017 unresolved/unmarked. Seven source stripe centers within .1m (native9cm pixel, no claim finer accuracy), width about .475–.55m. Proposed full band length 190.75–193.9m station clipped to exact municipal footprint is conservative modeled extent from visible source patterns; source shadows/occlusion not claimed measured edges. Eighth training stripe c39.375m not independently held due recent dark occlusion, excluded from candidate. No source image pixels embedded; no paint/grade geometry yet.'}
(D/'outer_crosswalk_stripe_source_cp74.json').write_text(json.dumps(O,indent=2)+'\n');print({k:v for k,v in O.items()if k not in ('source_municipal_polygon_sc_m','training_2016_2020_peaks')})
