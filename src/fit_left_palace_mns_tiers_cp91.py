"""CP91: derive left Palace broad MNS tiers from exact raw source, no symmetry.
Run only after CP90 numeric compatibility passed; no network, no Blender.
The 2m spatial split independently checks fitted elevations, not footprint or a
separate flight; the footprint is the native observed support including holdouts.
Apply conservative 3x3 opening and retain only large connected source components.
Never fill the central lower source depression, extend across unknowns, or recover thin rims.
"""
import pathlib, hashlib, json, subprocess
import numpy as np
from scipy.ndimage import label,binary_opening
import terrace_cp2 as T
from acquire_terrain import to_xy
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';P=R/'proof'
left=D/'left_palace_mns_050m_cp90.tif'
assert hashlib.sha256(left.read_bytes()).hexdigest()=='c598b90946a886f328418afa64045781e671f4e3b71f092f624db4edb3afbcf3'
gate=P/'left_palace_mns_raw_source_corrected_cp90.json'
assert hashlib.sha256(gate.read_bytes()).hexdigest()=='47e9d0c40d19ef1ae0dcdcf6bee42bb8942efdb419e6d90f8bbc9df9062b8dfb'
r=np.fromstring(subprocess.check_output(['gdal_translate','-of','XYZ',str(left),'/vsistdout/']).decode(),sep=' ').reshape(-1,3)
assert len(r)==19880
# Exact native cell centers; convert official service-declared EPSG:2154
# semantics only, never rewrite the incomplete embedded GeoTIFF WKT.
def transform(q):
 raw=subprocess.check_output(['gdaltransform','-s_srs','EPSG:2154','-t_srs','EPSG:4326'],input=''.join(f'{a:.9f} {b:.9f}\n' for a,b in q).encode()).decode()
 return np.array([to_xy(*map(float,l.split()[:2])) for l in raw.splitlines()])
xy=transform(r[:,:2]);sc=np.array([T.station(v) for v in xy]);s,c=sc.T;z=r[:,2]
rec=next(p for p in json.load(open(D/'bdtopo_roof_pilot_cp5_open.json'))['measured_roof_pieces'] if p['source_id']=='BATIMENT0000000253247092')
ring=[v[:2] for v in rec['roof_rings_xyz_m'][0]]
inside=np.array([T.inpoly(v,ring) for v in xy])
assert inside.sum()==9306
H=(np.floor((s+100)/2).astype(int)*13+np.floor((c+100)/2).astype(int)*19)%5==0
A=np.c_[np.ones(len(s)),s+55,c+50]
def fit(name,lo,hi,p90max):
 m=inside&(z>=lo)&(z<hi); tr=m&~H;he=m&H
 assert tr.sum()>600 and he.sum()>100
 co=np.linalg.lstsq(A[tr],z[tr]-T.DATUM,rcond=None)[0]
 er=abs(A[he]@co-(z[he]-T.DATUM))
 q=np.quantile(er,[.5,.9,.95,1])
 assert q[1]<p90max,(name,q)
 ids=np.flatnonzero(he)
 return {'name':name,'absolute_band_m':[lo,hi],'train':int(tr.sum()),'held':int(he.sum()),'coeff_rel_z_at_s_minus55_c_minus50':co.tolist(),'abs_residual_median_p90_p95_max_m':q.tolist(),'held_index_rows_cols':[[int(i//140),int(i%140)]for i in ids]}
fits=[fit('lower_existing_roof',83,84,.25),fit('intermediate_deck',89.4,90,.20),fit('upper_deck',94.65,95.15,.15)]
# broad masks preserve actual lower court and do not bridge gaps; retain
# connected components with >=80 source cells after removing thin 1–2px features.
def mask(cutoff):
 m=(inside&(z>=cutoff)&(z<97)).reshape(142,140)
 a=binary_opening(m,structure=np.ones((3,3),dtype=bool))
 L,n=label(a);cnt=np.bincount(L.ravel());cnt[0]=0;ok=np.flatnonzero(cnt>=80)
 return m,L,ok
midraw,ml,mi=mask(88.5);upraw,ul,ui=mask(93.5)
assert len(mi)==1 and len(ui)==2
mid=np.isin(ml,mi); upper=np.isin(ul,ui)&mid
assert mid.sum()==4540 and upper.sum()>1300
# Do not represent cell-edge corners outside the existing BD TOPO polygon;
# exact 0.5m native cell centers and local corner coordinates. Candidate
# native builder must intersect these cells with mapped footprint; no
# extrapolation to nearby unobserved roof, thin wall/rim or temporary objects.
grid=np.array([[647716.75+.5*i,6862712.75-.5*j]for j in range(143)for i in range(141)])
corners=transform(grid).reshape(143,141,2)
def area_runs(a):
 out=[]
 for j,row in enumerate(a):
  starts=np.flatnonzero(row&~np.r_[False,row[:-1]])
  ends=np.flatnonzero(row&~np.r_[row[1:],False])+1
  for l,h in zip(starts,ends):
   out.append({'row':j,'columns_half_open':[int(l),int(h)],'ring_world_xy_m':[corners[j,l].tolist(),corners[j,h].tolist(),corners[j+1,h].tolist(),corners[j+1,l].tolist()]})
 return out
def stats(a,raw,cutoff,fit):
 m=a.ravel(); eligible=raw.ravel(); he=m&H
 # Actual held elevation samples only on each own exposed near-horizontal
 # band. Candidate geometry must pass from above at these independent split
 # locations, no upper overdraw of intermediate probes.
 exposed=m&(z>=fit['absolute_band_m'][0])&(z<fit['absolute_band_m'][1])&H
 if cutoff<90: exposed &=~upper.ravel()
 ii=np.flatnonzero(exposed); assert len(ii)>100
 probes=ii[np.linspace(0,len(ii)-1,min(80,len(ii)),dtype=int)]
 co=np.array(fit['coeff_rel_z_at_s_minus55_c_minus50'])
 return {'threshold_abs_z_m':cutoff,'source_cells':int(eligible.sum()),'selected_cells':int(m.sum()),'selected_area_nominal_m2':float(m.sum()*.25),'held_cells_selected':int(he.sum()),'station_cross_bounds_m':[float(s[m].min()),float(c[m].min()),float(s[m].max()),float(c[m].max())],'native_runs':area_runs(a),'held_actual_probes':[{'xy_m':xy[i].tolist(),'source_z_rel_m':float(z[i]-T.DATUM),'model_z_rel_m':float(A[i]@co)}for i in probes]}
middata=stats(mid,midraw,88.5,fits[1]);updata=stats(upper,upraw,93.5,fits[2])
central=(inside&(s>-74)&(s<-53)&(c>-58)&(c<-47)&(z<85))
# CP90 original count >500 was false (280 actual low cells), despite
# zero overlap. Distinct CP91 objective protects the entire original source
# rectangle below the already-frozen 88.5m intermediate cutoff, including
# all 280 <85m. This is a source depression, not a verified courtyard plan.
region=inside&(s>-74)&(s<-53)&(c>-58)&(c<-47)
lower_protected=region&(z<88.5)
assert region.sum()==930 and central.sum()==280 and lower_protected.sum()==876
assert not np.any(mid.ravel()&central) and not np.any(mid.ravel()&lower_protected)
assert not np.any(upper.ravel()&lower_protected)
protected_i=np.flatnonzero(lower_protected)
out={'source':'IGN MNS LiDAR HD native .5m, Licence Ouverte 2.0; exact official service semantics, incomplete embedded EPSG authority, right broad horizontal CP40 compatibility passed, upper rim outlier excluded. Unknown local MNS epoch and possible same flight. Existing BD TOPO source polygon BATIMENT0000000253247092.','source_hashes':{'left':hashlib.sha256(left.read_bytes()).hexdigest(),'compatibility':hashlib.sha256(gate.read_bytes()).hexdigest()},'datum_rel_m':T.DATUM,'source_polygon_world_xy_m':ring,'fits':fits,'intermediate':middata,'upper':updata,'cp90_original_count_gate_failed':True,'central_rectangle_total_source_cells':int(region.sum()),'central_very_low_source_cells_under85':int(central.sum()),'central_protected_source_cells_under88_5':int(lower_protected.sum()),'central_protected_selected_cells':0,'protected_native_rows_cols':[[int(i//140),int(i%140)]for i in protected_i],'source_coverage_limit':'Cell support footprint uses exact observed source including held heights; not independent shape validation, and native sampled surfaces can represent nonstructural features. Morphological 3x3 opening drops thin rims. Retain actual broad components only; no mirroring or closure of measured central depression (not verified courtyard plan or use). Vertical faces inferred between measured horizontal levels, no roof access or precise relief. Existing source low roof preserved, no arbitrary overdraw.','documentary_reference':'DiscoA340 2022 independently photographed actual pavilion from basin; CC BY-SA as repository provenance. Visible elongated attic and projecting lower cornice, not hidden upper court plan. Other 2013 Guillaume Speurt CC BY-SA 2.0 and 2017 xiquinhosilva CC BY 2.0 corroborate broad tier silhouette, not measurements; no image pixels reused.'}
(D/'left_palace_mns_tier_fit_cp91.json').write_text(json.dumps(out,indent=2)+'\n')
print('PASS fits',[(f['name'],f['train'],f['held'],f['abs_residual_median_p90_p95_max_m'][1])for f in fits]); print('PASS tier cells, probes, protected source depression',middata['selected_cells'],updata['selected_cells'],len(middata['held_actual_probes']),len(updata['held_actual_probes']),int(central.sum()),int(lower_protected.sum()))
