"""Source-held actual upper pavilion broad curved ledge plane & bounded layered profile.
Actual measured top plane and width support; lower section inferred from independent
documentary proportions, no copied decorative sculpture or inscription."""
import pathlib,json,numpy as np
import terrace_cp2 as T
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
L=np.load(D/'lidar_trocadero_crop_cp5_05m_open.npz');P=L['local_xyz_m'];cl=L['classification'];s,c=((P[:,:2]-T.A)@np.array([T.U,T.V]).T).T;z=P[:,2]
roof=next(q for q in json.load(open(D/'bdtopo_roof_pilot_cp5_open.json'))['measured_roof_pieces']if q['source_id']=='BATIMENT0000000245168717');P0=np.array(roof['roof_rings_xyz_m'][0]);p=np.array([T.station(q[:2])for q in P0])[34:51];pz=np.interp(c,p[:,1],p[:,0]);dr=s-pz;lo,hi=p[0,1],p[-1,1]
m=(c>=lo)&(c<=hi)&(z>=48.75)&(z<=49.2)&np.isin(cl,[1,6])&(dr>=0)&(dr<2.5)
H=(np.floor((c+60)/.5).astype(int)*13+np.floor(dr/.5).astype(int)*19)%5==0;tr=m&~H;he=m&H
A=np.c_[np.ones(len(c)),c-46,dr-1];co=np.linalg.lstsq(A[tr],z[tr],rcond=None)[0];e=abs(A[he]@co-z[he]);assert np.quantile(e,.9)<.07
knots=[];widths=[];records=[]
for a in np.arange(lo,hi,2):
 b=min(a+2,hi);i=tr&(c>=a)&(c<b);j=he&(c>=a)&(c<b);assert i.sum()>=12 and j.sum()>=2
 knots.append(float((a+b)/2));widths.append(float(np.quantile(dr[i],.9)+.03));records.append({'cross_interval_m':[float(a),float(b)],'train':int(i.sum()),'held':int(j.sum()),'train_width_p90_m':float(np.quantile(dr[i],.9)),'modeled_width_m':widths[-1],'held_width_extent_m':[float(dr[j].min()),float(dr[j].max())]})
pred=np.interp(c,knots,widths);heldcover=(dr[he]<=pred[he]+.1).mean();assert heldcover>.9
# Documentary photos, original source pixel measurements on central upper
# cornice band and adjacent tall aperture; approximate perspective ratio.
# Reserve the third view. No exact lower profile or decorative shape claim.
doc=[('cascade_xiquinho_2017_01_cp35_preview.jpg','train',144.4,150.4,154.,219.),('cascade_xiquinho_2017_02_cp35_preview.jpg','train',130.,135.2,137.6,194.),('cascade_xiquinho_2017_03_cp35_preview.jpg','held',168.,174.,176.,231.4)]
D0=[{'photo':p,'split':split,'cornice_top_y':top,'cornice_bottom_y':bot,'central_visible_top_y':a,'central_visible_base_y':b,'approx_thickness_m':(bot-top)/(b-a)*19.52}for p,split,top,bot,a,b in doc]
thick=float(np.mean([x['approx_thickness_m']for x in D0 if x['split']=='train']));assert 1.7<thick<1.9
# Simple original layered cross-section. Upper surface fits actual source
# outward drainage slope. Other relative fractions are intentionally inferred.
profile=[(0,0),(1,0),(1,-.22),(.90,-.22),(.90,-.42),(.74,-.42),(.74,-.68),(.60,-.68),(.60,-1.10),(.44,-1.10),(.44,-1.55),(0,-thick)]
cross=np.unique(np.r_[p[:,1],knots,np.arange(lo,hi,.45),hi]);V=[];FF=[];K=[]
def ztop(c,dr):return co[0]+co[1]*(c-46)+co[2]*(dr-1)
for c0 in cross:
 s0=np.interp(c0,p[:,1],p[:,0]);w=float(np.interp(c0,knots,widths))
 for frac,dz in profile:
  d=w*frac;V.append((*T.xy(s0+d,c0),ztop(c0,d)+dz))
n=len(profile)
for i in range(len(cross)-1):
 for j in range(n):
  a=i*n+j;b=i*n+(j+1)%n;d=(i+1)*n+j;e0=(i+1)*n+(j+1)%n
  FF.extend([(a,b,e0),(a,e0,d)]);K.extend(['top'if j==0 else'profile']*2)
# Cross-section end caps use original simple profile, no extension into unmeasured ends.
from shapely.geometry import Polygon
from shapely import constrained_delaunay_triangles
profile_poly=Polygon(profile);assert profile_poly.is_valid
for i in (0,len(cross)-1):
 c0=cross[i];s0=np.interp(c0,p[:,1],p[:,0]);w=np.interp(c0,knots,widths)
 for q in constrained_delaunay_triangles(profile_poly).geoms:
  a=len(V);V.extend([(*T.xy(s0+w*x,c0),ztop(c0,w*x)+y)for x,y in list(q.exterior.coords)[:3]]);FF.append((a,a+1,a+2));K.append('end_cap')
v=np.array(V);assert v[:,2].min()>47.0
np.savez_compressed(D/'right_palace_cornice_cp57.npz',vertices=v.astype(np.float32),faces=np.array(FF,np.int32),kind=np.array(K))
held=[]
for i in np.flatnonzero(he):
 # Actual source probes only inside conservatively supported width exactly.
 if dr[i]<=pred[i]-1e-5:
  held.append({'source_xyz_m':P[i].tolist(),'fit_z_m':float(A[i]@co),'source_z_abs_error_m':float(abs(A[i]@co-z[i]))})
assert len(held)>=26
out={'source':'Actual IGN LiDAR HD CP5 class1/6 return band z48.75..49.20m, Open Licence 2.0; actual BD TOPO curved source wall plan; three CC BY2.0 documentary views for original approximate lower cornice thickness. No copied decorative work.','right_source_piece':roof['source_id'],'source_wall_segment_indices':list(range(34,50)),'source_front_endpoints_station_cross':p.tolist(),'source_old_generic_ledge_z_m':50.32-1.35,'source_top_plane_coeff_intercept_at_c46_dr1':co.tolist(),'source_train_points':int(tr.sum()),'source_held_points':int(he.sum()),'source_held_abs_median_m':float(np.median(e)),'source_held_abs_p90_m':float(np.quantile(e,.9)),'source_held_width_coverage_with10cm':float(heldcover),'source_width_knots_cross_m':knots,'modeled_projection_widths_m':widths,'source_width_sector_support':records,'actual_cross_extent_m':[float(lo),float(hi)],'documentary_thickness_sources':D0,'modeled_profile_thickness_m':thick,'profile_fraction_offset_pairs':profile,'actual_source_held_top_probes':held,'actual_source_supported_top_probe_count':len(held),'modeled_triangles':len(FF),'limits':'Actual top plane and locally bounded outward width from sampled source; source widths are conservative statistical extents, not surveyed exact edges. Layered profile below is original generic stone inference using document thickness ratio, no exact historical cornice relief or hidden details. Right-only source span, no mirrored left. Preserve source facade apertures and upper roof structure.'}
(D/'right_palace_cornice_fit_cp57.json').write_text(json.dumps(out,indent=2)+'\n')
print({k:out[k]for k in ['source_train_points','source_held_points','source_held_abs_p90_m','source_held_width_coverage_with10cm','actual_cross_extent_m','modeled_profile_thickness_m','actual_source_supported_top_probe_count','modeled_triangles']})
