"""Two documented narrow vertical flanking recesses, source-plan bounded.
No copied inscriptions/statues/photos. Exact actual curved wall segments;
opaque recessed dark analogues, source opening proportions approximate.
"""
import pathlib,json,gzip,numpy as np,hashlib
import terrace_cp2 as T
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
B=json.load(open(D/'palace_glazing_fit_cp42.json'));right=next(q for q in B['facades']if q['side']=='right')
Q=json.load(open(D/'bdtopo_roof_pilot_cp5_open.json'));p=next(q for q in Q['measured_roof_pieces']if q['source_id']==right['source_piece_id']);P=np.array(p['roof_rings_xyz_m'][0]);SC=np.array([T.station(q[:2])for q in P]);span=right['source_full_front_chord_width_m'];center=float((SC[42,1]+SC[45,1])/2)
# Manually read original source pixel locations from enlarged documentary
# crops, not calibrated camera pose or direct metric wall survey. Full facade
# extents from prior CP42 approximate annotations, new actual center/slit
# distinctions independently read; third view reserved.
photos=[('01','train',[619,726],[659,675.4],[652.2,654.0],[681.4,684.4]),('02','train',[548,645],[588,602],[581.8,583.6],[607,610]),('03','held',[775,875],[816.4,831.2],[809.8,811.2],[837,840])]
rows=[]
for n,split,full,glass,l0,r0 in photos:
 f=R/'references'/f'cascade_xiquinho_2017_{n}_cp35_preview.jpg';W=full[1]-full[0];gc=sum(glass)/2
 rows.append({'file':f.name,'sha256':hashlib.sha256(f.read_bytes()).hexdigest(),'split':split,'facade_x':full,'central_dark_glazing_x':glass,'left_dark_recess_x':l0,'right_dark_recess_x':r0,'left_center_offset_relative_to_full_facade':(sum(l0)/2-gc)/W,'right_center_offset_relative_to_full_facade':(sum(r0)/2-gc)/W,'left_relative_width':(l0[1]-l0[0])/W,'right_relative_width':(r0[1]-r0[0])/W})
fits=[]
for side,seg in [('left',41),('right',45)]:
 tr=[q for q in rows if q['split']=='train'];he=next(q for q in rows if q['split']=='held')
 o=float(np.mean([q[side+'_center_offset_relative_to_full_facade']for q in tr]));w=float(np.mean([q[side+'_relative_width']for q in tr]));c0=center+span*o;wid=span*w
 a,b=SC[seg],SC[seg+1];assert a[1]<b[1]
 pred_lo,pred_hi=c0-wid/2,c0+wid/2
 # Preserve thin source-wall jamb on each exact segment; documentary width
 # uncertain at source pixel scale. Conservatively clip only tiny excess.
 lo,hi=max(pred_lo,a[1]+.06),min(pred_hi,b[1]-.06);assert hi>lo and wid-(hi-lo)<.08
 trim=wid-(hi-lo);c0=(lo+hi)/2;wid=hi-lo
 t0,t1=(lo-a[1])/(b[1]-a[1]),(hi-a[1])/(b[1]-a[1])
 xy0=P[seg,:2]+t0*(P[seg+1,:2]-P[seg,:2]);xy1=P[seg,:2]+t1*(P[seg+1,:2]-P[seg,:2])
 # Recess bounded original modeling inference; exact material unknown.
 recess=.42;rr0=xy0-np.array(T.U)*recess;rr1=xy1-np.array(T.U)*recess
 heldc=center+span*he[side+'_center_offset_relative_to_full_facade'];heldw=span*he[side+'_relative_width'];assert abs(heldc-c0)<.16 and abs(heldw-wid)<.12
 slot_sill=27.20 # source-visible terrace-front bound, not hidden conjecture
 rays=[]
 for f in (.25,.75):
  u=xy0*(1-f)+xy1*f;t=rr0*(1-f)+rr1*f
  for h in (.2,.5,.8):
   z=slot_sill+(right['modeled_lintel_rel_m']-slot_sill)*h
   rays.append({'origin_m':[*list(u+np.array(T.U)),z],'target_m':[*list(t),z]})
 fits.append({'side':side,'source_wall_segment':seg,'source_wall_segment_xyz_endpoints':[P[seg].tolist(),P[seg+1].tolist()],'source_wall_ground_rel_m':p['source_ground_min_rel_m'],'source_wall_eave_rel_m':float(P[seg,2]),'modeled_cross_bounds_m':[lo,hi],'modeled_cross_center_m':c0,'modeled_cross_width_m':wid,'documentary_predicted_cross_bounds_m':[pred_lo,pred_hi],'conservative_source_segment_width_trim_m':trim,'held_pred_center_m':heldc,'held_pred_width_m':heldw,'held_center_resid_m':abs(heldc-c0),'held_width_resid_m':abs(heldw-wid),'outer_opening_xy_m':[xy0.tolist(),xy1.tolist()],'recessed_xy_m':[rr0.tolist(),rr1.tolist()],'model_recess_depth_m':recess,'modeled_visible_slot_sill_rel_m':slot_sill,'source_existing_central_sill_rel_m':right['modeled_sill_rel_m'],'source_existing_central_lintel_rel_m':right['modeled_lintel_rel_m'],'actual_predeclared_slot_rays':rays})
# Direct structural LiDAR corroboration of source curved wall on observed
# flank only: actual samples near source surface and z32..44, not opening
# depth measurement. Outer flank sparse, photo and map only.
L=np.load(D/'lidar_trocadero_crop_cp5_05m_open.npz');q=L['local_xyz_m'];cl=L['classification'];s,c=((q[:,:2]-T.A)@np.array([T.U,T.V]).T).T;z=q[:,2];front=SC[34:53];p0=np.interp(c,front[:,1],front[:,0])
H=(np.floor((c+60)/.5).astype(int)*13+np.floor(z/.5).astype(int)*19)%5==0
m=(c>=35.84)&(c<=44.4)&(z>=32)&(z<=44)&np.isin(cl,[1,6])&(abs(s-p0)<.3)
# report selected direct front-near support, not unfiltered facade accuracy.
ground=[]
for a,b in [(43.5,44.4),(49.,49.9)]:
 g=(c>=a)&(c<=b)&(s>=-34)&(s<=-30)&(cl==2);assert g.sum()==16
 ground.append({'cross_range_m':[a,b],'class2_points':int(g.sum()),'z_quantiles_05_50_95_m':np.quantile(z[g],[.05,.5,.95]).tolist()})
source_fit={'visible_base_ground_samples':ground,'selected_structural_points_30cm':int(m.sum()),'train':int((m&~H).sum()),'held':int((m&H).sum()),'held_abs_source_contour_p90_m':float(np.quantile(abs(s[m&H]-p0[m&H]),.9)),'limits':'Points selected within30cm of existing map contour, corroboration only; sparse outer flank and actual recess depths not measured.'}
O={'source':'Separate actual right BD TOPO facade contour Open Licence 2.0, PVP municipal detail curve12911653 ODbL in newly archived source survey, three CC BY2.0 documentary photos in proof/cascade_reference_sources_cp35.json. No image pixels or decoration included.','source_full_facade_width_m':span,'existing_central_glazing_cross_center_m':center,'source_documentary_approx_ratios':rows,'slots':fits,'source_structural_direct_corroboration':source_fit,'limits':'Source photographs show narrow dark flanking vertical slots distinct from central pane, but exact function/depth/finish unknown. Model source plan-bounded 0.42m interior recess and original dark dielectric backing only from visible local terrace top z27.20 to documentary-aligned central lintel; unknown hidden lower extent not modeled. Preserve central pane and roof, no copied inscriptions/artwork.'}
(D/'palace_flanking_recess_cp56.json').write_text(json.dumps(O,indent=2)+'\n');print([(q['side'],q['modeled_cross_center_m'],q['modeled_cross_width_m'],q['held_center_resid_m'],q['held_width_resid_m'])for q in fits]);print(source_fit)
