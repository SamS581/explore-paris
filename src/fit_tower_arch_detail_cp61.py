"""Read original Plate XI visual dimensions and compare modern documentary face.
No engineering reconstruction, and no texture from either reference.
"""
import json,pathlib,hashlib,math,runpy
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';P=R/'references'
q=runpy.run_path(str(R/'src/acquire_eiffel_arch_details_cp61.py'));files=[]
for name,region,size,sha,wh in q['S']:
 p=P/name;files.append({'file':name,'sha256':sha,'bytes':p.stat().st_size,'dimensions':list(wh),'iiif_url':f"{q['base']}/{region}/{size}/0/default.jpg"})
old=json.load(open(D/'tower_arch_source_fit_cp60.json'));assert old['fit_inner_halfspan_m']==38.1 and old['fit_inner_apex_z_m']==39 and old['candidate_visible_arch_band_radial_width_m_from_apex']==3.5
# Native drawing label "Rayon 38.064", fig14 alongside a panel
# bottom width "~2.5488". Fig14/18 show deep chord plates, not round
# tubes. The exact dimension denotes the drawn structural curve, not
# verified aperture; retain CP60 nominal aperture fit.
radius_label=38.064;panel_nom=2.548
N=round(math.pi*math.sqrt((38.1**2+39.0**2)/2)/panel_nom)
assert N==48
modern=P/'discoa340_2022_cc_by_sa_4_preview.jpg';assert hashlib.sha256(modern.read_bytes()).hexdigest()=='fd510ec75f5fb1e870940936d3094db8e32cdeb780b2c0de3d3c1af51efd4b81'
O={'baseline_cp59':'defd9973cb95b28540c858071befd164a1810540','rejected_cp60':'1a0abb28a059dabade2290b531ab6ba8f6395364','source':{'author':'Gustave Eiffel','title':'La tour de trois cents mètres, Planches, Plate XI','year':1900,'institution':'ETH-Bibliothek Zürich, Rar 9704','doi':'https://doi.org/10.3931/e-rara-28271','catalogue':'https://www.e-rara.ch/zut/content/titleinfo/8976346','license':'Public Domain Mark','license_url':'https://creativecommons.org/publicdomain/mark/1.0/','manifest':'https://www.e-rara.ch/i3f/v20/8976346/manifest','files':files},'visible_source_details':{
 'figure_1_2':'Two parallel decorative arch beams; outer faces 1 and 4 ornamented, inner faces 2 and 3 differently braced; upper connection / cross braces. Single planar CP60 cannot represent this obvious depth.',
 'figure_14':'Panel visible lower radius annotation 38.064, panel width near 2.5488; chord web labels around 600/638mm; curved open ornaments and V bars.',
 'figure_17_18':'Plan chord and nondecorated open face panel, interlaced diagonal bracing, no opaque solid infill.',
 'figure_21_24_25':'Cross section across pair has visible 15.00m label. Fig24/25 transverse ties near summit; depth direction placement relative to original map/ground remains inferred.'},
 'historical_nominal_radius_label_m':radius_label,'cp60_radial_envelope_m':[38.1,39.,3.5],'radius_label_vs_prior_fit_abs_m':abs(38.1-radius_label),'nominal_panel_span_m':panel_nom,'candidate_arc_bays':N,'nominal_pair_separation_m':15.,'candidate_girder_face_depth_m':.60,'candidate_radial_chord_height_m':.64,'candidate_chord_plate_depth_m':.16,'candidate_web_round_radius_m':.15,'candidate_modern_ornamental_approx_max_abs_theta_rad':1.0,'candidate_front_plane_y_ground_m':53.60,'candidate_front_plane_y_at_51_4m':34.0,'candidate_upper_cross_tie_x_m':[-20,-10,0,10,20],
 'modern_visual_source':{'page':'https://commons.wikimedia.org/wiki/File:Eiffel_Tower_seen_from_Trocad%C3%A9ro_Gardens.jpg','author':'DiscoA340','license':'CC BY-SA 4.0','sha256':hashlib.sha256(modern.read_bytes()).hexdigest(),'crop_xyxy':[325,985,795,1240],'observations':'Visible bright front decorative arch, thick dark open rear plane behind it, positive open space in web; lower springings partially hidden. No metric depth estimate or matched source pixel claim.'},
 'limits':'Original detail dimensions are historical drawn structural members, not current as-built survey. 15m nominal transverse separation from original Fig21; plane slope/position is modeled to match existing source-bounded supports and CP59 upper face, explicitly inferred. 0.64m chord visual plate, 0.60m individual girder depth and ~48 bays source proportional; no exact engineering connection, rivet, literal ornament or hidden interior. Open V/X webs only, no solid opaque sheet across arches; source image no pixels embedded.'}
(D/'tower_arch_detail_cp61.json').write_text(json.dumps(O,indent=2)+'\n');print('source detail fit',N,'bays, radius label delta',O['radius_label_vs_prior_fit_abs_m'],'m')
