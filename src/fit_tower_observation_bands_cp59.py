"""Independent source-proportional visible exterior bands. No engineering or interior reconstruction."""
import json,hashlib,pathlib
from PIL import Image
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';P=R/'references'
# Fixed manual display-pixel annotations in reproducible crops. x and y
# resizing factors stored separately to avoid distorted preview ratios.
S=[
 {'name':'discoa340_2022','file':'discoa340_2022_cc_by_sa_4_preview.jpg','sha256':'fd510ec75f5fb1e870940936d3094db8e32cdeb780b2c0de3d3c1af51efd4b81','author':'DiscoA340','license':'CC BY-SA 4.0','source':'https://commons.wikimedia.org/wiki/File:Eiffel_Tower_seen_from_Trocad%C3%A9ro_Gardens.jpg','image_size':[960,1280],'role':'modern training','measurements':[
 {'band':'first_fascia','crop_xyxy':[345,900,755,1030],'display_wh':[600,260],'width_px':[40,572],'height_px':[156,215],'nominal_envelope_width_m':68.93},
 {'band':'first_glazing','crop_xyxy':[345,900,755,1030],'display_wh':[600,260],'width_px':[40,572],'height_px':[85,154],'nominal_envelope_width_m':68.93},
 {'band':'second_fascia','crop_xyxy':[410,615,660,800],'display_wh':[500,370],'width_px':[60,455],'height_px':[188,236],'nominal_envelope_width_m':40.17},
 {'band':'summit_enclosed','crop_xyxy':[465,25,580,145],'display_wh':[230,240],'width_px':[47,192],'height_px':[76,115],'nominal_envelope_width_m':16.59}]},
 {'name':'schomburg_2005','file':'schomburg_2005_cc_by_sa_3.jpg','sha256':'92dec7f69f577b1537d33806753e0a5416f5134dfba68ceea7f0736bd6b3c8e3','author':'J.M. Schomburg','license':'CC BY-SA 3.0','source':'https://commons.wikimedia.org/wiki/File:Eiffel_trocadero_i.jpg','image_size':[1000,1504],'role':'held old fascia only; glazing remodelled later','measurements':[
 {'band':'first_fascia','thumbnail_wh':[479,720],'crop_xyxy':[158,406,320,460],'display_wh':[486,162],'width_px':[84,400],'height_px':[94,126],'nominal_envelope_width_m':68.93},
 {'band':'second_fascia','thumbnail_wh':[479,720],'crop_xyxy':[191,330,287,370],'display_wh':[288,120],'width_px':[56,234],'height_px':[68,95],'nominal_envelope_width_m':40.17}]},
 {'name':'svendsen_2001','file':'svendsen_2001_cc_by_sa_3.jpg','sha256':'d4f28c42a80c053963fb5dd34a3c6418eea573fe5ff9a6b4d6e4d09265a90bc7','author':'Peter L. Svendsen','license':'CC BY-SA 3.0','source':'https://commons.wikimedia.org/wiki/File:Eiffel_Tower_from_Place_du_Trocad%C3%A9ro.jpg','image_size':[2100,3490],'role':'held old fascia only; first fascia underside dark shadow uncertainty','measurements':[
 {'band':'first_fascia','thumbnail_wh':[433,720],'crop_xyxy':[142,406,290,460],'display_wh':[444,162],'width_px':[55,383],'height_px':[58,105],'nominal_envelope_width_m':68.93},
 {'band':'second_fascia','thumbnail_wh':[433,720],'crop_xyxy':[173,330,259,370],'display_wh':[258,120],'width_px':[38,219],'height_px':[31,56],'nominal_envelope_width_m':40.17}]}]
for r in S:
 p=P/r['file'];assert hashlib.sha256(p.read_bytes()).hexdigest()==r['sha256'];assert list(Image.open(p).size)==r['image_size']
 for m in r['measurements']:
  x0,y0,x1,y1=m['crop_xyxy'];W,H=m['display_wh'];sx=W/(x1-x0);sy=H/(y1-y0)
  dx=(m['width_px'][1]-m['width_px'][0])/sx;dy=(m['height_px'][1]-m['height_px'][0])/sy
  m['observed_dimensionless_height_width']=dy/dx;m['nominal_height_proxy_m']=dy/dx*m['nominal_envelope_width_m']
train={m['band']:m['nominal_height_proxy_m']for m in S[0]['measurements']};model={k:round(v,1)for k,v in train.items()}
prior={'first_fascia':3.2,'first_glazing':2.5,'second_fascia':3.,'summit_enclosed':0.}
H=[]
for r in S[1:]:
 for m in r['measurements']:
  k=m['band'];x=m['nominal_height_proxy_m'];H.append({'photo':r['name'],'band':k,'source_height_proxy_m':x,'prior_abs_proxy_error_m':abs(prior[k]-x),'new_abs_proxy_error_m':abs(model[k]-x)})
assert all(r['new_abs_proxy_error_m']<r['prior_abs_proxy_error_m']for r in H)
O={'baseline_cp57':'33992f28ee05593ede514dcc466a6e28788db42e','operator_sources':[
 {'url':'https://www.toureiffel.paris/fr/le-monument/chiffres-cle','facts':'first 57m/4415m²; second115m/1430m²; nominal base125m; current330m'},
 {'url':'https://www.toureiffel.paris/en/explore/second-floor','facts':'lower/upper second-floor levels; restaurant at125m; no exact upper platform envelope stated'},
 {'url':'https://www.toureiffel.paris/en/explore/top','facts':'276m summit, enclosed and open-air levels'},
 {'url':'https://www.toureiffel.paris/en/news/events/redevelopment-first-floor-eiffel-tower','facts':'first floor pavilion and glass-floor modernization, historical exterior appearance not directly transferred'}],
 'source_annotations':S,'prior_nominal_band_heights_m':prior,'training_height_proxies_m':train,'candidate_rounded_height_m':model,'held_exterior_fascia_proxy_checks':H,'fixed_floor_z_m':[57,115,276],'prior_deck_width_m':[68.93,40.17,16.59],'limits':'Ratios from projected width/height and prior calibrated geometric deck widths; perspective/occlusion/shadow, oblique angles and dates bias estimates, NOT survey-grade dimensions or photo match. Older held only stable iron fascias. Candidate rounded from modern image alone. Modern first-floor upper glazing only documented Trocadero-facing side; historical fascia ring generalized. Summit enclosed external band only. No claimed interior, upper second-floor geometry unresolved, no protected night lighting, sculpture, inscription, or projected photos.'}
(D/'tower_observation_bands_cp59.json').write_text(json.dumps(O,indent=2)+'\n');print(json.dumps({'candidate_m':model,'held':H},indent=2))
