"""Visual elevation/arch annotation; not engineering CAD or surveyed structure."""
import json,pathlib,hashlib,numpy as np,math
from PIL import Image
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';P=R/'references';p=P/'eiffel_1887_elevation_cp60_pd.jpg'
sha=hashlib.sha256(p.read_bytes()).hexdigest();assert sha=='e72c1bbb552d23b7d4089e745dfc5baa1904b667b5301f1697cea58488834082'
assert hashlib.sha1(p.read_bytes()).hexdigest()=='793fc480ba3a0d1ca2d22dcbc5e56b435061fa09';assert Image.open(p).size==(4580,3194)
# Annotated display grid, each panel independently normalized by 57m first
# floor and 125m outer base. Left elevation train; right diagram held.
# Midline/grade uncertainty ~2-4px, visual trace no exact CAD claim.
train={'crop_xyxy':[510,2240,1350,2800],'display_wh':[800,533],'base_outer_x':[30,772],'ground_y':470,'first_floor_y':128,
       'arch_inner_y_left_right':[[450,177,624],[425,178,625],[400,183,619],[375,193,610],[350,207,594],[325,225,576],[300,247,553],[275,277,524],[250,323,479]],'arch_inner_apex_y':236,'arch_outer_apex_y':215,'stone_pedestal_inner_ground_x':[177,624]}
held={'crop_xyxy':[3120,2250,3970,2800],'display_wh':[800,518],'base_outer_x':[52,775],'ground_y':450,'first_floor_y':104,
      'arch_inner_y_left_right':[[450,190,642],[425,191,640],[400,195,636],[375,202,629],[350,214,617],[325,229,602],[300,250,582],[275,276,555],[250,313,517],[225,366,466]],'arch_inner_apex_y':220}
def convert(r):
 sx=(r['base_outer_x'][1]-r['base_outer_x'][0])/125;sy=(r['ground_y']-r['first_floor_y'])/57;r['px_per_m_independent_xy']=[sx,sy]
 a=np.asarray(r['arch_inner_y_left_right']);r['arch_inner_z_radius_m']=np.column_stack([(r['ground_y']-a[:,0])/sy,(a[:,2]-a[:,1])/(2*sx)]).tolist();r['inner_apex_rel_z_m']=(r['ground_y']-r['arch_inner_apex_y'])/sy
 return np.array(r['arch_inner_z_radius_m'])
A=convert(train);B=convert(held)
# fit training radius at grade and height with fixed semi-elliptical curve;
# account near vertical springing. fit robust over predeclared independent
# source points and apex; prior curve starts at z7, address only common z>=7.
best=None
for rx in np.arange(36.5,39.51,.05):
 for H in np.arange(38.5,40.01,.05):
  if H<=max(A[:,0]):continue
  pred=rx*np.sqrt(1-(A[:,0]/H)**2);e=np.sqrt(np.mean((pred-A[:,1])**2)+(H-train['inner_apex_rel_z_m'])**2)
  if best is None or e<best[0]:best=(e,float(rx),float(H))
err,rx,H=best;rx=round(rx,2);H=round(H,2);oldrx=42.;oldH=42.;oldz=7.
def radius(z):return rx*np.sqrt(np.maximum(0,1-(z/H)**2))
def prior(z):return oldrx*np.sqrt(np.maximum(0,1-((z-oldz)/(oldH-oldz))**2))
r=[]
for z,x in B:
 if z<7 or z>=min(H,oldH):continue
 r.append({'source_z_m':float(z),'held_source_halfspan_m':float(x),'old_halfspan_m':float(prior(z)),'candidate_halfspan_m':float(radius(z)),'old_abs_residual_m':float(abs(prior(z)-x)),'new_abs_residual_m':float(abs(radius(z)-x))})
er0=float(np.median([x['old_abs_residual_m']for x in r]));er1=float(np.median([x['new_abs_residual_m']for x in r]))
assert er1<er0 and len(r)>=5
# Modern independent photo visual ratio of arch opening crown down to
# visible springing not fully observed (trees/foreground), so no metric
# grade or exact depth from photograph. Scene shape evidence only.
outerZ=(train['ground_y']-train['arch_outer_apex_y'])/train['px_per_m_independent_xy'][1];th=round(outerZ-train['inner_apex_rel_z_m'],2)
ped=(125/2-rx);oldbase=16.6 # actual old square box; source elevation footprint proxy
O={'baseline_cp59':'defd9973cb95b28540c858071befd164a1810540','source':{'author':'Büro Gustave Eiffel','year':1887,'license':'Public Domain Mark 1.0','license_url':'https://creativecommons.org/publicdomain/mark/1.0/','page':'https://commons.wikimedia.org/wiki/File:Eiffel_Tower_plans_01.jpg','file_url':'https://upload.wikimedia.org/wikipedia/commons/f/ff/Eiffel_Tower_plans_01.jpg','sha256':sha,'published_sha1':'793fc480ba3a0d1ca2d22dcbc5e56b435061fa09','size_bytes':p.stat().st_size},'operator_source':{'url':'https://www.toureiffel.paris/en/the-monument/history','description':'Decorative monumental arches connecting columns and first floor, stone pedestals'},'operator_dimensions':'125m nominal base and 57m first floor, https://www.toureiffel.paris/fr/le-monument/chiffres-cle','modern_visual_source':'DiscoA340 2022 CC BY-SA 4.0, source verified CP59, demonstrates open spandrel lattice above arch; lower springing obscured, no metric measurement','training_left_elevation':train,'held_right_diagram_same_sheet':held,'fit_inner_halfspan_m':rx,'fit_inner_apex_z_m':H,'fit_training_joint_RMS_m':err,'candidate_visible_arch_band_radial_width_m_from_apex':th,'prior_arch_centerline_halfspan_m':oldrx,'prior_arch_centerline_apex_z_m':oldH,'prior_arch_centerline_spring_z_m':oldz,'held_common_z_comparison':r,'held_old_median_halfspan_abs_error_m':er0,'held_new_median_halfspan_abs_error_m':er1,'source_pedestal_width_proxy_m':ped,'prior_pedestal_width_m':oldbase,'limits':'Original elevation and second diagram are different depictions on same 1887 source sheet, not independent survey datasets; independent contemporary photo qualitative only. Approx manually traced visual outer/inner lines, horizontal and vertical scale separately. Prior centerline rather than exact mesh inner edge proxy; source camera distortion, dating, arch depth/true grade unresolved. No construction accuracy. Need actual component support/route and no overlap gates before geometry selection.'}
(D/'tower_arch_source_fit_cp60.json').write_text(json.dumps(O,indent=2)+'\n');print(json.dumps({'radius':rx,'apex':H,'thickness':th,'source_pedestal_proxy':ped,'old_held_median':er0,'new_held_median':er1,'n':len(r)},indent=2))
