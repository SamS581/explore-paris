"""Recover independently mapped central tall glazed bays, not generic mirrors.
Documentary source photographs corroborate width/height proportions only;
exact wall plan from IGN roof contour, glass recess/profile is modeled.
"""
import json,pathlib,numpy as np,shapely
from shapely.geometry import Polygon
import terrace_cp2 as T
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
S=json.load(open(D/'bdtopo_roof_pilot_cp5_open.json'))['measured_roof_pieces']
# Actual separate curved front plan edges. Source roof contours from
# independent right and left BD TOPO geometries, not mirroring one side.
cases=[('right','BATIMENT0000000245168717',42,44,34,52),('left','BATIMENT0000000253247092',51,54,43,62)]
# Approximate manually annotated photograph spans in 960px documentary
# sources; not calibrated photogrammetry, no photographic pixels rendered.
photos={
'right':[
 {'file':'cascade_xiquinho_2017_01_cp35_preview.jpg','glazing_x':[651,679],'pavilion_front_x':[619,726],'glazing_y':[153,217],'wall_y':[145,223]},
 {'file':'cascade_xiquinho_2017_02_cp35_preview.jpg','glazing_x':[584,607],'pavilion_front_x':[548,645],'glazing_y':[136,193],'wall_y':[127,195]},
 {'file':'cascade_xiquinho_2017_03_cp35_preview.jpg','glazing_x':[813,838],'pavilion_front_x':[775,875],'glazing_y':[177,232],'wall_y':[170,234]}],
'left':[
 {'file':'cascade_xiquinho_2017_01_cp35_preview.jpg','glazing_x':[266,291],'pavilion_front_x':[221,336],'glazing_y':[151,217],'wall_y':[145,222]},
 {'file':'cascade_xiquinho_2017_02_cp35_preview.jpg','glazing_x':[240,259],'pavilion_front_x':[193,293],'glazing_y':[126,189],'wall_y':[119,191]},
 {'file':'cascade_xiquinho_2017_03_cp35_preview.jpg','glazing_x':[491,510],'pavilion_front_x':[452,549],'glazing_y':[187,241],'wall_y':[180,243]}]}
out=[]
for side,sourceid,i0,i1,b0,b1 in cases:
 q=next(x for x in S if x['source_id']==sourceid);xyz=np.array(q['roof_rings_xyz_m'][0]);xy=xyz[:,:2];poly=Polygon(xy)
 p=xy[i0:i1+2];p1=p-np.array(T.U)*.42
 assert poly.covers(shapely.LineString(p)) and poly.covers(shapely.LineString(p1)),(side,p,p1)
 sc=(xy-T.A)@np.array([T.U,T.V]).T;w=abs(sc[i1+1,1]-sc[i0,1]);full=abs(sc[b1,1]-sc[b0,1])
 source_roof=float(np.median(xyz[:,2]));source_z=float(q['source_ground_min_rel_m']);sill=source_z+1.25;lintel=source_roof-3.60
 projected_ratio=w/full;height_ratio=(lintel-sill)/(source_roof-source_z)
 for a in photos[side]:
  a['observed_width_ratio']=np.diff(a['glazing_x'])[0]/np.diff(a['pavilion_front_x'])[0]
  a['observed_height_ratio']=np.diff(a['glazing_y'])[0]/np.diff(a['wall_y'])[0]
  assert abs(a['observed_width_ratio']-projected_ratio)<.08 and abs(a['observed_height_ratio']-height_ratio)<.08
 probes=[]
 for i,p0,p1a,r0,r1 in zip(range(i0,i1+1),p[:-1],p[1:],p1[:-1],p1[1:]):
  for f in (.28,.72):
   edge=(1-f)*p0+f*p1a;glass=(1-f)*r0+f*r1
   for zz in (sill+.27*(lintel-sill),sill+.62*(lintel-sill)):
    probes.append({'source_edge_index':i,'outside_xy_m':(edge+np.array(T.U)*.9).tolist(),'glazing_target_xy_m':glass.tolist(),'target_z_m':zz})
 out.append({'side':side,'source_piece_id':sourceid,'source_selected_segments':list(range(i0,i1+1)),'source_edge_xy_m':p.tolist(),'modeled_recess_xy_m':p1.tolist(),'modeled_recess_depth_m':.42,'source_chord_width_m':w,'source_arc_length_m':sum(float(np.linalg.norm(b-a))for a,b in zip(p,p[1:])),'source_full_front_chord_width_m':full,'source_ground_min_rel_m':source_z,'source_eave_rel_m':source_roof,'modeled_sill_rel_m':sill,'modeled_lintel_rel_m':lintel,'modeled_aperture_width_ratio':projected_ratio,'modeled_aperture_height_ratio':height_ratio,'independent_photo_approx_proportions':photos[side],'predeclared_actual_rays':probes})
j={'source':'Independent official IGN BD TOPO roof source contour pieces Open Licence 2.0 and three CC BY 2017 documentary photo views (proof/cascade_reference_sources_cp35.json). The legacy generic renderer skipped sub-4m curved edges, leaving central tall glaze absent.','facades':out,'limits':'Three photo views taken that day from distinct positions, approximate width/height annotations not calibrated projection errors. Exact source curved facade wall plan and eave retained; aperture sill, lintel, 42cm recess, windows/mullion subdivisions are original bounded model inferred from photographs, not measured glass or artwork. Left front bay uses independent map outline and independently visible photos; no left roof geometry or false mirror.'}
(D/'palace_glazing_fit_cp42.json').write_text(json.dumps(j,indent=2)+'\n');print([(q['side'],q['source_chord_width_m'],q['source_arc_length_m'],q['modeled_aperture_width_ratio'],q['modeled_aperture_height_ratio'],len(q['predeclared_actual_rays']))for q in out])
