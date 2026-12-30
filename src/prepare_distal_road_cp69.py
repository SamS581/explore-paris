"""Source exact mapped north asphalt, separate south sett. No curb/grade correction.
Predeclare true scene-ray targets and local offline prospective coverage only.
"""
import pathlib,json,gzip,hashlib,collections,numpy as np
from shapely.geometry import Polygon,Point,box,LineString
from PIL import Image
import terrace_cp2 as T
from acquire_terrain import to_xy
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
def gz(n):return json.load(gzip.open(D/n,'rt'))
M=gz('distal_paving_intersect_chaussees_cp69.json.gz');W=gz('distal_paving_intersect_trottoirs-emprises_cp69.json.gz');L=gz('distal_paving_chaussees_cp69.json.gz');assert 'ODbL' in L['license']
def p(r):return Polygon([T.station(to_xy(*q))for q in r['geo_shape']['geometry']['coordinates'][0]])
north=p(next(r for r in M['records']if r['objectid']==140706));south=p(next(r for r in M['records']if r['objectid']==140710));assert north.is_valid and south.is_valid
osm=gz('osm_extract_odbl.json.gz');roads={r['source']:r for r in osm['roads']};L0,L1=(roads[k]for k in ('way/472119301','way/994919850'));assert L0['surface']=='asphalt' and L1['surface']=='sett'
q=[LineString([T.station(v)for v in r['path_m']])for r in (L0,L1)];assert q[0].intersection(north).length>150 and q[1].intersection(south).length>25
# Entire actual local source snapshot region; plan boundary exact. Southern
# sett not assimilated into asphalt. North edge crop explicit, not a real seam.
roi=north.intersection(box(175,20,191.45,37));assert roi.area>90
E=json.load(open(F/'distal_exterior_ortho_epochs_cp63.json'));epochs={}
for e in E:
 a=np.asarray(Image.open(R/'references'/e['file']).convert('RGB'));x,y,u,v=e['bounds_xy_m'];samples=[]
 for S in np.arange(176,191.2,.4):
  for C in np.arange(30,37,.4):
   pt=Point(S,C)
   if not roi.covers(pt)or roi.boundary.distance(pt)<.35:continue
   xx,yy=T.xy(S,C)
   if not x<xx<u or not y<yy<v:continue
   ix=int((xx-x)/(u-x)*a.shape[1]);iy=int((v-yy)/(v-y)*a.shape[0]);samples.append(a[iy,ix])
 med=np.median(samples,0);linear=np.where(med/255<=.04045,med/255/12.92,((med/255+.055)/1.055)**2.4);epochs[e['epoch_layer']]={'n':len(samples),'median_rgb8':med.tolist(),'relative_linear_green':(linear/linear[1]).tolist()}
training=np.median([epochs[k]['relative_linear_green']for k in ('2017','2016-2020')],axis=0);held=epochs['2021-2023']['relative_linear_green'];nominal=np.array(training)*.108
A=json.load(open(F/'normalized_scan_material_cp19.json'))['materials']['garden_asphalt'];scan=np.array(A['median_source_linear']);tint=nominal/scan
# Source class supported by municipal polygon and OSM tag plus dated photo.
# Relative RGB nonradiometric: maintain prior validated asphalt nominal green,
# only source-relative hue; independent later ortho not used to tune.
Q=gz('actual_distal_exterior_geometry_cp65.json.gz');C=json.load(open(D/'distal_vertex_grade_cp66.json'));local=[]
for name,o in Q['objects'].items():
 for f in o['local_faces']:
  v=np.array(C['candidate_face_xyz'].get(str(f['face_id']),f['xyz'])if name.startswith('IGN terrain') else f['xyz']);P=Polygon([T.station(p[:2])for p in v])
  if not P.is_valid or P.area<1e-8:continue
  a=P.intersection(roi).area
  if a>1e-7:local.append({'object':name,'face_id':f['face_id'],'material_index':f['material_index'],'source_polygon_overlap_m2':a,'whole_source_covered':P.difference(roi).area<1e-7})
counts=collections.Counter((r['object'],r['material_index'],r['whole_source_covered'])for r in local)
# Fixed sample coordinates on actual raw output. Actual scene ray audit needed
# to identify local foreground target; no image mask or texture projection.
pixels=[(x,y)for y in range(228,360,6)for x in range(3,640,8)]
O={'baseline_cp68':'34dc30d8f6842eaeacbd8e963405afa85ecd74e2','source_road_polygons':[{'id':140706,'surface':'asphalt','osm_source':L0['source'],'mapped_intersect_m':q[0].intersection(north).length},{'id':140710,'surface':'sett','osm_source':L1['source'],'mapped_intersect_m':q[1].intersection(south).length}],'source_road_intersect_file':'distal_paving_intersect_chaussees_cp69.json.gz','source_road_intersect_sha256':hashlib.sha256((D/'distal_paving_intersect_chaussees_cp69.json.gz').read_bytes()).hexdigest(),'source_license':L['license'],'source_north_road_roi_sc_m':list(roi.exterior.coords),'source_north_road_local_area_m2':roi.area,'local_source_overlap_faces':local,'source_epochs':epochs,'training_relative_hue':training.tolist(),'held_recent_relative_hue':held,'candidate_nominal_linear':nominal.tolist(),'candidate_scan_tint':tint.tolist(),'candidate_material':'Poly Haven asphalt_03 CC0, physically scaled2m; source relative training hue, not actual absolute reflectance','fixed_new_actual_pixel_audit_grid_xy':pixels,'limits':'Road polygon and north/south surface distinction explicitly mapped; approximate southern transition local map may differ by 0.7m, never paint south. Source locality bbox clips north end; not claimed material seam. No mesh changed; prospective local face intersection, actual first-hit audit separately required; no curb until grade support. No image pixels embedded.'}
(D/'distal_north_road_source_cp69.json').write_text(json.dumps(O,separators=(',',':'))+'\n');print('local candidate overlaps',counts,'area',roi.area,'training relative',training,'held',held,'pixels',len(pixels))
