"""Actual visible CP68 municipal sidewalk source material qualification.
CP69 north asphalt falsified; source polygons now match 2590 actual foreground
ortho first hits. Generic CC0 fine aggregate, no claims exact paving composition.
"""
import pathlib,json,gzip,hashlib,numpy as np,collections
import shapely
from shapely.geometry import Polygon,Point,box
from shapely.ops import unary_union
from PIL import Image
import terrace_cp2 as T
from acquire_terrain import to_xy
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
def gz(path):return json.load(gzip.open(path,'rt'))
M=gz(D/'distal_paving_intersect_trottoirs-emprises_cp69.json.gz');S=gz(D/'distal_paving_trottoirs-emprises_cp69.json.gz')
assert 'ODbL' in S['license']
def poly(r):return Polygon([T.station(to_xy(*q))for q in r['geo_shape']['geometry']['coordinates'][0]])
# Exact two municipal local right-side sidewalk polygons. Crop bounds beyond
# all actual sampled first-hit targets, no assumption beyond local source.
P=[poly(M['records'][i])for i in (1,2)];roi=unary_union(P).intersection(box(175,19,205,33));assert roi.is_valid
A=gz(F/'distal_road_identity_cp69.json.gz');cnt=collections.Counter();points=[];target=[]
for camera,c in A['cameras'].items():
 for r in c['pixels']:
  yes=r.get('object')=='IGN terrain, 25 m grid, ground datum at tower'and r.get('material_name')=='IGN open BD ORTHO aerial surface texture' and roi.covers(Point(r['station_cross_m']))
  if yes:
   assert r['view_front'];target.append({'camera':camera,'pixel_xy':r['pixel_xy'],'actual_CP68_face':r['face'],'station_cross_m':r['station_cross_m'],'hit_m':r['hit_m']})
   if roi.boundary.distance(Point(r['station_cross_m']))>.20:points.append(r['station_cross_m'])
  cnt[(camera,bool(yes))]+=1
assert len(target)==2590,cnt
# Uniform 0.3m spatial cells avoid many clustered nearby perspective samples.
cells=np.unique(np.floor(np.array(points)/.3).astype(int),axis=0)*.3+.15;epochs={};E=json.load(open(F/'distal_exterior_ortho_epochs_cp63.json'))
def linear(m):
 m=np.asarray(m)/255.;return np.where(m<=.04045,m/12.92,((m+.055)/1.055)**2.4)
for e in E:
 a=np.asarray(Image.open(R/'references'/e['file']).convert('RGB'));x,y,u,v=e['bounds_xy_m'];samples=[]
 for S,C in cells:
  xx,yy=T.xy(S,C)
  if not x<xx<u or not y<yy<v:continue
  ix=int((xx-x)/(u-x)*a.shape[1]);iy=int((v-yy)/(v-y)*a.shape[0]);samples.append(np.median(a[max(0,iy-1):iy+2,max(0,ix-1):ix+2],axis=(0,1)))
 med=np.median(samples,0);lin=linear(med);epochs[e['epoch_layer']]={'n':len(samples),'median_rgb8':med.tolist(),'relative_linear_green':(lin/lin[1]).tolist(),'median_linear_rgb':lin.tolist()}
# Relative tone vs existing mapped north road asphalt reference, not absolute
# reflectance. Two orhto epochs train, later epoch only held. Independently
# dated documentary image shows comparable fine aggregate light-grey surface.
road=json.load(open(D/'distal_north_road_source_cp69.json'))['source_epochs']
train=('2017','2016-2020');rel=np.median([epochs[k]['relative_linear_green']for k in train],axis=0);green_ratio=float(np.median([epochs[k]['median_linear_rgb'][1]/linear(road[k]['median_rgb8'])[1]for k in train]))
nominal=.108*green_ratio*rel
# Native asphalt scan used as generic fine-aggregate microtexture, not an
# asserted actual binder or exact stone mineral. Photo comparisons are
# nonradiometric and right sidewalk is opposite side, visual corroboration.
ref=R/'references/distal_palais_discoa340_2022_cp68.jpg';a=np.asarray(Image.open(ref));ref_regions={'road1':(180,570,330,625),'road2':(340,625,460,685),'near_right_walk':(675,630,740,687),'right_walk2':(700,550,748,575),'left_lawn_side_walk':(10,535,90,543)}
photo={}
for n,(x,y,u,v)in ref_regions.items():
 med=np.median(a[y:v,x:u].reshape(-1,3),0);photo[n]={'rect_xyxy':[x,y,u,v],'median_rgb8':med.tolist()}
scan=json.load(open(F/'normalized_scan_material_cp19.json'))['materials']['garden_asphalt'];tint=nominal/np.array(scan['median_source_linear'])
assert .09<nominal[1]<.16 and .7<rel[0]<1.3 and .6<rel[2]<1.3
O={'baseline_cp68':'34dc30d8f6842eaeacbd8e963405afa85ecd74e2','source_sidewalk_intersect_file':'distal_paving_intersect_trottoirs-emprises_cp69.json.gz','source_sidewalk_intersect_sha256':hashlib.sha256((D/'distal_paving_intersect_trottoirs-emprises_cp69.json.gz').read_bytes()).hexdigest(),'source_license':'Ville de Paris Plan de Voirie ODbL','source_polygon_indices':[1,2],'source_sidewalk_roi_geojson':shapely.geometry.mapping(roi),'source_polygon_local_area_m2':roi.area,'source_actual_audit_sha256':hashlib.sha256((F/'distal_road_identity_cp69.json.gz').read_bytes()).hexdigest(),'actual_visible_source_target_count':len(target),'actual_pixel_classes':[{'camera':k[0],'target':k[1],'count':v}for k,v in cnt.items()],'exact_actual_source_targets':target,'orthophoto_epochs':epochs,'training_relative_hue':rel.tolist(),'training_green_ratio_vs_mapped_road':green_ratio,'held_2021_2023_relative_hue':epochs['2021-2023']['relative_linear_green'],'candidate_nominal_linear_rgb':nominal.tolist(),'candidate_scan_tint':tint.tolist(),'documentary_2022_source_sha256':hashlib.sha256(ref.read_bytes()).hexdigest(),'photo_relative_color_diagnostic':photo,'candidate_material':'Poly Haven asphalt_03 CC0 fine aggregate microtexture analogue 2m; source class sidewalk, composition and reflectance unknown. No discrete slab lines invented. Physical normalized hue/scale only, no source image pixels embedded.','limits':'Exact mapped sidewalk footprint and actual foreground hits, source crop bounded beyond targets. Retain all existing non-ortho material, including lawn and asphalt. No grade, curb, fence, lighting or camera changes. Relative source aerial color includes lighting and seasonal differences; recent epoch held but not absolute reflectance validation. Source documentary photo only class/appearance corroboration.'}
(D/'distal_sidewalk_source_cp71.json.gz').write_bytes(gzip.compress(json.dumps(O,separators=(',',':')).encode(),mtime=0));print({k:v for k,v in O.items()if k not in ('exact_actual_source_targets','source_sidewalk_roi_geojson')})
