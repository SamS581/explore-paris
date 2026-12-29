"""Source-grounded conservative mineral hardscape masks for actual CP25
foreground. These are material-region interpretations, not surveyed paving
polygons or assertions of pedestrian access. No ground geometry replacement."""
import gzip,json,pathlib,hashlib,numpy as np
from shapely.geometry import Polygon,Point
from shapely.ops import unary_union
from PIL import Image
from acquire_terrain import to_xy
import terrace_cp2 as T
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';P=R/'proof';REF=R/'references'
source=json.load(gzip.open(D/'cluster_survey_building_details_cp22.json.gz','rt'))
def plan(id):
 g=next(q for q in source['records']if q['objectid']==id)['geo_shape']['geometry'];return Polygon([to_xy(*p[:2])for p in g['coordinates']])
def box_station(s0,s1,c0,c1):return Polygon([T.xy(s0,c0),T.xy(s1,c0),T.xy(s1,c1),T.xy(s0,c1)])
# Direct mapped stair hardscape polygon, supported by line details and
# independent LiDAR step fit. Does not select CP26 geometry or claim access.
stair=plan(13685672).buffer(-.10)
# Deliberately conservative rectangles traced from the high-detail official
# apron ortho in local station axes. Upper band is stone terrace context,
# including some raised mineral structure; not necessarily a walkable apron.
upper=box_station(46.65,52.25,9.15,17.80)
landing=box_station(52.45,54.80,-13.50,20.00)
pedestals=unary_union([plan(i).buffer(.35)for i in (14084235,13805059)])
basins=unary_union([Polygon(q['ring_m']).buffer(.25)for q in T.BASIN_PLANES])
regions={'mapped_stair_mineral':stair,'upper_hardscape_band':upper,'clear_landing_band':landing}
regions={k:p.difference(pedestals).difference(basins)for k,p in regions.items()}
assert all(p.is_valid and p.area>1 for p in regions.values())
# Ortho is documentary semantic source only; no pixels used as scan/albedo.
meta=json.load(open(P/'apron_ortho_cp28.json'));im=Image.open(REF/'apron_ign_ortho_cp28.jpg').convert('RGB');assert hashlib.sha256((REF/'apron_ign_ortho_cp28.jpg').read_bytes()).hexdigest()==meta['sha256']
W,H=im.size;x0,y0,x1,y1=meta['bounds_xy_m'];img=np.asarray(im);A=json.load(open(P/'foreground_actual_identity_cp28.json'))
summary=[]
for name,p in regions.items():
 lo,hi=np.array(p.bounds[:2]),np.array(p.bounds[2:]);xx,yy=np.meshgrid(np.arange(lo[0],hi[0],.5),np.arange(lo[1],hi[1],.5));q=np.c_[xx.ravel(),yy.ravel()]
 q=np.array([pt for pt in q if p.contains(Point(pt))]);assert len(q)>10
 xy=np.c_[((q[:,0]-x0)/(x1-x0)*W).astype(int),((y1-q[:,1])/(y1-y0)*H).astype(int)];col=img[xy[:,1],xy[:,0]].astype(float)
 green=(col[:,1]>col[:,0]*1.10)&(col[:,1]>col[:,2]*1.12)
 eligible=[]
 for r in A['records']:
  h=r['first']
  if not h or not h['material'] or 'ORTHO' not in h['material'] or not 'source-derived' in h['source_geometry_class']:continue
  v=np.array(h['vertices_m']);face=Polygon(v[:,:2])
  if not face.is_valid or face.area<1e-9:continue
  if p.covers(face)and np.all(v[:,2]>=10.15)and np.all(v[:,2]<12.25) and h['face_slope_deg']<=42:eligible.append(r['pixel_xy'])
 parts=[p]if p.geom_type=='Polygon'else list(p.geoms);rings=[{'outer':list(q.exterior.coords)[:-1],'holes':[list(r.coords)[:-1]for r in q.interiors]}for q in parts]
 summary.append({'name':name,'area_m2':p.area,'ortho_0.5m_grid_samples':len(col),'RGB_median_not_albedo':np.median(col,axis=0).tolist(),'illustrative_green_excess_fraction':float(green.mean()),'actual_cp25_whole_face_eligible_ray_count':len(eligible),'actual_cp25_eligible_ray_pixels':eligible,'rings_xy_m':rings})
j={'source_open_ortho':meta,'source_plan_dataset':source['source_url'],'source_plan_documentary':'PVP DETAIL DE BATI 13685672 stair outline, 14084235 and 13805059 excluded pedestal footprints; all OSM basin outlines excluded. CP26 measured step provenance separate. Upper/landing shapes conservative orthophoto semantic traces, not precise surveyed paving limits. 2016 Ibex73 CC BY-SA4 reverse aerial confirms hardscape and stone terrace character but not exact extents; do not copy source imagery.','material_choice':'Existing provider-verified Poly Haven pavement_01 CC0 1.5m generic mineral scan, consistent with neighboring CP25 paving. Attempted alternative large_floor_tiles_02 manifest returned 403; no unverified asset used.','regions':summary,'limits':'No material assignment to water, vegetation, raised pedestal, unknown lower cascade region, faces crossing semantic boundary, elevations outside 10.15..12.25m or >42degree slopes. Does not claim exact stone species, joint pattern, walkability, or new geometry. All existing topology preserved; conservative unchanged boundary faces.'}
(P/'apron_mineral_mask_cp29.json').write_text(json.dumps(j,indent=2)+'\n')
print(json.dumps([{k:v for k,v in q.items()if k not in ('rings_xy_m','actual_cp25_eligible_ray_pixels')}for q in summary],indent=2))
