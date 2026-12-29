"""Measured IGN BD TOPO eaves and declared building material/floor metadata
for geometrically corroborated OSM context buildings. No actual photograph
surface transfer or invented roof-ridge height."""
import gzip,json,pathlib,collections,math
import numpy as np
from shapely.geometry import Polygon
import shapely
import terrace_cp2 as t
ROOT=pathlib.Path(__file__).resolve().parents[1]
P0=ROOT/'data/osm_extract_odbl.json';G=json.load(open(P0))if P0.exists()else json.load(gzip.open(str(P0)+'.gz','rt'))
osm={r['source']:r for r in G['buildings']}
A=json.load(gzip.open(ROOT/'data/bdtopo_cp5_open.json.gz','rt'))['features'];P={x['properties']['cleabs']:x['properties']for x in A};J=json.load(gzip.open(ROOT/'proof/bdtopo_alignment_cp5.json.gz','rt'))['matches']
T=json.load(open(ROOT/'data/terrain_ign_open.json'));DET=json.load(open(ROOT/'data/terrain_detail_ign_open.json'));datum=T['anchors']['tower']['elevation_m']
def grid(p,Q):
 x,y=p;d=Q['step_m'];nx,ny=Q['nx'],Q['ny'];a=(x-Q['x0'])/d;b=(y-Q['y0'])/d
 if not(0<=a<=nx-1 and 0<=b<=ny-1):return None
 i,j=min(nx-2,int(a)),min(ny-2,int(b));u,v=a-i,b-j;Z=Q['z_m'];return ((1-u)*(1-v)*Z[j*nx+i]+u*(1-v)*Z[j*nx+i+1]+(1-u)*v*Z[(j+1)*nx+i]+u*v*Z[(j+1)*nx+i+1])
wallmap={'1':'stone','2':'millstone','3':'concrete','4':'brick','5':'block','6':'wood','9':'other'}
roofmap={'1':'tile','2':'slate','3':'zinc_or_aluminum','4':'concrete','9':'other'}
def decode(code,m):return sorted({m.get(c,'unknown')for c in str(code or '')if c in m})
records=[];rejected=collections.Counter();tagged=[];lidar_compare=[]
LD=np.load(ROOT/'data/lidar_trocadero_crop_cp5_05m_open.npz');P1=LD['local_xyz_m'][LD['classification']==6]
LD=np.load(ROOT/'data/lidar_fountain_crop_cp8_05m_open.npz');P2=LD['local_xyz_m'][LD['classification']==6]
C=np.vstack([P1,P2]);sc=(C[:,:2]-np.array(t.A))@np.array([t.U,t.V]).T
# Temporary event enclosure over mapped fountain, explicitly excluded.
C=C[~((sc[:,0]>96)&(sc[:,0]<190)&(sc[:,1]>-20)&(sc[:,1]<15))]
for r in J:
 if r['name']=='Palais de Chaillot':continue
 if r['matched_union_fraction']<.85 or r['valid_roof_piece_area_fraction_approx']<.8:rejected['weak_osm_coverage']+=1;continue
 s=max(r['source_pieces'],key=lambda x:x['intersection_m2']);p=P[s['id']]
 if s['osm_covered_fraction_by_piece']<.65 or s['source_covered_fraction']<.65:rejected['ambiguous_multiple_piece']+=1;continue
 if s['source_altimetric_precision_m'] is None or s['source_altimetric_precision_m']>3 or s['source_roof_z_median']is None or p['construction_legere'] or not s['source_height_m'] or not 3<=s['source_height_m']<=55:rejected['missing_or_low_precision_height']+=1;continue
 b=osm.get(r['osm_id'])
 if not b:rejected['osm_geometry_missing']+=1;continue
 poly=Polygon(b['ring_m'])
 if not poly.is_valid or poly.area<15:rejected['invalid_polygon']+=1;continue
 gz=[grid(v,DET)or grid(v,T)for v in b['ring_m']];gz=[k for k in gz if k is not None]
 if not gz:rejected['no_independent_ground']+=1;continue
 terrain=min(gz);source_base=s['source_ground_min_m'];eave=s['source_roof_z_median'];h=eave-source_base if source_base is not None else None
 if h is None or h<2.5 or h>60 or abs(source_base-terrain)>4:rejected['independent_ground_disagreement']+=1;continue
 # Preserve known OSM explicit height as potential ridge, not blindly replace
 # tall historic landmarks or a different source epoch. Eave and overall
 # height are not interchangeable.
 osm_height=b['height_m'];explicit_height=b['height_basis']=='OSM height'
 if explicit_height and abs(h-osm_height)>8:rejected['explicit_height_disagreement']+=1;continue
 floors=p['nombre_d_etages'];floor_ok=isinstance(floors,(int,float)) and 1<=floors<=18 and 2.25<=h/floors<=5.2
 wall=decode(p['materiaux_des_murs'],wallmap);roof=decode(p['materiaux_de_la_toiture'],roofmap)
 rec={'osm_id':r['osm_id'],'source_ign_building':s['id'],'source_area_overlap':r['matched_union_fraction'],'dominant_source_overlap':s['osm_covered_fraction_by_piece'],'source_covered_fraction':s['source_covered_fraction'],'source_eave_abs_m':eave,'source_base_abs_m':source_base,'source_eave_rel_m':eave-datum,'source_base_rel_m':source_base-datum,'eave_height_m':h,'prior_height_m':osm_height,'prior_height_basis':b['height_basis'],'independent_ground_min_abs_m':terrain,'ground_difference_m':source_base-terrain,'nominal_altimetric_precision_m':s['source_altimetric_precision_m'],'floor_count_declared':floors if floor_ok else None,'wall_material_declaration':wall,'roof_material_declaration':roof,'wall_code':p['materiaux_des_murs'],'roof_code':p['materiaux_de_la_toiture'],'source_limit':'Measured eave envelope, not roof apex or exact facade/window layout. Declared structural materials not necessarily exterior finish.'}
 # Local independent airborne class6 lower roof quantile is only a geometric
 # corroboration when sufficient interior returns exist, not direct eave scan.
 bb=poly.bounds;mask=(C[:,0]>=bb[0])&(C[:,0]<=bb[2])&(C[:,1]>=bb[1])&(C[:,1]<=bb[3])
 q=C[mask];q=q[shapely.contains_xy(poly,q[:,0],q[:,1])]
 q=q[q[:,2]>rec['source_base_rel_m']+2]
 if len(q)>=30:
  z05=float(np.quantile(q[:,2],.05));err=z05-rec['source_eave_rel_m'];rec['local_lidar_roof_low_quantile_rel_m']=z05;rec['local_lidar_points']=len(q);rec['local_lidar_low_quantile_minus_eave_m']=err;lidar_compare.append(err)
 if explicit_height:tagged.append(h-osm_height)
 records.append(rec)
result={'source':'IGN BD TOPO Open Licence 2.0; OSM independent mapped footprint ODbL; floor and structural material declarations from anonymized cadastral fields','schema':'https://geoservices.ign.fr/sites/default/files/2025-01/DC_BDTOPO_3-4.pdf','material_code_reference':'https://datafoncier.cerema.fr/sites/datafoncier/files/inline-files/fiche_16_dmatgm.pdf','selected_context_buildings':len(records),'qualified_floor_count':sum(r['floor_count_declared']is not None for r in records),'known_wall_material_count':sum(bool(r['wall_material_declaration'])for r in records),'known_roof_material_count':sum(bool(r['roof_material_declaration'])for r in records),'rejections':dict(rejected),'source_ground_abs_difference_median_m':float(np.median(abs(np.array([r['ground_difference_m']for r in records])))),'explicit_osm_height_comparisons':len(tagged),'explicit_osm_eave_vs_height_median_abs_m':float(np.median(abs(np.array(tagged))))if tagged else None,'local_independent_lidar_roof_comparisons':len(lidar_compare),'local_lidar_low_quantile_vs_eave_median_abs_m':float(np.median(abs(np.array(lidar_compare))))if lidar_compare else None,'records':records,'limits':'No roof apex data in selected matched records; preserve measured eave rather than invent mansard ridge. No source proves exact windows or exterior stone finishing. Material declarations are structural, not albedo. Local lidar roof q05 differs in semantics from eave, approximate cross-source corroboration only.'}
assert len(records)>250
(ROOT/'data'/'context_building_sources_cp14.json.gz').write_bytes(gzip.compress(json.dumps(result,separators=(',',':')).encode(),mtime=0))
(ROOT/'proof'/'context_building_fit_cp14.json').write_text(json.dumps({k:v for k,v in result.items()if k!='records'},indent=2)+'\n')
print(json.dumps({k:v for k,v in result.items()if k!='records'},indent=2))
