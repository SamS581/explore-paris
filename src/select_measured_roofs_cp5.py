"""Select actual qualified eave roof volumes in small measured terrain neighborhood."""
import pathlib,gzip,json,math,statistics
from acquire_terrain import to_xy
ROOT=pathlib.Path(__file__).resolve().parents[1]
G=json.load(gzip.open(ROOT/'data/osm_extract_odbl.json.gz','rt'))
F=json.load(gzip.open(ROOT/'data/bdtopo_cp5_open.json.gz','rt'));A=json.load(gzip.open(ROOT/'proof/bdtopo_alignment_cp5.json.gz','rt'))
bd={p['properties']['cleabs']:p for p in F['features']}
old={p['source']:p for p in G['buildings']}
records=[];replaced=[];seen=set();scope=(-525,305,-285,535)
for r in A['matches']:
 if r['matched_union_fraction']<.75 or r['valid_roof_piece_area_fraction_approx']<.65:continue
 o=old[r['osm_id']];p=o['ring_m'];cx=sum(q[0]for q in p)/len(p);cy=sum(q[1]for q in p)/len(p)
 if o['name']!='Palais de Chaillot':continue # first source-grounded pilot tests only the 2 palace wings; other context not selected
 selected=[]
 for h in r['source_pieces']:
  if h['source_roof_z_median'] is None or (h['source_altimetric_precision_m']or 9999)>5 or h['source_ground_min_m'] is None:continue
  if not(0<h['source_roof_z_median']-h['source_ground_min_m']<80):continue
  f=bd[h['id']];g=f['geometry'];polys=g['coordinates']if g['type']=='MultiPolygon'else [g['coordinates']]
  # Simple source roof contours only for first physical pilot. Do not fill
  # holes or reconstruct missing Z; preserve original source polygon evidence.
  if any(len(poly)!=1 or any(len(q)<3 or not(-10<q[2]<400)for q in poly[0])for poly in polys):continue
  if h['id'] in seen:selected.append(h['id']);continue
  rows=[]
  for poly in polys:
   ring=[[*to_xy(*q[:2]),q[2]-33.88]for q in poly[0]]
   if len(ring)>1 and ring[0]==ring[-1]:ring=ring[:-1]
   rows.append(ring)
  records.append({'source_id':h['id'],'osm_context':r['osm_id'],'name':o['name'],'source_ground_min_rel_m':h['source_ground_min_m']-33.88,'roof_rings_xyz_m':rows,'source_roof_z_min_abs_m':h['source_roof_z_min'],'source_roof_z_max_abs_m':h['source_roof_z_max'],'source_altimetric_precision_m':h['source_altimetric_precision_m'],'source_planimetric_precision_m':h['source_planimetric_precision_m'],'source_height_m':h['source_height_m']})
  seen.add(h['id']);selected.append(h['id'])
 if selected:replaced.append({'osm_id':r['osm_id'],'selected_piece_ids':selected,'overlap_fraction':r['matched_union_fraction'],'valid_z_area_fraction':r['valid_roof_piece_area_fraction_approx']})
out={'source':'IGN BD TOPO Licence Ouverte 2.0, selected actual verified roof contours; OSM context link ODbL separately','scope_bounds_scene_m':scope,'measured_roof_pieces':records,'replaced_osm_candidates':replaced,'limits':'Actual eave Z and source minimum terrain only; wall extrusion/window details remain inferred. No source photo pixels or protected ornament. No replacement of unsupported polygons.'}
(ROOT/'data'/'bdtopo_roof_pilot_cp5_open.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
pal=[r for r in records if r['name']=='Palais de Chaillot'];print('roof pieces',len(records),'replaced OSM',len(replaced),'palace',len(pal),[(r['source_id'],r['source_roof_z_min_abs_m'],r['source_roof_z_max_abs_m'])for r in pal])
assert len(pal)==4
