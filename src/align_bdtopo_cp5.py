"""Match independent official roof polygons to prior OSM footprints using metric overlap.
Requires system GDAL Python binding, no Blender, no heavyweight source loads.
Dataset remains separately licensed (IGN Open Licence2 / OSM ODbL).
"""
import gzip,json,math,pathlib,statistics
from osgeo import ogr
from acquire_terrain import to_xy
ROOT=pathlib.Path(__file__).resolve().parents[1]
G=json.load(gzip.open(ROOT/'data/osm_extract_odbl.json.gz','rt'));F=json.load(gzip.open(ROOT/'data/bdtopo_cp5_open.json.gz','rt'))
def poly_ring(r,geo=False):
 ring=ogr.Geometry(ogr.wkbLinearRing)
 for p in r:
  x,y=to_xy(*p[:2])if geo else p[:2];ring.AddPoint_2D(x,y)
 ring.CloseRings();return ring
def pgeom(rings,geo=False):
 p=ogr.Geometry(ogr.wkbPolygon)
 for r in rings:p.AddGeometry(poly_ring(r,geo))
 return p.MakeValid()if not p.IsValid() else p
def envelopes(a,b):return a[0]<=b[1]and a[1]>=b[0]and a[2]<=b[3]and a[3]>=b[2]
source=[]
for f in F['features']:
 g=f['geometry'];props=f['properties'];polys=g['coordinates']if g['type']=='MultiPolygon'else [g['coordinates']]
 geom=ogr.Geometry(ogr.wkbMultiPolygon);roof=[]
 for pp in polys:
  p=pgeom(pp,True)
  if p.GetGeometryName()=='POLYGON':geom.AddGeometry(p)
  elif p.GetGeometryName()=='MULTIPOLYGON':
   for q in p:geom.AddGeometry(q)
  roof.extend(v[2]for r in pp for v in r if len(v)>2 and -10<v[2]<400)
 if geom.IsEmpty()or geom.GetArea()<.05:continue
 if not geom.IsValid():geom=geom.MakeValid()
 source.append({'id':props['cleabs'],'geom':geom,'bb':geom.GetEnvelope(),'area':geom.GetArea(),'source_roof_z_median':statistics.median(roof)if roof else None,'source_roof_z_min':min(roof)if roof else None,'source_roof_z_max':max(roof)if roof else None,'source_height_m':props.get('hauteur'),'source_ground_min_m':props.get('altitude_minimale_sol'),'source_altimetric_precision_m':props.get('precision_altimetrique'),'source_altimetric_method':props.get('methode_d_acquisition_altimetrique'),'source_planimetric_precision_m':props.get('precision_planimetrique')})
rows=[]
for b in G['buildings']:
 p=pgeom([b['ring_m']]);bb=p.GetEnvelope();ar=p.GetArea();hits=[]
 for f in source:
  if not envelopes(bb,f['bb']):continue
  intr=p.Intersection(f['geom']);a=intr.GetArea()
  if a<.25:continue
  if a/f['area']<.55 and a/ar<.20:continue
  r={k:v for k,v in f.items()if k not in ('geom','bb')};r.update({'intersection_m2':a,'source_covered_fraction':a/f['area'],'osm_covered_fraction_by_piece':a/ar})
  hits.append((r,intr))
 if not hits:continue
 union=hits[0][1]
 for h in hits[1:]:union=union.Union(h[1])
 roof=[r for r,_ in hits if r['source_roof_z_median'] is not None and (r['source_altimetric_precision_m']or 9999)<=5]
 valid_cover=sum(r['intersection_m2']for r in roof)/ar
 rows.append({'osm_id':b['source'],'name':b['name'],'osm_height_m':b['height_m'],'osm_height_basis':b['height_basis'],'osm_area_m2':ar,'matched_union_fraction':min(1,union.GetArea()/ar),'valid_roof_piece_area_fraction_approx':min(1,valid_cover),'source_pieces':[r for r,_ in hits]})
q=[r for r in rows if r['matched_union_fraction']>=.75 and r['valid_roof_piece_area_fraction_approx']>=.65]
palace=[r for r in rows if r['name']=='Palais de Chaillot']
# Direct actual roof-vs-existing generic OSM height comparison only where both provide heights.
pairs=[]
for r in rows:
 if r['osm_height_basis']!='OSM height':continue
 h=[x['source_height_m']for x in r['source_pieces']if x['source_height_m'] is not None and x['source_covered_fraction']>.55 and x['source_altimetric_precision_m'] and x['source_altimetric_precision_m']<=5]
 if h:pairs.append(abs(r['osm_height_m']-statistics.median(h)))
res={'basis':'Spatial overlay of independent IGN 3D roof surfaces/eave geometries and source OSM footprint polygons in the existing metric EN frame; area support not exact facade or roof ridges. No automatic displacement or replacement.','osm_footprints':len(G['buildings']),'bdtopo_features':len(F['features']),'matched_osm':len(rows),'candidate_geometric_coverage_and_altimetric_precision':len(q),'both_tagged_height_comparisons':len(pairs),'height_cross_source_median_absolute_difference_m':statistics.median(pairs)if pairs else None,'palace':palace,'matches':rows}
p=ROOT/'proof'/'bdtopo_alignment_cp5.json';p.write_text(json.dumps(res,separators=(',',':'))+'\n')
print('matched',len(rows),'qualified geometric candidates',len(q),'height tags compared',len(pairs),'median diff',res['height_cross_source_median_absolute_difference_m'])
for r in palace:
 print(r['osm_id'],'coverage',round(r['matched_union_fraction'],3),'valid Z support',round(r['valid_roof_piece_area_fraction_approx'],3),'pieces',[(p['id'],round(p['intersection_m2']),p['source_roof_z_min'],p['source_roof_z_max'],p['source_height_m'])for p in r['source_pieces']])
