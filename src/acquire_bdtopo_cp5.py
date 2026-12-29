"""Acquire only bounded photogrammetric building geometry from official IGN WFS.
Public physical geometry and elevation attributes only. Licence Ouverte 2.0.
"""
import json,urllib.request,urllib.parse,pathlib,hashlib,math
ROOT=pathlib.Path(__file__).resolve().parents[1]
BASE='https://data.geopf.fr/wfs/ows';BBOX='2.2820,48.8537,2.3010,48.8655,EPSG:4326'
FIELDS='geometrie,cleabs,nature,construction_legere,methode_d_acquisition_planimetrique,methode_d_acquisition_altimetrique,precision_planimetrique,precision_altimetrique,nombre_d_etages,materiaux_des_murs,materiaux_de_la_toiture,hauteur,altitude_minimale_sol,altitude_minimale_toit,altitude_maximale_toit,altitude_maximale_sol,origine_du_batiment'
q={'service':'WFS','version':'2.0.0','request':'GetFeature','typenames':'BDTOPO_V3:batiment','srsname':'EPSG:4326','bbox':BBOX,'outputformat':'application/json','count':'300','sortby':'cleabs A','propertyname':FIELDS}
def fetch(start):
 p=dict(q,startindex=str(start));url=BASE+'?'+urllib.parse.urlencode(p);req=urllib.request.Request(url,headers={'User-Agent':'ExploreParis/0.5 bounded source geometry'})
 with urllib.request.urlopen(req,timeout=50)as r:data=r.read(9_000_001)
 assert len(data)<=9_000_000
 return json.loads(data),hashlib.sha256(data).hexdigest()
first,sha=fetch(0);total=first['numberMatched'];assert 100<total<3500,total;features=first['features'];hashes=[sha]
for i in range(300,total,300):
 d,sha=fetch(i);features+=d['features'];hashes.append(sha);print('retrieved',len(features),'/',total,flush=True)
assert len(features)==total and len({f['properties']['cleabs']for f in features})==total
# Keep direct geographic roof vertices and public physical source attributes separate from ODbL database.
valid_z=0;z3=[]
for f in features:
 g=f['geometry'];assert g['type']in ('Polygon','MultiPolygon')
 rings=[r for poly in g['coordinates']for r in poly]if g['type']=='MultiPolygon' else g['coordinates'];vs=[a for r in rings for a in r];assert all(2.27<=p[0]<=2.31 and 48.84<=p[1]<=48.88 for p in vs)
 good=[p[2]for p in vs if len(p)>2 and -10<p[2]<400]
 if good:valid_z+=1;z3.extend(good)
res={'source':'IGN BD TOPO V3, Licence Ouverte 2.0','license_catalog':'https://www.data.gouv.fr/datasets/bd-topo-r','reference_units':'EPSG:4326 lon/lat and source orthometric roof Z metres; -1000 missing sentinel excluded from use','retrieval_date':'2026-12-29','query':q,'raw_page_sha256':hashes,'total_features':total,'valid_roof_z_features':valid_z,'features':features,'limits':'BD TOPO geometry is captured along roof eaves, not necessarily true ground footprint. Source attribute precision varies by feature; no surveyed façade claim.'}
out=ROOT/'data'/'bdtopo_cp5_open.json';out.write_text(json.dumps(res,separators=(',',':'))+'\n');print('verified',total,'features, valid Z',valid_z,'roof range',min(z3),max(z3),'bytes',out.stat().st_size)
