"""Public, bounded municipal tree inventory with species, height and circumference."""
import urllib.request,urllib.parse,json,gzip,pathlib,hashlib,math
ROOT=pathlib.Path(__file__).resolve().parents[1];BASE='https://opendata.paris.fr/api/explore/v2.1/catalog/datasets/les-arbres'
def jsonget(u):
 req=urllib.request.Request(u,headers={'User-Agent':'ExploreParis/0.5 municipal botanical inventory','Accept-Encoding':'identity'})
 with urllib.request.urlopen(req,timeout=35)as r:data=r.read(5_000_001)
 assert len(data)<=5_000_000
 if data[:2]==b'\x1f\x8b':data=gzip.decompress(data)
 return json.loads(data),hashlib.sha256(data).hexdigest()
m,_=jsonget(BASE);meta=m['metas']['default'];print('license',meta['license'],meta['publisher'],flush=True)
assert 'ODbL' in meta['license']or 'Open Database' in meta['license']
# Existing CP1 pilot geographic bbox, only physical tree measurements; no addresses.
q={'where':"within(geo_point_2d, geom'POLYGON((2.2820 48.8537,2.3010 48.8537,2.3010 48.8655,2.2820 48.8655,2.2820 48.8537))')",'select':'idbase,genre,espece,circonferenceencm,hauteurenm,geo_point_2d,stadedeveloppement,typeemplacement','limit':'100','order_by':'idbase'}
fields={v['name']for v in m['fields']};assert set(q['select'].split(','))<=fields,fields
# The OpenDataSoft API currently supports up to 100 records per page.
allrows=[];hashes=[];total=None;off=0
while total is None or off<total:
 u=BASE+'/records?'+urllib.parse.urlencode(dict(q,offset=off));z,sha=jsonget(u);n=z['total_count'];rows=z['results'];assert rows and 0<n<12000
 if total is None:total=n
 assert n==total
 allrows.extend(rows);hashes.append(sha);off+=len(rows)
 if off%500==0 or off==total:print(off,'/',total,flush=True)
assert len(allrows)==total and len({r['idbase']for r in allrows})==total
valid=[r for r in allrows if (r.get('hauteurenm')or 0)>0 and (r.get('circonferenceencm')or 0)>0 and r['geo_point_2d']]
assert valid
res={'source':'Ville de Paris, tree inventory','license':meta['license'],'license_url':meta.get('license_url'),'source_catalog':'https://opendata.paris.fr/explore/assets/les-arbres/','retrieval_date':'2026-12-29','source_modified':meta.get('modified'),'query':q,'raw_page_sha256':hashes,'records':allrows,'count':len(allrows),'height_and_circumference_positive_count':len(valid),'limits':'Tree point inventory and recorded height/circumference/species, not canopy surface, exact stem profile or verification of current season.'}
p=ROOT/'data'/'paris_tree_inventory_cp5_odbl.json.gz';p.write_bytes(gzip.compress(json.dumps(res,separators=(',',':'),ensure_ascii=False).encode()+b'\n',mtime=0));print('verified',len(allrows),'positive measurements',len(valid),'bytes',p.stat().st_size,flush=True)
