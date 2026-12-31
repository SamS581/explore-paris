"""CP90 official WMS raster capability discovery only.
No surface tile download. Confirm exact raw source layer, CRS, GeoTIFF
format in actual current public service metadata before acquisition.
"""
import pathlib,json,urllib.request,urllib.parse,hashlib,xml.etree.ElementTree as ET
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof';API='https://data.geopf.fr/wms-r/wms';url=API+'?'+urllib.parse.urlencode({'SERVICE':'WMS','VERSION':'1.3.0','REQUEST':'GetCapabilities'})
with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'ExploreParis/0.90 bounded IGN WMS source metadata'}),timeout=30)as f:
 b=f.read(8*1024*1024+1);status=f.status;actual=f.geturl()
assert status==200 and len(b)<=8*1024*1024 and actual.startswith('https://data.geopf.fr/')
r=ET.fromstring(b)
def tag(x):return x.tag.rsplit('}',1)[-1]
def children(x,n):return [q for q in x if tag(q)==n]
def leaf(x,n):
 a=children(x,n);return a[0].text if a else None
target='IGNF_LIDAR-HD_MNS_ELEVATION.ELEVATIONGRIDCOVERAGE.LAMB93'
formats=[]
for q in r.iter():
 if tag(q)=='GetMap':formats += [a.text for a in children(q,'Format')]
layers=[]
for q in r.iter():
 if tag(q)!='Layer':continue
 name=leaf(q,'Name')
 if not name or not ('MNS' in name or 'LiDAR' in name or 'LIDAR' in name):continue
 layers.append({'name':name,'title':leaf(q,'Title'),'abstract':leaf(q,'Abstract'),'crs':[a.text for a in children(q,'CRS')],'bbox':[a.attrib for a in children(q,'BoundingBox')],'scale':[leaf(q,'MinScaleDenominator'),leaf(q,'MaxScaleDenominator')],'dimension':[{**a.attrib,'text':a.text}for a in children(q,'Dimension')]})
match=[q for q in layers if q['name']==target];geo=any(f and f.lower() in ('image/geotiff','image/tiff','image/geotiff8')for f in formats);gate=len(match)==1 and 'image/geotiff'in formats and ('EPSG:2154'in match[0]['crs']or any(a.get('CRS')=='EPSG:2154'for a in match[0]['bbox']))
out={'official_source':'https://www.data.gouv.fr/datasets/mns-lidar-hd','official_license':'IGN Licence Ouverte 2.0','capabilities_url':url,'actual_url':actual,'bytes':len(b),'capabilities_sha256':hashlib.sha256(b).hexdigest(),'getmap_formats':formats,'exact_target_layer':target,'target_matches':match,'related_named_layers':layers,'target_raw_geotiff_advertised':gate,'limits':'Current public service metadata only. Exact raw layer EPSG:2154 and image/geotiff required before bounded 0.5m sample. Styled hillshade, RGB, unadvertised layer, or unknown datum not accepted. No pixel retrieval.'}
(F/'left_palace_mns_wms_capabilities_cp90.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({k:v for k,v in out.items()if k!='related_named_layers'},indent=2),flush=True)
assert gate,'CP90 official current raw MNS WMS layer/format/CRS not confirmed'
