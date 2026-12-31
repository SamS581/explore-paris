"""CP90 official IGN 0.5m surface tile-index metadata only.
Bounded WFS lookup; no tile download or scene build. Follow only actual
returned public tile URL after source bounds/epoch/rights review.
"""
import json,pathlib,urllib.request,urllib.parse,hashlib
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
API='https://data.geopf.fr/wfs/ows'
params={'SERVICE':'WFS','VERSION':'2.0.0','REQUEST':'GetFeature','TYPENAMES':'IGNF_MNS_LIDAR-HD:dalle','BBOX':'647767,6862596,647837,6862667,EPSG:2154','SRSNAME':'EPSG:2154','COUNT':'5','OUTPUTFORMAT':'application/json'}
url=API+'?'+urllib.parse.urlencode(params);req=urllib.request.Request(url,headers={'User-Agent':'ExploreParis 0.90 open-data source roof geometry validation'})
with urllib.request.urlopen(req,timeout=25)as f:
 data=f.read(524289);status=f.status;ctype=f.headers.get('Content-Type','');actual=f.geturl()
assert status==200 and len(data)<=524288 and actual.startswith('https://data.geopf.fr/'),(status,ctype,len(data),actual)
Q=json.loads(data);assert Q.get('type')=='FeatureCollection'and len(Q.get('features',[]))<=5
P=D/'left_palace_mns_index_corrected_cp90.json';P.write_bytes(data)
out={'official_dataset':'https://www.data.gouv.fr/datasets/mns-lidar-hd','prior_400_unknown_namespace':'IGNF_MNS-LIDAR-HD','alternate_official_metadata_WFS_layer':'https://geobretagne.fr/geonetwork/srv/api/records/IGNF_MNS-LIDAR-HD','official_WFS_layer_confirmation':'https://cartes.gouv.fr/aide/fr/partenaires/ign/generalites-ign/actualites/2026-08-mises-a-jour/','license':'IGN Licence Ouverte / Open Licence v2.0; public source only','request_url':url,'actual_url':actual,'status':status,'content_type':ctype,'bytes':len(data),'sha256':hashlib.sha256(data).hexdigest(),'requested_Lambert93_crop_bounds_m':[647767,6862596,647837,6862667],'source_target_Lambert93_center_m':[647802.225436461,6862631.3411037],'features':Q['features'],'limits':'WFS metadata only. Native 0.50m MNS GeoTIFFs represent upper surface including roofs/vegetation/temporary construction, not a classified building mesh. No tile fetch or exact left pavilion shape claim; verify actual returned source epoch/vertical datum and public tile URL first.'}
(F/'left_palace_mns_index_cp90.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2),flush=True)
