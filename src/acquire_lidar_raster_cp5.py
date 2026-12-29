"""Bounded official IGN LiDAR HD 0.5m raster crop; no full tiles.
WMS URLs are from public IGNF_LIDAR-HD_METADONNEE:metadata record 10704.
"""
import json,pathlib,urllib.request,urllib.parse,hashlib,subprocess,sys
ROOT=pathlib.Path(__file__).resolve().parents[1];BBOX=[647649.75,6862529.75,647969.75,6862849.75];N=640
META_URL='https://data.geopf.fr/wfs/ows'
q={'service':'WFS','version':'2.0.0','request':'GetFeature','typenames':'IGNF_LIDAR-HD_METADONNEE:metadata','srsname':'EPSG:4326','bbox':'2.286,48.860,2.291,48.864,EPSG:4326','outputformat':'application/json','count':'5'}
def read(url,maxbytes=15_000_000):
 req=urllib.request.Request(url,headers={'User-Agent':'ExploreParis/0.5 IGN open source crop'})
 with urllib.request.urlopen(req,timeout=55)as r:
  data=r.read(maxbytes+1)
  assert len(data)<=maxbytes,(url,'response exceeds bounded crop budget');return data
meta=json.loads(read(META_URL+'?'+urllib.parse.urlencode(q),2_000_000))
features=meta['features'];assert any(f['properties']['coordonnees_nw']=='0647-6863'for f in features)
f=next(f for f in features if f['properties']['coordonnees_nw']=='0647-6863');m=f['properties'];assert m['systeme_altimetrique']=='IGN69' and m['systeme_planimetrique']=='LAMB93'
out={'source':'IGN LiDAR HD, Open Licence 2.0','license_catalog':'https://www.data.gouv.fr/datasets/nuages-de-points-lidar-hd','retrieval_date':'2026-12-29','tile_metadata':f,'tile_query':META_URL+'?'+urllib.parse.urlencode(q),'requested_bbox_epsg2154':BBOX,'pixels_wh':[N,N],'rasters':{}}
for role in ('mnt','mns','mnh'):
 url=urllib.parse.urlsplit(m['url_'+role]);p=urllib.parse.parse_qs(url.query);p['BBOX']=[','.join(str(x)for x in BBOX)];p['WIDTH']=[str(N)];p['HEIGHT']=[str(N)];p.pop('FILENAME',None)
 request=urllib.parse.urlunsplit((url.scheme,url.netloc,url.path,urllib.parse.urlencode(p,doseq=True),''))
 file=ROOT/'data'/f'ign_lidar_{role}_cp5_05m.tif';data=read(request)
 assert data[:4]in(b'II*\x00',b'MM\x00*'),data[:250];file.write_bytes(data)
 info=json.loads(subprocess.check_output(['gdalinfo','-json','-stats',str(file)]));assert info['size']==[N,N]
 geo=info['geoTransform'];assert abs(geo[1]-.5)<1e-7 and abs(geo[5]+.5)<1e-7
 band=info['bands'][0];assert 'Float' in band['type'],band['type']
 out['rasters'][role]={'file':file.name,'request':request,'sha256':hashlib.sha256(data).hexdigest(),'bytes':len(data),'geotransform':geo,'band_type':band['type'],'nodata':band.get('noDataValue'),'minimum':band.get('minimum'),'maximum':band.get('maximum')}
 print(role,len(data),geo,band['type'],band.get('minimum'),band.get('maximum'),flush=True)
 (ROOT/'data'/'ign_lidar_cp5_meta.json').write_text(json.dumps(out,indent=2)+'\n')
