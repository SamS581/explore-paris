"""CP90 bounded official native Float32 MNS surface crops, exactly two.
Left visible pavilion footprint-centered crop; right earlier actual roof
source points for cross-format datum/registration validation. No mesh/render.
"""
import pathlib,json,hashlib,urllib.request,urllib.parse,urllib.error,subprocess,io,math,numpy as np
from acquire_terrain import to_geo
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof';API='https://data.geopf.fr/wms-r/wms';L='IGNF_LIDAR-HD_MNS_ELEVATION.ELEVATIONGRIDCOVERAGE.LAMB93'
C=json.load(open(F/'left_palace_mns_wms_capabilities_cp90.json'));assert C['target_raw_geotiff_advertised'] and C['exact_target_layer']==L and C['capabilities_sha256']=='f43bbab6c58fbdeb658d45f1aac9a68d148da180398ec7c9816c4893eb5213c3'
assert 'image/geotiff'in C['getmap_formats']and 'EPSG:2154'in C['target_matches'][0]['crs']
spec=[('left_palace_mns_050m_cp90',[647716.75,6862641.75,647786.75,6862712.75],140,142),('right_palace_mns_control_050m_cp90',[647803.75,6862720.75,647833.75,6862750.75],60,60)]
cap=2*1024*1024;transferred=0;rows=[];grids={}
for name,bbox,w,h in spec:
 assert abs((bbox[2]-bbox[0])/w-.5)<1e-8 and abs((bbox[3]-bbox[1])/h-.5)<1e-8
 params={'SERVICE':'WMS','VERSION':'1.3.0','EXCEPTIONS':'text/xml','REQUEST':'GetMap','LAYERS':L,'FORMAT':'image/geotiff','STYLES':'','CRS':'EPSG:2154','BBOX':','.join(map(str,bbox)),'WIDTH':str(w),'HEIGHT':str(h)}
 url=API+'?'+urllib.parse.urlencode(params);req=urllib.request.Request(url,headers={'User-Agent':'ExploreParis/0.90 native public MNS elevation source validation'})
 try:
  with urllib.request.urlopen(req,timeout=30)as f:
   b=f.read(cap-transferred+1);ctype=f.headers.get('Content-Type','');actual=f.geturl();status=f.status
 except urllib.error.HTTPError as e:
  print('HTTP failure',e.code,e.read(4096).decode(errors='replace'),flush=True);raise
 transferred+=len(b);assert status==200 and transferred<=cap and actual.startswith('https://data.geopf.fr/')and b[:4]in(b'II*\x00',b'MM\x00*'),(status,ctype,len(b),b[:256])
 p=D/(name+'.tif');p.write_bytes(b)
 info=json.loads(subprocess.check_output(['gdalinfo','-json',str(p)],text=True))
 assert info['size']==[w,h]and len(info['bands'])==1 and info['bands'][0]['type']=='Float32'
 assert np.max(abs(np.array(info['geoTransform'])-np.array([bbox[0],.5,0,bbox[3],0,-.5])))<.00001,(name,info['geoTransform'])
 epsg=subprocess.check_output(['gdalsrsinfo','-o','epsg',str(p)],text=True);assert 'EPSG:2154'in epsg,(name,epsg)
 # Raster cell centers must remain whole/half meter native nodes.
 assert abs((bbox[0]+.25)*2-round((bbox[0]+.25)*2))<1e-9 and abs((bbox[3]-.25)*2-round((bbox[3]-.25)*2))<1e-9
 xyz=np.loadtxt(io.StringIO(subprocess.check_output(['gdal_translate','-q','-of','XYZ',str(p),'/vsistdout/'],text=True)));assert xyz.shape==(w*h,3)
 z=xyz[:,2];nodata=info['bands'][0].get('noDataValue');valid=np.isfinite(z)&(z>=0)&(z<=150)
 if nodata is not None:valid&=(z!=nodata)
 assert np.mean(valid)>.90 and np.max(abs(xyz[0,:2]-[bbox[0]+.25,bbox[3]-.25]))<.00001
 grids[name]=(xyz,w,h,bbox,z.reshape(h,w),valid.reshape(h,w))
 rows.append({'file':p.name,'request_url':url,'actual_url':actual,'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest(),'content_type':ctype,'actual_size':info['size'],'actual_band_type':info['bands'][0]['type'],'actual_geotransform':info['geoTransform'],'actual_CRS_epsg':epsg.strip(),'actual_CRS_wkt':info['coordinateSystem']['wkt'],'actual_nodata':nodata,'actual_valid_fraction':float(np.mean(valid)),'actual_valid_z_quantiles_m':np.quantile(z[valid],[0,.05,.5,.95,1]).tolist(),'source_metadata':info.get('metadata',{})})
 print(name,rows[-1]['bytes'],rows[-1]['actual_valid_z_quantiles_m'],flush=True)
# Right source control uses reserved measured CP40 source points, not fits or
# a mirrored left assumption. Numeric agreement supports datum/registration;
# MNS product may derive same LiDAR campaign, not independent survey.
right=json.load(open(D/'right_palace_roof_fit_cp40.json'));datum=json.load(open(D/'terrain_ign_open.json'))['anchors']['tower']['elevation_m'];ss=right['actual_roof_held_probe_targets'];ll=[to_geo(*r['scene_xy_m'])for r in ss];inp=''.join(f'{x:.12f} {y:.12f}\n'for x,y in ll);m=np.loadtxt(io.StringIO(subprocess.run(['gdaltransform','-s_srs','EPSG:4326','-t_srs','EPSG:2154'],input=inp,text=True,capture_output=True,check=True).stdout))[:,:2];_,w,h,bbox,z,valid=grids['right_palace_mns_control_050m_cp90'];compare=[]
for r,p in zip(ss,m):
 i=int(math.floor((p[0]-bbox[0])/.5));j=int(math.floor((bbox[3]-p[1])/.5))
 if not (0<=i<w and 0<=j<h and valid[j,i]):continue
 q=float(z[j,i]-datum);compare.append({'surface':r['surface'],'scene_xy_m':r['scene_xy_m'],'Lambert93_point_m':p.tolist(),'source_held_z_rel_m':r['source_z_m'],'native_MNS_z_rel_m':q,'error_m':q-r['source_z_m']})
err=np.array([x['error_m']for x in compare]);stats={'matched_held_points':len(err),'median_abs_m':float(np.median(abs(err)))if len(err)else None,'p90_abs_m':float(np.quantile(abs(err),.9))if len(err)else None,'median_signed_m':float(np.median(err))if len(err)else None,'by_surface':{n:{'n':sum(x['surface']==n for x in compare),'median_abs_m':float(np.median([abs(x['error_m'])for x in compare if x['surface']==n]))}for n in sorted(set(x['surface']for x in compare))}}
gate=len(err)>=40 and stats['median_abs_m']<=.30 and stats['p90_abs_m']<=1.0 and abs(stats['median_signed_m'])<=.30
O={'source_dataset':'https://www.data.gouv.fr/datasets/mns-lidar-hd','source_license':'IGN Licence Ouverte 2.0','official_vertical_datum_spec':'https://geoservices.ign.fr/sites/default/files/2025-03/DC_LiDAR_HD_1-0.pdf, sections 3.3.1 and 3.3.2, continental France EPSG2154 and EPSG5720 IGN69 normal elevations','source_vertical_datum':'IGN69 as official product spec, numeric cross-format control required; GeoTIFF may encode horizontal only','source_retrieval_epoch_note':'Exact local acquisition date not reported by current WMS capabilities; CP40 source flight dated 2023-03-03, MNS numeric control may share source campaign, not independent flight. No assumed current operation/epoch.','source_WMS_capability_sha256':C['capabilities_sha256'],'native_cell_spacing_m':.5,'total_transferred_bytes':transferred,'maximum_transfer_bytes':cap,'source_crops':rows,'prior_tower_scene_datum_IGN69_m':datum,'right_CP40_reserved_point_compatibility':stats,'right_CP40_reserved_point_rows':compare,'source_numeric_compatibility_gate':gate,'limits':'Native raw Float32 source upper surface inclusive of rooftops/vegetation/temporary objects, not classified structural geometry. Two bounded crops only, no guessed left symmetry or geometry until actual left surfaces and documentary silhouette independent checks.'}
(F/'left_palace_mns_raw_source_cp90.json').write_text(json.dumps(O,indent=2)+'\n');print(json.dumps({'source_numeric_compatibility_gate':gate,'right_CP40_reserved_point_compatibility':stats,'bytes':transferred},indent=2),flush=True)
assert gate,'CP90 known right source numeric compatibility failed; no left geometry'
