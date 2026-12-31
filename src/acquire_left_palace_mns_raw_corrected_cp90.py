"""CP90 exact reused left crop + one bounded right source control.
Left visible pavilion footprint-centered crop; right earlier actual roof
source points for cross-format datum/registration validation. No mesh/render.
"""
import pathlib,json,hashlib,urllib.request,urllib.parse,urllib.error,subprocess,io,math,re,numpy as np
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
 p=D/(name+'.tif')
 if name=='left_palace_mns_050m_cp90':
  # Exact previously acquired official response, archived before original
  # strict embedded EPSG authority failure. No left network re-request.
  b=p.read_bytes();assert hashlib.sha256(b).hexdigest()=='c598b90946a886f328418afa64045781e671f4e3b71f092f624db4edb3afbcf3'
  ctype='prior official WMS response TIFF; exact original SHA retained';actual=url;status=200
 else:
  try:
   with urllib.request.urlopen(req,timeout=30)as f:
    b=f.read(cap-transferred+1);ctype=f.headers.get('Content-Type','');actual=f.geturl();status=f.status
  except urllib.error.HTTPError as e:
   print('HTTP failure',e.code,e.read(4096).decode(errors='replace'),flush=True);raise
  p.write_bytes(b)
 transferred+=len(b);assert status==200 and transferred<=cap and actual.startswith('https://data.geopf.fr/')and b[:4]in(b'II*\x00',b'MM\x00*'),(status,ctype,len(b),b[:256])
 info=json.loads(subprocess.check_output(['gdalinfo','-json',str(p)],text=True))
 assert info['size']==[w,h]and len(info['bands'])==1 and info['bands'][0]['type']=='Float32'
 assert np.max(abs(np.array(info['geoTransform'])-np.array([bbox[0],.5,0,bbox[3],0,-.5])))<.00001,(name,info['geoTransform'])
 epsg=subprocess.check_output(['gdalsrsinfo','-o','epsg',str(p)],text=True).strip();wkt=info['coordinateSystem']['wkt']
 # Official source service explicitly requests advertised native EPSG:2154;
 # embedded WKT from this WMS omits base datum authority. Do not relabel,
 # mutate file, or claim independent CRS authority. Verify exact LCC2SP
 # parameters and axes, then demand original strict right CP40 numeric gate.
 expected={'Latitude of false origin':46.5,'Longitude of false origin':3.,'Latitude of 1st standard parallel':49.,'Latitude of 2nd standard parallel':44.,'Easting at false origin':700000.,'Northing at false origin':6600000.}
 vals={k:float(v)for k,v in re.findall(r'PARAMETER\["([^"]+)",\s*([\d.\-]+)',wkt)}
 assert all(k in vals and abs(vals[k]-v)<1e-8 for k,v in expected.items()),(name,vals)
 assert 'Lambert Conic Conformal (2SP)'in wkt and 'AXIS["easting",east' in wkt and 'AXIS["northing",north' in wkt and 'LENGTHUNIT["metre",1' in wkt
 embedded_certified='EPSG:2154'in epsg
 if not embedded_certified:assert epsg=='EPSG:-1' and wkt.startswith('PROJCRS["EPSG:2154"') and 'BASEGEOGCRS["unknown"'in wkt and 'DATUM["unnamed"'in wkt,(name,epsg,wkt)
 coordinate_semantics='official requested EPSG:2154 and exact LCC2SP/axes; embedded datum authority incomplete, requires numeric right CP40 compatibility' if not embedded_certified else 'embedded EPSG:2154 authority and exact LCC2SP/axes'
 # Raster cell centers must remain whole/half meter native nodes.
 assert abs((bbox[0]+.25)*2-round((bbox[0]+.25)*2))<1e-9 and abs((bbox[3]-.25)*2-round((bbox[3]-.25)*2))<1e-9
 xyz=np.loadtxt(io.StringIO(subprocess.check_output(['gdal_translate','-q','-of','XYZ',str(p),'/vsistdout/'],text=True)));assert xyz.shape==(w*h,3)
 z=xyz[:,2];nodata=info['bands'][0].get('noDataValue');valid=np.isfinite(z)&(z>=0)&(z<=150)
 if nodata is not None:valid&=(z!=nodata)
 assert np.mean(valid)>.90 and np.max(abs(xyz[0,:2]-[bbox[0]+.25,bbox[3]-.25]))<.00001
 grids[name]=(xyz,w,h,bbox,z.reshape(h,w),valid.reshape(h,w))
 rows.append({'file':p.name,'request_url':url,'actual_url':actual,'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest(),'content_type':ctype,'actual_size':info['size'],'actual_band_type':info['bands'][0]['type'],'actual_geotransform':info['geoTransform'],'embedded_CRS_authority':epsg,'embedded_epsg2154_certified':embedded_certified,'requested_source_CRS':'EPSG:2154','source_projection_semantics':coordinate_semantics,'actual_LCC2SP_parameters':vals,'actual_CRS_wkt':wkt,'left_exact_reused_without_fetch':name=='left_palace_mns_050m_cp90','actual_nodata':nodata,'actual_valid_fraction':float(np.mean(valid)),'actual_valid_z_quantiles_m':np.quantile(z[valid],[0,.05,.5,.95,1]).tolist(),'source_metadata':info.get('metadata',{})})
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
O={'source_dataset':'https://www.data.gouv.fr/datasets/mns-lidar-hd','source_license':'IGN Licence Ouverte 2.0','official_vertical_datum_spec':'https://geoservices.ign.fr/sites/default/files/2025-03/DC_LiDAR_HD_1-0.pdf, sections 3.3.1 and 3.3.2, continental France EPSG2154 and EPSG5720 IGN69 normal elevations','source_vertical_datum':'IGN69 as official product spec, original WMS left embedded base-geodetic datum authority incomplete and not relabeled; numeric cross-format CP40 control explicitly required','source_retrieval_epoch_note':'Exact local acquisition date not reported by current WMS capabilities; CP40 source flight dated 2023-03-03, MNS numeric control may share source campaign, not independent flight. No assumed current operation/epoch.','source_WMS_capability_sha256':C['capabilities_sha256'],'native_cell_spacing_m':.5,'total_source_crop_bytes_including_reused_left':transferred,'new_right_request_only':True,'maximum_transfer_bytes':cap,'source_crops':rows,'prior_tower_scene_datum_IGN69_m':datum,'right_CP40_reserved_point_compatibility':stats,'right_CP40_reserved_point_rows':compare,'source_numeric_compatibility_gate':gate,'limits':'Native raw Float32 source upper surface inclusive of rooftops/vegetation/temporary objects, not classified structural geometry. Two bounded crops only, no guessed left symmetry or geometry until actual left surfaces and documentary silhouette independent checks.'}
(F/'left_palace_mns_raw_source_corrected_cp90.json').write_text(json.dumps(O,indent=2)+'\n');print(json.dumps({'source_numeric_compatibility_gate':gate,'right_CP40_reserved_point_compatibility':stats,'bytes':transferred},indent=2),flush=True)
assert gate,'CP90 known right source numeric compatibility failed; no left geometry'
