"""Independent licensed photo appearance evidence, not photometric calibration.
Solar direction from approximate EXIF local summer-time and NOAA equations."""
import pathlib,json,hashlib,math,datetime
import numpy as np
from PIL import Image
ROOT=pathlib.Path(__file__).resolve().parents[1]
def solar(dt,lat,lon):
 n=dt.timetuple().tm_yday;hh=dt.hour+dt.minute/60+dt.second/3600;g=2*math.pi/365*(n-1+(hh-12)/24)
 eq=229.18*(.000075+.001868*math.cos(g)-.032077*math.sin(g)-.014615*math.cos(2*g)-.040849*math.sin(2*g))
 dec=.006918-.399912*math.cos(g)+.070257*math.sin(g)-.006758*math.cos(2*g)+.000907*math.sin(2*g)-.002697*math.cos(3*g)+.00148*math.sin(3*g)
 ha=math.radians((hh*60+eq+4*lon)/4-180);phi=math.radians(lat)
 e=math.asin(math.sin(phi)*math.sin(dec)+math.cos(phi)*math.cos(dec)*math.cos(ha));az=(math.atan2(math.sin(ha),math.cos(ha)*math.sin(phi)-math.tan(dec)*math.cos(phi))+math.pi)%(2*math.pi)
 return {'elevation_deg':math.degrees(e),'azimuth_clockwise_north_deg':math.degrees(az),'scene_vector_toward_sun_east_north_up':[math.sin(az)*math.cos(e),math.cos(az)*math.cos(e),math.sin(e)],'world_azimuth_rad_from_east_ccw':math.atan2(math.cos(az),math.sin(az))%(2*math.pi),'blender_nishita_sun_rotation_rad':(-az)%(2*math.pi)}
sources=[
 ('forward_train','nonomnis_trocadero_2011_cc_by_sa3.jpg','https://commons.wikimedia.org/wiki/File:Eiffel_tower_from_trocadero.jpg','NonOmnisMoriar','CC BY-SA 3.0',(48.861953,2.288767),datetime.datetime(2011,7,31,16,11),{'sky_hi':(110,60,290,145),'sky_right':(900,80,1090,180),'sky_low':(810,410,950,465),'left_grass':(365,630,480,674),'right_grass':(735,630,830,669),'left_path':(23,695,113,735),'right_path':(1000,685,1100,720),'stone_trim':(48,654,118,671),'tower_leg':(540,477,560,510)}),
 ('reverse_reserved','xiquinhosilva_56404_cc_by2.jpg','https://commons.wikimedia.org/wiki/File:56404-Paris_-_37214785651.jpg','xiquinhosilva','CC BY 2.0',(48.860658,2.290703),datetime.datetime(2017,5,26,14,13,51),{'sky_hi':(100,60,280,130),'sky_right':(910,40,1000,100),'grass':(40,635,175,710),'stone':(475,405,560,440),'water':(760,441,815,465),'pale_stone':(710,305,726,342)})]
proof={}
for tag,name,url,author,license,geo,utc,patch in sources:
 p=ROOT/'references'/name;im=Image.open(p);sz=im.size;im.thumbnail((1200,900));a=np.array(im.convert('RGB'));res={}
 for k,(x0,y0,x1,y1)in patch.items():
  r=a[y0:y1,x0:x1].reshape(-1,3)
  res[k]={'preview_xyxy':list(patch[k]),'median_display_rgb':np.median(r,axis=0).tolist(),'mean_rgb_quantile25_75':np.quantile(r.mean(1),[.25,.75]).tolist()}
 proof[tag]={'source_page':url,'author':author,'license':license,'sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'source_wh':sz,'preview_wh':[a.shape[1],a.shape[0]],'assumed_utc_from_exif_local_cest':utc.isoformat()+'Z','solar':solar(utc,*geo),'display_palette':res}
result={'solar_equations':'https://www.gml.noaa.gov/grad/solcalc/solareqns.PDF','blender_4_3_2_sky_direction_source':'https://github.com/blender/blender/blob/v4.3.2/intern/cycles/kernel/svm/sky.h (Nishita uses sun rotation + pi/2 for world spherical direction)','sources':proof,'candidate':{'sun_solar_source':'forward_train','exposure_stops':-1.35,'sky_dust_density':.25,'sky_air_density':1.0,'sky_strength':.35,'direct_sun_energy':2.1,'rationale':'Existing source textures are midtone but raw scene overexposed/pale. Use physically aligned 2011 approximate afternoon sun vector and sky, reduce exposure in scene not postprocess, test distinct grass and garden asphalt PBR. Reserved reverse photo has different sun/time, used for qualitative corroboration only, not forced numeric fit.'},'limitations':'Licensed photographs viewed/quantified internally, no image data in scene or repo. EXIF time may be wrong, 2011 file edited and auto white-balance/exposure, patch medians include source illumination and perspective; no physical reflectance, exact photo lighting or calibrated color-transfer claim.'}
(ROOT/'proof/daylight_reference_cp11.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({k:v['solar']for k,v in proof.items()},indent=2))
