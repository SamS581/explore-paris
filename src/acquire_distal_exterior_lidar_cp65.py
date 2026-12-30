"""Spatially bounded, byte-capped IGN COPC source crop.
Do not download the whole 113MB tile. Only HTTP 206 verified ranges accepted.
Requires isolated laspy 2.5.4/lazrs 0.6.2 and NumPy, gdaltransform.
"""
import io,sys,pathlib,json,hashlib,math,subprocess,urllib.request,urllib.parse,time,os
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'.deps'))
from laspy import CopcReader,Bounds
from acquire_terrain import to_geo,to_xy
URL='https://data.geopf.fr/telechargement/download/LiDARHD-NUALID/NUALHD_1-0__LAZ_LAMB93_KE_2025-06-06/LHD_FXX_0647_6863_PTS_LAMB93_IGN69.copc.laz'
TOTAL=113288904;CAP=32_000_000;BLOCK=1048576
BBOX=[647934.0,6862515.0,647999.0,6862582.0]
RES=float(os.environ.get("PARIS_COPC_RESOLUTION","1.0"));assert RES in (1.0,.5)
SUFFIX="" if RES==1.0 else "_05m"
CACHE=ROOT/".copc_cache_cp5";CACHE.mkdir(exist_ok=True)
class CappedRange:
 def __init__(self):self.pos=0;self.bytes=0;self.ranges=0;self.cache={};self.reused_bytes=0
 def tell(self):return self.pos
 def seek(self,offset,whence=0):
  p=offset if whence==0 else self.pos+offset if whence==1 else TOTAL+offset
  if p<0:raise ValueError('negative range offset')
  self.pos=p;return p
 def read(self,n=-1):
  if n<0:n=TOTAL-self.pos
  n=max(0,min(n,TOTAL-self.pos))
  if not n:return b''
  stop=self.pos+n;data=[]
  while self.pos<stop:
   k=self.pos//BLOCK;a=k*BLOCK;b=min(TOTAL,a+BLOCK)-1
   if k not in self.cache:
    length=b-a+1
    if self.bytes+length>CAP:raise RuntimeError('cropped source byte cap reached; full file never fetched')
    dst=CACHE/f'{a}-{b}.bin';checksum=dst.with_suffix('.sha256')
    if dst.exists() and checksum.exists():
     raw=dst.read_bytes();assert len(raw)==length and hashlib.sha256(raw).hexdigest()==checksum.read_text().strip()
     self.reused_bytes+=length
    else:
     for retry in range(1):
      try:
       req=urllib.request.Request(URL,headers={'Range':f'bytes={a}-{b}','User-Agent':'ExploreParis CP65 source exterior COPC crop'})
       with urllib.request.urlopen(req,timeout=50)as r:
        assert r.status==206 and r.headers.get('Content-Range')==f'bytes {a}-{b}/{TOTAL}',(r.status,r.headers.get('Content-Range'))
        raw=r.read(length+1);assert len(raw)==length
       break
      except Exception as exc:
       print('range retry',a,b,retry+1,type(exc).__name__,flush=True)
       if retry==0:raise
       time.sleep(1+retry)
     dst.write_bytes(raw);checksum.write_text(hashlib.sha256(raw).hexdigest())
    self.cache[k]=raw;self.bytes+=len(raw);self.ranges+=1
    print('verified ranges',self.ranges,'bytes',self.bytes,'reused',self.reused_bytes,flush=True)
   raw=self.cache[k];end=min(stop,b+1);data.append(raw[self.pos-a:end-a]);self.pos=end
  return b''.join(data)
 def close(self):self.cache.clear()
def affine():
 # Determine local E/N frame from official Lambert projection via nine controls.
 # Hold out four corners/quadrants from fit; over this small neighborhood residual
 # must be <1cm independently. No assumed equal scales or zero rotation.
 a,b,c,d=BBOX
 xy=np.array([(a,b),(a,d),(c,b),(c,d),((a+c)/2,(b+d)/2),((a+c)/2,b),((a+c)/2,d),(a,(b+d)/2),(c,(b+d)/2)])
 raw=subprocess.check_output(['gdaltransform','-s_srs','EPSG:2154','-t_srs','EPSG:4326'],input='\n'.join(f'{x:.6f} {y:.6f}'for x,y in xy).encode())
 geo=np.array([list(map(float,r.split()))[:2]for r in raw.decode().splitlines()]);local=np.array([to_xy(*p)for p in geo]);origin=xy[4]
 X=np.column_stack([np.ones(len(xy)),xy-origin]);train=[0,1,2,3,4];held=[5,6,7,8];w=np.linalg.lstsq(X[train],local[train],rcond=None)[0];err=np.linalg.norm(X@w-local,axis=1)
 assert max(err[held])<.01,err
 return origin,w,err,xy,local
stream=CappedRange()
with CopcReader(stream,close_fd=False,http_num_threads=1)as reader:
 h=reader.header;print('header count',h.point_count,'mins',h.mins,'maxs',h.maxs,flush=True)
 assert int(h.point_count)==17121872
 p=reader.query(Bounds(np.array(BBOX[:2]),np.array(BBOX[2:])),resolution=RES)
 print('cropped raw point count',len(p),'transferred bytes',stream.bytes,flush=True)
 xyz=np.column_stack([np.asarray(p.x),np.asarray(p.y),np.asarray(p.z)]);cls=np.asarray(p.classification).astype(np.uint8)
 assert 1000<len(p)<450000 and np.all(xyz[:,0]>=BBOX[0]-.005)and np.all(xyz[:,0]<=BBOX[2]+.005) and np.all(xyz[:,1]>=BBOX[1]-.005)and np.all(xyz[:,1]<=BBOX[3]+.005)
 origins,w,err,controls,local_controls=affine()
 xx=np.column_stack([np.ones(len(p)),xyz[:,:2]-origins])@w;local=np.column_stack([xx,xyz[:,2]-33.88]).astype(np.float32)
 q=ROOT/'data'/f'lidar_distal_exterior_cp65{SUFFIX}_open.npz';np.savez_compressed(q,local_xyz_m=local,classification=cls,lambert_origin_m=origins,lambert_to_local_affine=w)
 # Preserve public source properties/statistics, no proprietary imagery.
 meta={'source':'IGN LiDAR HD COPC / Open Licence 2.0','license_catalog':'https://www.data.gouv.fr/datasets/nuages-de-points-lidar-hd','source_url':URL,'source_tile_record':'metadata.10704','tile_acquisition':'2023-03-03','datum':'LAMB93 / IGN69. Source Z converted to scene datum33.88m','tile_bytes':TOTAL,'tile_points':int(h.point_count),'source_minimum':h.mins.tolist(),'source_maximum':h.maxs.tolist(),'bbox_epsg2154':BBOX,'query_resolution_m':RES,'strict_transferred_bytes':stream.bytes,'range_requests':stream.ranges,'verified_cache_reused_bytes':stream.reused_bytes,'byte_cap':CAP,'point_count':len(p),'class_histogram':{str(int(k)):int(v)for k,v in zip(*np.unique(cls,return_counts=True))},'source_z_range_m':[float(xyz[:,2].min()),float(xyz[:,2].max())],'coordinate_affine':{'origin_local_lambert':origins.tolist(),'coefficients':w.tolist(),'control_lambert_xy':controls.tolist(),'control_scene_xy':local_controls.tolist(),'held_max_residual_m':float(max(err[5:]))},'point_archive':q.name,'archive_sha256':hashlib.sha256(q.read_bytes()).hexdigest(),'archive_bytes':q.stat().st_size,'limits':'Airborne classification and sampling resolution do not guarantee exact wall, stair, façade or canopy underside surfaces. Source geometry is measured points, not photo textures.'}
 (ROOT/'data'/f'lidar_distal_exterior_cp65{SUFFIX}_meta.json').write_text(json.dumps(meta,indent=2)+'\n')
 print('verified archive',meta['class_histogram'],'affine held residual m',meta['coordinate_affine']['held_max_residual_m'],'bytes',q.stat().st_size,flush=True)
stream.close()
