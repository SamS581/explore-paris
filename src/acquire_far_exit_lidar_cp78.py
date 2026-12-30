"""CP78 bounded higher-resolution IGN HD public ground source crop.
Only verified HTTP206 ranges, never full tile; max32MB cumulative.
Existing CP65 affine controls verified in larger crop; this crop is inside it.
Requires laspy==2.5.4, lazrs==0.6.2, numpy. No cache or external writes except
two requested project source output files, both reproducible.
"""
import pathlib,sys,hashlib,json,urllib.request,io
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parents[1];D=ROOT/'data'
sys.path.insert(0,str(ROOT/'.deps'))
from laspy import CopcReader,Bounds
URL='https://data.geopf.fr/telechargement/download/LiDARHD-NUALID/NUALHD_1-0__LAZ_LAMB93_KE_2025-06-06/LHD_FXX_0647_6863_PTS_LAMB93_IGN69.copc.laz'
TOTAL=113288904;CAP=32_000_000;BLOCK=1048576;BBOX=[647975.,6862560.,647991.,6862576.];RES=.25
class CappedRange:
 def __init__(self):self.pos=0;self.bytes=0;self.ranges=0;self.cache={}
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
    if self.bytes+length>CAP:raise RuntimeError('32MB source byte cap; full tile never fetched')
    req=urllib.request.Request(URL,headers={'Range':f'bytes={a}-{b}','User-Agent':'ExploreParis CP78 small public source crop'})
    with urllib.request.urlopen(req,timeout=35)as response:
     assert response.status==206 and response.headers.get('Content-Range')==f'bytes {a}-{b}/{TOTAL}',(response.status,response.headers.get('Content-Range'))
     raw=response.read(length+1);assert len(raw)==length
    self.cache[k]=raw;self.bytes+=length;self.ranges+=1
    print('verified ranges',self.ranges,'bytes',self.bytes,flush=True)
   raw=self.cache[k];end=min(stop,b+1);data.append(raw[self.pos-a:end-a]);self.pos=end
  return b''.join(data)
 def close(self):self.cache.clear()
old=D/'lidar_distal_exterior_cp65_05m_open.npz';meta=json.load(open(D/'lidar_distal_exterior_cp65_05m_meta.json'));oldsha=hashlib.sha256(old.read_bytes()).hexdigest();assert oldsha==meta['archive_sha256'];assert meta['source_url']==URL and meta['tile_acquisition']=='2023-03-03'
assert all(BBOX[i]>=meta['bbox_epsg2154'][i]for i in [0,1])and all(BBOX[i]<=meta['bbox_epsg2154'][i]for i in [2,3]);assert meta['coordinate_affine']['held_max_residual_m']<.01
A=np.load(old);origin=A['lambert_origin_m'];w=A['lambert_to_local_affine'];stream=CappedRange()
with CopcReader(stream,close_fd=False,http_num_threads=1)as reader:
 h=reader.header;assert int(h.point_count)==17121872
 p=reader.query(Bounds(np.array(BBOX[:2]),np.array(BBOX[2:])),resolution=RES)
 xyz=np.column_stack([np.asarray(p.x),np.asarray(p.y),np.asarray(p.z)]);cls=np.asarray(p.classification).astype(np.uint8)
 assert 200<len(p)<100000 and np.all(xyz[:,0]>=BBOX[0]-.005)and np.all(xyz[:,0]<=BBOX[2]+.005)and np.all(xyz[:,1]>=BBOX[1]-.005)and np.all(xyz[:,1]<=BBOX[3]+.005)
 xx=np.column_stack([np.ones(len(p)),xyz[:,:2]-origin])@w;local=np.column_stack([xx,xyz[:,2]-33.88]).astype(np.float32)
 q=D/'lidar_far_exit_cp78_025m_open.npz';np.savez_compressed(q,local_xyz_m=local,classification=cls,lambert_origin_m=origin,lambert_to_local_affine=w)
 M={'source':'IGN LiDAR HD COPC / Licence Ouverte 2.0','license_catalog':meta['license_catalog'],'source_url':URL,'source_tile_record':meta['source_tile_record'],'tile_acquisition':meta['tile_acquisition'],'datum':meta['datum'],'tile_bytes':TOTAL,'tile_points':int(h.point_count),'bbox_epsg2154':BBOX,'query_resolution_m':RES,'strict_transferred_bytes':stream.bytes,'range_requests':stream.ranges,'byte_cap':CAP,'point_count':len(p),'class_histogram':{str(int(k)):int(v)for k,v in zip(*np.unique(cls,return_counts=True))},'source_z_range_m':[float(xyz[:,2].min()),float(xyz[:,2].max())],'coordinate_affine':meta['coordinate_affine'],'parent_CP65_source_archive_sha256':oldsha,'archive':q.name,'archive_sha256':hashlib.sha256(q.read_bytes()).hexdigest(),'archive_bytes':q.stat().st_size,'limits':'Source survey acquisition only. Same 2023 survey, not a new epoch. Resolution request may provide no additional points if source hierarchy exhausted. Reuse original CP73 spatial holdout block rule independently; exclude all held-block raw points before train. Do not assume data supports unsupported curb transitions or grades.'}
 (D/'lidar_far_exit_cp78_025m_meta.json').write_text(json.dumps(M,indent=2)+'\n');print(json.dumps(M,indent=2),flush=True)
stream.close()
