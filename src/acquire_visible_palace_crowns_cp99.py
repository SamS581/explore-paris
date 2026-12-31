"""CP99 bounded native all-level IGN classified COPC left pavilion frontage.
One public source query, only exact verified HTTP 206 ranges, 16MB cap.
No whole-file fallback/retry. Unmodified classification and official native
Lambert-93/IGN69 XYZ retained alongside local metric transform. Source
height/sector holdout definitions frozen before acquisition; no fit here.
Requires laspy2.5.4/lazrs0.6.2, NumPy and gdaltransform.
"""
import sys,pathlib,json,hashlib,subprocess,urllib.request
import numpy as np
R=pathlib.Path(__file__).resolve().parents[1];sys.path.insert(0,str(R/'.deps'))
from laspy import CopcReader,Bounds
from acquire_terrain import to_xy
URL='https://data.geopf.fr/telechargement/download/LiDARHD-NUALID/NUALHD_1-0__LAZ_LAMB93_KE_2025-06-06/LHD_FXX_0647_6863_PTS_LAMB93_IGN69.copc.laz'
TOTAL=113288904;CAP=16_000_000;BBOX=[647711.5,6862604.5,647752.5,6862659.0]
# Exact projected crop contains frozen mapped crown centers and surrounding
# support/adjacent-tree buffers; all native hierarchy levels.
class Range:
 def __init__(self):self.pos=0;self.transferred=0;self.requests=[];self.cache={}
 def tell(self):return self.pos
 def seek(self,off,whence=0):
  q=off if whence==0 else self.pos+off if whence==1 else TOTAL+off
  assert 0<=q<=TOTAL;self.pos=q;return q
 def read(self,n=-1):
  if n<0:n=TOTAL-self.pos
  n=max(0,min(n,TOTAL-self.pos))
  if not n:return b''
  a=self.pos;b=a+n-1
  # Reuse already fetched exact containing range, no overlapping downloads
  # merely to fill a block. Every new transferred byte counts against cap.
  for (x,y),raw in self.cache.items():
   if x<=a and b<=y:self.pos=b+1;return raw[a-x:b-x+1]
  assert self.transferred+n<=CAP,'16MB bounded native source cap, no full download'
  req=urllib.request.Request(URL,headers={'Range':f'bytes={a}-{b}','User-Agent':'ExploreParis CP99 bounded measured visible canopy research'})
  with urllib.request.urlopen(req,timeout=40)as f:
   assert f.status==206 and f.headers.get('Content-Range')==f'bytes {a}-{b}/{TOTAL}',(f.status,f.headers.get('Content-Range'))
   raw=f.read(n+1);assert len(raw)==n
  self.cache[(a,b)]=raw;self.transferred+=n;self.requests.append({'start':a,'end':b,'bytes':n,'sha256':hashlib.sha256(raw).hexdigest()});self.pos=b+1
  print('verified exact range',a,b,'total',self.transferred,flush=True)
  return raw
 def close(self):self.cache.clear()
def affine():
 a,b,c,d=BBOX;xy=np.array([(a,b),(a,d),(c,b),(c,d),((a+c)/2,(b+d)/2),((a+c)/2,b),((a+c)/2,d),(a,(b+d)/2),(c,(b+d)/2)])
 raw=subprocess.check_output(['gdaltransform','-s_srs','EPSG:2154','-t_srs','EPSG:4326'],input='\n'.join(f'{x:.6f} {y:.6f}'for x,y in xy).encode())
 geo=np.array([list(map(float,r.split()))[:2]for r in raw.decode().splitlines()]);local=np.array([to_xy(*p)for p in geo]);origin=xy[4]
 X=np.column_stack([np.ones(len(xy)),xy-origin]);train=[0,1,2,3,4];held=[5,6,7,8];w=np.linalg.lstsq(X[train],local[train],rcond=None)[0];err=np.linalg.norm(X@w-local,axis=1);assert max(err[held])<.01
 return origin,w,err,xy,local
stream=Range()
with CopcReader(stream,close_fd=False,http_num_threads=1)as reader:
 h=reader.header;assert int(h.point_count)==17121872
 p=reader.query(Bounds(np.array(BBOX[:2]),np.array(BBOX[2:])),resolution=None)
 xyz=np.column_stack([np.asarray(p.x),np.asarray(p.y),np.asarray(p.z)]);cls=np.asarray(p.classification).astype(np.uint8)
 assert 1000<len(p)<180000 and np.all(xyz[:,:2]>=np.array(BBOX[:2])-.005)and np.all(xyz[:,:2]<=np.array(BBOX[2:])+.005)
 origins,w,err,controls,local_controls=affine();xx=np.column_stack([np.ones(len(p)),xyz[:,:2]-origins])@w;local=np.column_stack([xx,xyz[:,2]-33.88]).astype(np.float32)
 q=R/'data/lidar_visible_palace_crowns_cp99_native_open.npz';np.savez_compressed(q,source_lambert_xyz_m=xyz,local_xyz_m=local,classification=cls,lambert_origin_m=origins,lambert_to_local_affine=w)
 meta={'source':'IGN LiDAR HD COPC native all hierarchy levels / Open Licence 2.0','license_catalog':'https://www.data.gouv.fr/datasets/nuages-de-points-lidar-hd','source_url':URL,'source_tile_record':'metadata.10704','tile_acquisition':'2023-03-03','datum':'LAMB93 / IGN69; Z relative to scene tower datum33.88m','tile_bytes':TOTAL,'tile_points':int(h.point_count),'source_minimum':h.mins.tolist(),'source_maximum':h.maxs.tolist(),'bbox_epsg2154':BBOX,'query_resolution_m':None,'strict_transferred_bytes':stream.transferred,'range_requests':stream.requests,'byte_cap':CAP,'point_count':len(p),'class_histogram':{str(int(k)):int(v)for k,v in zip(*np.unique(cls,return_counts=True))},'source_z_range_m':[float(xyz[:,2].min()),float(xyz[:,2].max())],'coordinate_affine':{'origin_local_lambert':origins.tolist(),'coefficients':w.tolist(),'control_lambert_xy':controls.tolist(),'control_scene_xy':local_controls.tolist(),'held_max_residual_m':float(max(err[5:]))},'point_archive':q.name,'archive_sha256':hashlib.sha256(q.read_bytes()).hexdigest(),'archive_bytes':q.stat().st_size,'predeclared_source_selection':{'old_CP98_failed_gate_not_changed':True,'frozen_OSM_target_ids':['node/3098031345','node/3098031333','node/3098031213'],'target_actual_green_samples_by_view':[[314,330],[197,199],[167,170]],'source_nearest_competing_OSM_center_partition':True,'same_flight_held_blocks':'((floor(x/0.75)*13+floor(y/0.75)*19)%5)==0','ground_radius_m':2.5,'minimum_ground_train':8,'minimum_ground_held':3,'ground_held_p90_limit_m':0.30,'maximum_crown_radius_m':8.0,'minimum_crown_train':30,'minimum_crown_held':12,'minimum_crown_held_per_quadrant':2,'source_height_agreement_m':4.0,'source_minimum_visible_crown_height_above_ground_m':4.0,'maximum_source_held_outside_envelope_fraction':0.10,'source_envelope_padding_m':0.40,'maximum_municipal_registration_m':2.0,'minimum_mutual_next_center_margin_m':0.5},'limits':'Raw airborne native measured points, no precise biological segmentation or tree identity guarantee. Local projection residual not source survey accuracy. Same-flight reserved spatial blocks not independent acquisition. No scene geometry or inference selected by acquisition.'}
 (R/'data/lidar_visible_palace_crowns_cp99_native_meta.json').write_text(json.dumps(meta,indent=2)+'\n');print('PASS exact bounded source',meta['point_count'],meta['class_histogram'],meta['strict_transferred_bytes'],meta['archive_sha256'],flush=True)
stream.close()
