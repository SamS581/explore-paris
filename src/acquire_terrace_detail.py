"""CP0002 local terrain, stair endpoints, wall sides, basin elevations, camera ground samples.
IGN samples are independent source layer (Licence Ouverte), not ODbL input."""
import json, math, pathlib, urllib.request, hashlib, time
from acquire_terrain import ROOT,API,to_geo,query,to_xy
T=json.load(open(ROOT/'data/terrace_osm_odbl.json'));A=T['axis']['origin_xy_m'];U=T['axis']['toward_tower_unit_xy'];V=T['axis']['cross_unit_xy']
def xy(s,t):return (A[0]+s*U[0]+t*V[0],A[1]+s*U[1]+t*V[1])
X0=-510;Y0=225;STEP=5;NX=58;NY=56
coords=[to_geo(X0+i*STEP,Y0+j*STEP)for j in range(NY)for i in range(NX)]
# All feature-sampling queries recorded with source point coordinates; no inferred wall top treated as measured.
features=[]
def add(key,points):
 start=len(coords);coords.extend(to_geo(*p)for p in points);features.append({'key':key,'offset':start,'count':len(points),'xy_m':[[round(x,3),round(y,3)]for x,y in points]})
for s in T['stairs']:
 p=s['points_m'];a,b=p[0],p[-1];add('stairs:'+s['source'],[a,b,[(a[0]+b[0])/2,(a[1]+b[1])/2]])
for s in T['walls']:
 p=s['points_m'];q=[]
 for a,b in zip(p,p[1:]):
  dx,dy=b[0]-a[0],b[1]-a[1];L=math.hypot(dx,dy)
  if L<.15:continue
  n=max(1,math.ceil(L/10))
  for i in range(n):
   t=(i+.5)/n;c=(a[0]+dx*t,a[1]+dy*t);o=(-dy/L*1.3,dx/L*1.3);q.extend([c,(c[0]+o[0],c[1]+o[1]),(c[0]-o[0],c[1]-o[1])])
 if q:add('walls:'+s['source'],q)
for s in T['paving_areas']:
 p=s['points_m'];c=(sum(x for x,y in p)/len(p),sum(y for x,y in p)/len(p));add('paving:'+s['source'],p+[c])
# Basin centerline and edges: observed bare earth is not water level.
add('main_basin_centerline',[xy(s,t)for s in range(70,191,10)for t in (-8,-3,2)])
add('main_basin_lateral_banks',[xy(s,t)for s in range(85,181,10)for t in (-15,9,-19,13)])
add('connector',T['connector']['points_m'])
refs={'svendsen_2001': [2.288778,48.861889],'schomburg_2005':[2.288748,48.861946]}
add('source_camera_ground',[to_xy(*p)for p in refs.values()])
def fetch(coords):
 p={'lon':'|'.join(f'{c[0]:.8f}'for c in coords),'lat':'|'.join(f'{c[1]:.8f}' for c in coords),'resource':'ign_rge_alti_wld','delimiter':'|','indent':'false','measures':'false','zonly':'false'}
 try:
  r=urllib.request.Request(API,data=json.dumps(p).encode(),headers={'Content-Type':'application/json','User-Agent':'ExploreParis/0.2 open data'})
  with urllib.request.urlopen(r,timeout=70) as f:d=json.loads(f.read())['elevations']
  assert len(d)==len(coords) and all(abs(x['lon']-y[0])<2e-7 and abs(x['lat']-y[1])<2e-7 and -100<x['z']<250 for x,y in zip(d,coords))
  return [round(float(x['z']),2)for x in d]
 except Exception as exc:
  print('POST fallback',type(exc).__name__,flush=True);d=[]
  for i in range(0,len(coords),100):d.extend(query(coords[i:i+100]));time.sleep(.3)
  return d
# Split only if API limit 5000 would be exceeded.
z=[]
for i in range(0,len(coords),4000):z.extend(fetch(coords[i:i+4000]));print('retrieved',len(z),'/',len(coords),flush=True)
for f in features:f['elevation_m']=z[f['offset']:f['offset']+f['count']]
res={'source':'IGN RGE ALTI GeoPlateforme','license':'Licence Ouverte 2.0','retrieval_date':'2026-12-29','x0':X0,'y0':Y0,'nx':NX,'ny':NY,'step_m':STEP,'z_m':z[:NX*NY],'measurements':{f['key']:{'xy_m':f['xy_m'],'elevation_m':f['elevation_m']} for f in features},'source_camera_names':list(refs),'limits':'Bare-earth source samples, not exact historical surface height, step geometry, wall caps, or water level.'}
p=ROOT/'data/terrain_terrace_ign_open.json';p.write_text(json.dumps(res,separators=(',',':'))+'\n');print('grid samples',NX*NY,'feature points',len(z)-NX*NY,'range',min(z),max(z),'sha256',hashlib.sha256(p.read_bytes()).hexdigest())
for s in T['stairs']:
 zs=res['measurements']['stairs:'+s['source']]['elevation_m'];print(s['source'],'count',s['step_count'],'incline',s['incline'],'rise',round(zs[1]-zs[0],3),'riser',round(abs(zs[1]-zs[0])/s['step_count'],3) if s['step_count'] else None)
print('connector grounds',res['measurements']['connector']['elevation_m']);print('basins',res['measurements']['main_basin_centerline']['elevation_m']);print('camera grounds',res['measurements']['source_camera_ground']['elevation_m'])
