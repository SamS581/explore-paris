"""Additional RGE ALTI detail around the known Trocadéro eye-view anchor; 5m sampled grid."""
import json,pathlib,hashlib,urllib.request
from acquire_terrain import ROOT,API,to_geo,query
T=json.load(open(ROOT/'data/terrain_ign_open.json'));G=json.load(open(ROOT/'data/osm_extract_odbl.json'))
cx,cy=T['anchors']['trocadero']['xy_m'];step=5;nx=ny=17;x0=cx-40;y0=cy-40
coords=[to_geo(x0+i*step,y0+j*step)for j in range(ny)for i in range(nx)]
params={'lon':'|'.join(f'{p[0]:.8f}' for p in coords),'lat':'|'.join(f'{p[1]:.8f}' for p in coords),'resource':'ign_rge_alti_wld','delimiter':'|','indent':'false','measures':'false','zonly':'false'}
try:
 req=urllib.request.Request(API,data=json.dumps(params).encode(),headers={'Content-Type':'application/json','User-Agent':'ExploreParis/0.1'})
 with urllib.request.urlopen(req,timeout=40) as r: out=json.loads(r.read())['elevations']
 assert len(out)==len(coords)
 assert all(abs(d['lon']-c[0])<2e-7 and abs(d['lat']-c[1])<2e-7 and -100<d['z']<250 for d,c in zip(out,coords))
 z=[round(float(d['z']),2)for d in out]
except Exception:
 z=[]
 for i in range(0,len(coords),100):z.extend(query(coords[i:i+100]))
route_coords=[to_geo(*xy)for xy in G['route']['points_m']];route_z=query(route_coords)
p=ROOT/'data/terrain_detail_ign_open.json';p.write_text(json.dumps({'source':'IGN RGE ALTI, GeoPlateforme altimetric service','license':'Licence Ouverte 2.0','capture_date':'2026-12-29','x0':x0,'y0':y0,'step_m':step,'nx':nx,'ny':ny,'z_m':z,'route_direct_ground_elevation_m':route_z,'limits':'Additional bare-earth point samples; bridge deck and steps need separate geometry and measurement.'},separators=(',',':'))+'\n');print(len(z),'local terrain samples; center',z[8*nx+8],'range',min(z),max(z),'route bare earth range',min(route_z),max(route_z),'sha256',hashlib.sha256(p.read_bytes()).hexdigest())
