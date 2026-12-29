"""Independent source sampling of terrace level changes in the Paris pilot.
2m station-cross grid plus selected wall profiles; provenance IGN Licence Ouverte.
"""
import json, pathlib, urllib.request, math, hashlib, time
from acquire_terrain import ROOT,API,to_geo,query
import terrace_cp2 as t
S0,T0,STEP,NS,NT=-20,-66,2,47,67
coords=[to_geo(*t.xy(S0+i*STEP,T0+j*STEP))for j in range(NT)for i in range(NS)]
def fetch(cs):
 p={'lon':'|'.join(f'{c[0]:.8f}'for c in cs),'lat':'|'.join(f'{c[1]:.8f}'for c in cs),'resource':'ign_rge_alti_wld','delimiter':'|','indent':'false','measures':'false','zonly':'false'}
 try:
  req=urllib.request.Request(API,data=json.dumps(p).encode(),headers={'Content-Type':'application/json','User-Agent':'ExploreParis/0.4 open data'})
  with urllib.request.urlopen(req,timeout=70)as r:raw=json.loads(r.read())['elevations']
  assert len(raw)==len(cs) and all(abs(x['lon']-y[0])<2e-7 and abs(x['lat']-y[1])<2e-7 and -100<x['z']<250 for x,y in zip(raw,cs))
  return [round(float(x['z']),2)for x in raw]
 except Exception as exc:
  print('POST fallback',type(exc).__name__,flush=True);v=[]
  for i in range(0,len(cs),100):v.extend(query(cs[i:i+100]));time.sleep(.3)
  return v
z=[]
for i in range(0,len(coords),2000):
 z.extend(fetch(coords[i:i+2000]));print('retrieved',len(z),'of',len(coords),flush=True)
assert len(z)==NS*NT and all(30<x<70 for x in z)
out={'source':'IGN RGE ALTI GeoPlateforme','license':'Licence Ouverte 2.0','retrieval_date':'2026-12-29','axis':t.AX,'station0_m':S0,'cross0_m':T0,'step_m':STEP,'ns':NS,'nt':NT,'z_m':z,'sampling_order':'cross outer, station inner','limits':'Bare-earth 2m sampled height, not the actual construction surface, wall parapet top or a survey of graded stairs.'}
p=ROOT/'data/terrain_grade_cp4_ign_open.json';p.write_text(json.dumps(out,separators=(',',':'))+'\n');print('verified',len(z),'samples',min(z),max(z),hashlib.sha256(p.read_bytes()).hexdigest())
