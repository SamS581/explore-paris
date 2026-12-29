"""Download IGN RGE ALTI point samples. Keep licensing separate from OSM."""
import json, math, pathlib, urllib.request, urllib.parse, time, hashlib
ROOT=pathlib.Path(__file__).resolve().parents[1]
# WGS84 local tangent plane, centred at mapped Tower footprint bbox midpoint.
LAT0=48.8582603; LON0=2.2945008
A=6378137.0; E2=0.00669437999014; u=math.radians(LAT0)
M=A*(1-E2)/(1-E2*math.sin(u)**2)**1.5
N=A/(1-E2*math.sin(u)**2)**.5
M_PER_LAT=math.pi/180*M; M_PER_LON=math.pi/180*N*math.cos(u)
X0=-725; X1=625; Y0=-450; Y1=675; STEP=25
API='https://data.geopf.fr/altimetrie/1.0/calcul/alti/rest/elevation.json'
def to_geo(x,y):return LON0+x/M_PER_LON,LAT0+y/M_PER_LAT
def to_xy(lon,lat):return (lon-LON0)*M_PER_LON,(lat-LAT0)*M_PER_LAT

def query(coords):
    lon='|'.join(f'{p[0]:.8f}' for p in coords);lat='|'.join(f'{p[1]:.8f}' for p in coords)
    params={'lon':lon,'lat':lat,'resource':'ign_rge_alti_wld','delimiter':'|','indent':'false','measures':'false','zonly':'false'}
    # GET respects the public endpoint; batches keep URLs below typical server limits.
    req=urllib.request.Request(API+'?'+urllib.parse.urlencode(params),headers={'User-Agent':'ExploreParis/0.1 open-data terrain research'})
    with urllib.request.urlopen(req, timeout=25) as r: result=json.loads(r.read())['elevations']
    if len(result)!=len(coords): raise ValueError('Unexpected response count')
    for d,c in zip(result,coords):
        if abs(d['lon']-c[0])>2e-7 or abs(d['lat']-c[1])>2e-7 or d['z']<-100 or d['z']>250:raise ValueError('Invalid coordinate/elevation or no data')
    return [round(float(d['z']),2) for d in result]

def main():
    xs=list(range(X0,X1+1,STEP));ys=list(range(Y0,Y1+1,STEP));coords=[to_geo(x,y) for y in ys for x in xs]
    # 2530 points, one POST query to keep request count low; GET fallback if proxy rejects POST.
    params={'lon':'|'.join(f'{p[0]:.8f}' for p in coords),'lat':'|'.join(f'{p[1]:.8f}' for p in coords),'resource':'ign_rge_alti_wld','delimiter':'|','indent':'false','measures':'false','zonly':'false'}
    try:
        req=urllib.request.Request(API,data=json.dumps(params).encode(),headers={'Content-Type':'application/json','User-Agent':'ExploreParis/0.1 open-data terrain research'})
        with urllib.request.urlopen(req,timeout=65) as r: out=json.loads(r.read())['elevations']
        assert len(out)==len(coords)
        for d,c in zip(out,coords): assert abs(d['lon']-c[0])<2e-7 and abs(d['lat']-c[1])<2e-7 and -100<d['z']<250
        z=[round(float(d['z']),2)for d in out]
    except Exception as exc:
        print('POST unavailable; GET batches:',type(exc).__name__,flush=True);z=[]
        for i in range(0,len(coords),110):
            z.extend(query(coords[i:i+110]));print(len(z),'/',len(coords),flush=True);time.sleep(0.25)
    # Additional independently sampled eye-view anchors, not part of the grid.
    anchors={'trocadero':[2.2887325,48.8619948], 'tower':[LON0,LAT0], 'north_bridge':[2.2913195,48.8603072], 'south_bridge':[2.2928468,48.8593263]}
    av=query(list(anchors.values()))
    a={k:{'lonlat':v,'xy_m':[round(x,3) for x in to_xy(*v)],'elevation_m':zz}for (k,v),zz in zip(anchors.items(),av)}
    data={'source':'IGN RGE ALTI, GeoPlateforme altimetric service','license':'Licence Ouverte 2.0','url':API,'data_spec':'https://www.data.gouv.fr/datasets/rge-alti-r','capture_date':'2026-12-29','origin_lonlat':[LON0,LAT0],'m_per_lonlat':[M_PER_LON,M_PER_LAT], 'x0':X0,'y0':Y0,'step_m':STEP,'nx':len(xs),'ny':len(ys),'z_m':z,'anchors':a}
    p=ROOT/'data/terrain_ign_open.json';p.write_text(json.dumps(data,separators=(',',':'))+'\n');print(f'{p.name}: {len(z)} samples, {min(z)} to {max(z)} m, sha256={hashlib.sha256(p.read_bytes()).hexdigest()}');print(a)
if __name__=='__main__':main()
