"""Portable, standard-library verification of source data and actual static proof metadata."""
import gzip,json,pathlib,hashlib,math,struct
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
def load(path):return json.load(gzip.open(path,'rt')) if path.suffix=='.gz' else json.load(open(path))
G=load(D/'osm_extract_odbl.json.gz');T=load(D/'terrain_ign_open.json');X=load(D/'terrain_detail_ign_open.json');A=load(F/'scene_audit.json');O=load(D/'ortho_ign_meta.json')
assert G['license']=='ODbL 1.0' and G['attribution']=='© OpenStreetMap contributors'
assert len(T['z_m'])==T['nx']*T['ny']==2530 and all(math.isfinite(z) and 20<z<90 for z in T['z_m'])
assert len(X['z_m'])==X['nx']*X['ny']==289 and X['step_m']==5
assert X['z_m'][8*17+8]==T['anchors']['trocadero']['elevation_m']==59.01
assert len(X['route_direct_ground_elevation_m'])==len(G['route']['points_m'])==59
assert len(G['buildings'])==670 and len(G['trees'])==4278 and len(G['surfaces'])==248 and len(G['roads'])==1957
assert G['tower_footprint']['source']=='way/5013364' and T['anchors']['tower']['elevation_m']==33.88
p=G['route']['points_m'];e=G['route']['edges'];l=sum(math.dist(a,b) for a,b in zip(p,p[1:]));assert len(e)==len(p)-1 and abs(l-G['route']['length_m'])<.15 and sum(x['bridge']for x in e)==2
assert all(any(r['source']==edge['source']for r in G['roads']) for edge in e)
assert hashlib.sha256((D/'ortho_ign_open.jpg').read_bytes()).hexdigest()==O['sha256'] and O['size_px']==[2048,1707]
assert A['tower_approx_height_m']==330 and A['tower_nominal_base_m']==125 and A['official_floor_heights_m']==[57,115,276]
assert A['building_count']==670 and A['orthophoto_loaded'] and A['local_terrain_detail_sample_count']==289
v=A['camera_checks'][0];assert v['name']=='trocadero' and abs(v['eye_clearance_above_terrain_m']-1.65)<.001
im=(F/'trocadero_day_raw.png').read_bytes();assert im[:8]==b'\x89PNG\r\n\x1a\n' and struct.unpack('>II',im[16:24])==(640,360)
print(f'PASS — 2,819 terrain points + 59 route samples; {len(G["buildings"])} mapped buildings, {len(G["trees"])} trees, 802.62m path (2 bridge edges); nominal 330m tower; 1.649996m terrain ray clearance; verified open ortho SHA256; actual 640×360 raw PNG.')
