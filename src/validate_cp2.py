"""Verify pinned CP0002 inputs and (when present) actual scene audit.
  python src/validate_cp2.py --sources-only
  python src/validate_cp2.py
"""
import argparse, hashlib, json, math, pathlib, struct
import terrace_cp2 as t
root=pathlib.Path(__file__).resolve().parents[1]
def read(p):return json.loads((root/p).read_text())
data=read('data/terrace_osm_odbl.json')
elev=read('data/terrain_terrace_ign_open.json')
assert len(data['stairs'])==32 and sum(s['step_count'] is not None for s in data['stairs'])==23
assert len(data['basins'])==7 and len(data['walls'])==40
assert elev['nx']*elev['ny']==len(elev['z_m'])==3248
assert all(math.isfinite(x) and 20<x<80 for x in elev['z_m'])
assert sum(len(v['elevation_m']) for v in elev['measurements'].values())==1027
assert data['connector']['join_offset_m']<.01 and data['connector']['combined_length_m']>900
for mat in read('materials/materials_sources.json'):
 assert mat['license']=='CC0 1.0'
 for f in mat['files']:
  asset=(root/'materials'/f['path']).read_bytes()
  assert len(asset)==f['size'] and hashlib.md5(asset).hexdigest()==f['source_md5']
  assert hashlib.sha256(asset).hexdigest()==f['sha256']
fit=read('proof/tower_profile_calibration.json')
assert fit['selected'] and fit['selected_widths_m']==[68.93,40.17,16.59]
held=fit['records'][1]
assert held['train_width_fit']['mean_abs_width_residual_px']<held['prior']['mean_abs_width_residual_px']
print('CP0002 verified source counts, 6 texture hashes, mapped connector and independent analytical width calibration.')
p=argparse.ArgumentParser();p.add_argument('--sources-only',action='store_true');args=p.parse_args()
if not args.sources_only:
 a=read('proof/scene_audit_cp2.json');tr=a['terrace'];assert tr['modeled_treads']==389 and tr['connector_tread_rays_total']==99
 assert tr['connector_tread_rays_passed']>=95,'connector ray failures require repair'
 c=next(q for q in a['camera_checks'] if q['name']=='trocadero')
 assert abs(c['eye_clearance_above_terrain_m']-1.65)<.08
 png=(root/'proof/trocadero_day_raw_cp2.png').read_bytes()
 assert png[:8]==b'\x89PNG\r\n\x1a\n' and struct.unpack('>II',png[16:24])==(640,360)
 print('CP0002 actual static geometry audit and raw render dimensions verified. No runtime claim.')
