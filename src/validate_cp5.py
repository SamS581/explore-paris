"""Verify actual measured-only CP5 evidence; visual quality gate failed."""
import pathlib,json,hashlib,struct,gzip
import numpy as np
P=pathlib.Path(__file__).resolve().parents[1];m=json.load(open(P/'proof/lidar_ground_fit_cp5_05m.json'))
q=P/'data/lidar_ground_mesh_cp5_05m.npz';assert hashlib.sha256(q.read_bytes()).hexdigest()==m['mesh_sha256'];z=np.load(q);assert z['vertices'].shape==(83809,3) and z['faces'].shape==(165167,3)
assert m['supported_held_count']==25618 and m['new_measured_tin_same_support']['median_abs_m']<.02
D=json.load(open(P/'proof/scene_audit_cp5.json'));t=D['terrace'];r=D['measured_patch']
assert r['source_mesh_triangles']==165167 and len(r['omitted_inferred_stair_flights'])==16 and r['actual_source_wall_triangles']==10
assert t['modeled_treads']==t['actual_tread_top_rays_passed']==55 and t['connector_tread_rays_total']==0
assert t['connector_support']['samples']==418 and t['connector_support']['supported']==417
assert t['connector_support']['changes_gt_.30m']==0 and t['connector_support']['max_adjacent_change_m']<.30
for c in D['camera_checks']:
 if c['name'] in ('trocadero_actual','stair_mid','lower_a','lower_b','palace_reverse'):assert abs(c['eye_clearance_above_support_m']-1.65)<.01 and not c['body_radius_24cm_probe_hits']
assert D['facade_actual_geometry']['actual_source_roof_pieces']==4
assert D['foliage_actual_geometry']['municipal_source_trees']==17 and D['foliage_actual_geometry']['qualified_measured_canopies']==15
for name in ('trocadero','lower_a','palace_reverse'):
 f=P/'proof'/f'{name}_day_raw_cp5.png';b=f.read_bytes();assert b[:8]==b'\x89PNG\r\n\x1a\n' and struct.unpack('>II',b[16:24])==(640,360);print(name,hashlib.sha256(b).hexdigest())
print('PASS physical source and rendered evidence; one missing support sample and major missing vertical surface gaps remain, visual gate failed.')
