"""Validate the experimental actual proofs; failure to meet realism is recorded."""
import json,hashlib,pathlib,struct,math
ROOT=pathlib.Path(__file__).resolve().parents[1];D=json.load(open(ROOT/'proof/scene_audit_cp3.json'));T=D['terrace']
assert T['modeled_treads']==T['actual_tread_top_rays_passed']==389
assert T['connector_tread_rays_total']==T['connector_tread_rays_passed']==99
assert T['terrain_overlap_max_m']==0
assert T['connector_support']['supported']==T['connector_support']['samples']==418
assert T['connector_support']['changes_gt_.30m']==5 # known blocker! not a continuous walk claim
assert T['exact_terrain_cut']['cut_triangles']==4240
checks={q['name']:q for q in D['camera_checks']}
for name in ['trocadero','lower_a','lower_b','palace_reverse','stair_mid']:
 c=checks[name];assert abs(c['eye_clearance_above_support_m']-1.65)<.01 and not c['body_radius_24cm_probe_hits']
assert math.dist(checks['lower_a']['position_m'][:2],checks['palace_reverse']['position_m'][:2])>16
assert D['facade_actual_geometry']['actual_recessed_bay_count']==77
assert T['wall_actual_geometry']['graded_stair_side_caps']==0 # no reliable mapped alignments, old caps kept
assert D['foliage_actual_geometry']['detailed_mapped_trees']==26
for p in ('trocadero','lower_a','palace_reverse'):
 f=ROOT/'proof'/f'{p}_day_raw_cp3.png';data=f.read_bytes()
 assert data[:8]==b'\x89PNG\r\n\x1a\n' and struct.unpack('>II',data[16:24])==(640,360)
 print(p,hashlib.sha256(data).hexdigest())
print('PASS CP3 static evidence and actual PNG dimensions; visual candidate rejected pending near-field repair, NOT validated walking.')
