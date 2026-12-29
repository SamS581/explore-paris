"""Actual rejected CP4 evidence validation, not a realism/route pass."""
import pathlib,json,hashlib,struct
P=pathlib.Path(__file__).resolve().parents[1];D=json.load(open(P/'proof/scene_audit_cp4.json'));t=D['terrace']
assert t['selected_grade_cell_count']==4 and t['source_grade_samples']==3149
assert t['independent_grade_cell_mesh']['regraded_input_triangles']==18697
assert abs(t['independent_grade_cell_mesh']['coverage_by_cell_m2']['lower_apron_candidate']-1527.5)<.001
assert t['wall_actual_geometry']['explicit_grade_wall_segments']==53
assert t['modeled_treads']==t['actual_tread_top_rays_passed']==389
assert t['connector_tread_rays_total']==t['connector_tread_rays_passed']==99
assert t['terrain_overlap_max_m']==0
assert len(t['stair_endpoint_adjustments'])==7 and sum(len(q['snaps'])for q in t['stair_endpoint_adjustments'])==10
assert t['connector_support']['supported']==t['connector_support']['samples']==418
assert t['connector_support']['changes_gt_.30m']==3 and t['connector_support']['max_adjacent_change_m']>1.2 # explicit blocker
for q in D['camera_checks']:
 if q['name'] in ('trocadero','stair_mid','lower_a','lower_b','palace_reverse'):
  assert abs(q['eye_clearance_above_support_m']-1.65)<.01
  assert not q['body_radius_24cm_probe_hits']
for name in ('trocadero','lower_a','palace_reverse'):
 p=P/'proof'/f'{name}_day_raw_cp4.png';v=p.read_bytes();assert v[:8]==b'\x89PNG\r\n\x1a\n' and struct.unpack('>II',v[16:24])==(640,360)
 print(name,hashlib.sha256(v).hexdigest())
print('PASS evidence integrity. Visual and route grade failures retained; no quality claim.')
