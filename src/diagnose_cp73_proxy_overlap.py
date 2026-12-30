"""Actual cache-only physical proxy overlap and sampled fixed-view status."""
import pathlib,json,collections,numpy as np
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof';P=F/'scene_audit_distal_basin_fixed_cp73.json';J=json.load(open(P));g=collections.defaultdict(list)
for r in J['actual_proxy_overlap_samples']:g[(r['object'],r['face'])].append(r)
rows=[]
for (ob,face),a in g.items():
 o=np.array([r['old_proxy_minus_terrain_m']for r in a]);n=np.array([r['new_proxy_minus_terrain_m']for r in a])
 rows.append({'object':ob,'face':face,'actual_samples':len(a),'prior_terrain_above_proxy_count':int(sum(o<-.002)),'candidate_terrain_above_proxy_count':int(sum(n<-.002)),'candidate_proxy_above_terrain_count':int(sum(n>.002)),'candidate_within_2mm_count':int(sum(abs(n)<=.002)),'candidate_proxy_minus_actual_terrain_min_max_m':[float(min(n)),float(max(n))]})
X=[r for r in J['actual_source_changed_rays']if r['old_object']in ('paving','road')or r['new_object']in ('paving','road')]
O={'actual_preflight':'scene_audit_distal_basin_fixed_cp73.json','proxy_overlap_by_face':rows,'actual_changed_fixed_forward_rays_involving_proxy_count':len(X),'actual_fixed_forward_ray_count':J['actual_all_frozen_rays_count'],'limits':'Actual terrain/provisional proxy mixed intersections exist; forward sample rays did not change to or from proxy. Need actual fixed raw diagnostic and source-correct crossing cleanup before wider selection, no full-heading guarantee. Existing proxy faces do not establish exact painted zebra pattern.'}
(F/'distal_basal_grade_proxy_diagnostic_cp73.json').write_text(json.dumps(O,indent=2)+'\n');print(O)
