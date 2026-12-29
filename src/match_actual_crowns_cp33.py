"""Correlate actual CP32 disconnected synthetic crown mesh components to
independently qualified CP8 measured-source trees via unique OSM point match.
Only high-margin matches selected; no unverified source IDs from rays."""
import pathlib,json,gzip,collections,numpy as np
from scipy.spatial import cKDTree
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';P=R/'proof'
A=json.load(open(P/'near_crown_identity_cp33.json'));Q=json.load(open(P/'fountain_tree_association_cp33.json'))['qualified'];O=json.load(gzip.open(D/'osm_extract_odbl.json.gz','rt'))['trees'];pts=np.array([q['xy_m']for q in O]);tr=cKDTree(pts);sel={q['osm_id']:q for q in Q}
C=collections.Counter();D0=collections.defaultdict(list);seen=set()
for r in A['records']:
 h=r['first']
 if not h or not h['object'].startswith('leaf')or not h.get('connected_component')or not h['connected_component'].get('component_center_m'):continue
 c=h['connected_component'];xy=np.array(c['component_center_m'][:2]);d,i=tr.query(xy,k=2);q=O[i[0]]
 if q['source'] not in sel or d[0]>=2.6 or d[1]-d[0]<=.5:continue
 k=(q['source'],h['object'],tuple(c['component_center_m']));C[q['source']]+=1
 if k not in seen:
  seen.add(k);D0[q['source']].append({'object':h['object'],'component_center_m':c['component_center_m'],'actual_bounds_m':c['component_bounds_m'],'extent_m':c['component_extent_m'],'distance_to_osm_m':float(d[0]),'next_nearest_margin_m':float(d[1]-d[0])})
selected=[];untouched=[]
for q in Q:
 hits=C[q['osm_id']];comps=D0[q['osm_id']]
 if hits<2:
  untouched.append({**q,'actual_near_crown_matching_ray_count':hits,'reason':'No independently supported actual visible synthetic crown identity in sampled regions'});continue
 top=max(c['actual_bounds_m'][1][2]for c in comps);source_top=q['source_ground_z_m']+q['canopy_top_above_source_ground_m']
 selected.append({**q,'actual_near_crown_matching_ray_count':hits,'actual_component_matches':comps,'max_matched_synthetic_component_top_m':top,'source_canopy_98pct_top_m':source_top,'matched_synthetic_top_minus_source_top_m':top-source_top})
j={'source_view_ray_count':A['sample_count'],'selected_count':len(selected),'selected':selected,'qualified_source_but_not_visible_matched':untouched,'limits':'Actual disconnected old visual geometry matched by unique nearest OSM point and substantial separation from next nearest mapped tree; cannot prove exact original source identity outside these matched components. Measured source envelope from classified vegetation plus independent position and open aerial corroboration; leave two unobserved qualified trees unchanged. No replacement or render yet.'}
(P/'actual_crown_association_cp33.json').write_text(json.dumps(j,indent=2)+'\n')
for q in selected:print(q['municipal_id'],q['actual_near_crown_matching_ray_count'],len(q['actual_component_matches']),q['matched_synthetic_top_minus_source_top_m'])
