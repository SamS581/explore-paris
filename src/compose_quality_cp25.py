"""Combine only tested accepted CP21/22 scoped fixes on optional CP20 baseline.
No CP23 area, CP24 tree geometry, or CP18 candidate mixed. Keep CP2 main.
"""
import pathlib,ast,json
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof';S=R/'src'
s=(S/'build_scene_cp21.py').read_text();b=(S/'build_scene_cp22.py').read_text()
s=s.replace("P.add_argument('--render',action='store_true');","P.add_argument('--render',action='store_true');P.add_argument('--show-unassigned-source-cluster',action='store_true');",1)
a=s.index("for q in VEG['unassigned_source_voxels']:\n");z=s.index("# Exact mapped 2m yew points",a)
x=b.index("# Actual class5 source occupancy retained.");y=b.index("# Exact mapped 2m yew points",x)
s=s[:a]+b[x:y]+s[z:]
# Use frozen combined component manifest; exact tested refs verified externally.
manifest=json.load(open(F/'quality_combination_cp20.json'))
manifest['accepted_components'].update({'CP21':'43.383m official paired-plan parapet, source held cap/upper grade, inferred faces, no stair overlap','CP22':'source-inconsistent 273 visual leaf blobs omitted, original occupancy retained diagnostic'})
manifest['verified_component_commits'].update({'CP20':'9d5c82a73d1df8c6c4ea4bf05cef9c103673310f','CP21':'006b2478e9d7a1e4881e6b94356701ea79e486b9','CP22':'ca00cef72d9c4d885c03cf7d19dd6b3a53b4f0e6'})
manifest['limits']='Optional tested-subcomponent integration; CP2 main retained. CP18 rejected foliage envelope, CP16 wall, untinted CP13, CP23 small floor note and untested CP24 tree registry excluded. Integrated CP25 quality gate pending.'
a=s.index("report={'quality_combination':")+len("report={'quality_combination':")
z=s.index(",'context_source_geometry':",a);s=s[:a]+repr(manifest)+s[z:]
s=s.replace('build_scene_cp21.py','build_scene_cp25.py').replace('scene_audit_cp21.json','scene_audit_cp25.json').replace('paris_pilot_static_cp21.blend','paris_pilot_static_cp25.blend').replace('_day_raw_cp21.png','_day_raw_cp25.png')
s=s.replace("'type':'CP0021 new source-paired central parapet on CP20 experimental base; actual visual gate pending'","'type':'CP0025 accepted-only CP20 baseline plus CP21 real parapet and CP22 source semantic correction; combined actual gate pending'")
s=s.replace("'scene_geometry_materials':'CP20 experimental base with only CP21 mapped central parapet and exact source cap replacement inside strip; same stone material'","'scene_geometry_materials':'CP20 accepted experimental components plus CP21 source parapet and CP22 visual correction only'")
assert 'PVP=np.load' in s and 'CLUSTER=json.load'in s and 'normal_audit=SN.apply_source_smoothing'in s and 'ENV=np.load'not in s
ast.parse(s);(S/'build_scene_cp25.py').write_text(s);(F/'quality_combination_cp25.json').write_text(json.dumps(manifest,indent=2)+'\n')
print(json.dumps(manifest,indent=2))
