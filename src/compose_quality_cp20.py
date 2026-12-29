"""Compose only independently selected visual components, without merging
experimental branch default entry points. Optional flags *only* after their
separate actual visual gate is accepted. Output remains an experimental scene.
"""
import argparse,ast,json,pathlib
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof';S=R/'src'
p=argparse.ArgumentParser();p.add_argument('--accepted-canopy',action='store_true');p.add_argument('--accepted-normalized-scans',action='store_true');a=p.parse_args()
def source(n):return (S/f'build_scene_cp{n}.py').read_text()
def splice(t,start,end,r):
 x=t.index(start);y=t.index(end,x);return t[:x]+r+t[y:]
def span(t,start,end):
 x=t.index(start);y=t.index(end,x);return t[x:y]
s=source(19 if a.accepted_normalized_scans else 17);b14=source(14);b15=source(15);b18=source(18)
# Preserve only CP12 native daylight and CP10 accepted terrain baseline.
s=s.replace('import terrace_cut_cp3 as CUT','import terrace_cut_cp3 as CUT\nimport context_facade_cp14 as CF\nimport mapped_yew_geometry_cp15 as YEW')
s=s.replace("VEG=json.load",span(b14,"REG={r['osm_id']","VEG=json.load")+"VEG=json.load",1)
s=s.replace("batches={k:Batch(k,m)for k,m in mats.items()}",span(b14,"# Source declared structural families","batches={k:Batch(k,m)for k,m in mats.items()}")+"batches={k:Batch(k,m)for k,m in mats.items()}",1)
s=s.replace(" if palace:continue # old guessed single-roof wing replaced by actual four qualified source pieces\n extrude",span(b14," if palace:continue # old guessed single-roof wing replaced by actual four qualified source pieces\n"," extrude")+" extrude",1)
assert "CF.build_context" in s
s=splice(s,"for t in G['trees']:\n","# Municipal trees",span(b15,"YRECS=json.load","# Municipal trees"))
s=splice(s,"# Visually informed ornamental cone yews","objects=[]",span(b15,"# Exact mapped 2m yew points","objects=[]"))
if a.accepted_canopy:
 s=splice(s,"for q in VEG['unassigned_source_voxels']:\n","# Exact mapped 2m yew points",span(b18,"ENV=np.load","# Visually informed ornamental cone yews"))
if a.accepted_normalized_scans:
 # Exact source clip remains, weld only truly coincident vertices, no coordinate
 # displacements in the verified input; use precomputed compact source artifact.
 s=s.replace("import terrace_cut_cp3 as CUT","import terrace_cut_cp3 as CUT\nimport surface_sharp_normals_cp17 as SN",1)
 s=s.replace("offset=len(MV);MV.extend(CLIP['new_vertices'].tolist());MF.extend([[offset+i for i in q]for q in CLIP['new_faces']]);MF_ASPHALT.extend(CLIP['new_inside_flags'].tolist())","WELD=np.load(D/'path_material_exact_welded_cp20.npz');MV.extend(WELD['vertices_new'].tolist());MF.extend(WELD['new_faces'].tolist());MF_ASPHALT.extend(CLIP['new_inside_flags'].tolist())")
 s=s.replace("poly('water',river,[river_z]*len(river))","normal_audit=SN.apply_source_smoothing(terrain_mesh)\npoly('water',river,[river_z]*len(river))")
manifest={'accepted_components':{'CP10':'source-supported adaptive ground closure','CP12':'native daylight scoped appearance','CP14':'source eave envelopes, generic modeled context facade','CP15':'24 mapped yews with modeled foliage','CP17':'shading-only shallow normals'},'optional_components':{},'limits':'Combined actual quality gate not yet conducted. CP2 remains selected. Unaccepted CP16 wall and CP13 untinted materials not included.'}
if a.accepted_canopy:manifest['optional_components']['CP18']='source-distance-limited foreground inferred envelope'
if a.accepted_normalized_scans:manifest['optional_components']['CP19']='exact mapped path clipping plus normalized generic scan colors; CP20 zero-displacement weld enables smooth topology'
s=s.replace("report={'type':","report={'quality_combination':"+repr(manifest)+",'context_source_geometry':context_audit,'mapped_yew_geometry':yew_audit,'source_surface_normal_smoothing':normal_audit,'type':",1) if a.accepted_normalized_scans else s.replace("report={'type':","report={'quality_combination':"+repr(manifest)+",'context_source_geometry':context_audit,'mapped_yew_geometry':yew_audit,'type':",1)
# Rename only output artifacts, not source inputs.
old=19 if a.accepted_normalized_scans else 17
s=s.replace(f'build_scene_cp{old}.py','build_scene_cp20.py').replace(f'scene_audit_cp{old}.json','scene_audit_cp20.json').replace(f'paris_pilot_static_cp{old}.blend','paris_pilot_static_cp20.blend').replace(f'_day_raw_cp{old}.png','_day_raw_cp20.png')
ast.parse(s);assert 'CF.build_context'in s and 'YEW.draw_mapped_yew'in s and 'SN.apply_source_smoothing'in s
(S/'build_scene_cp20.py').write_text(s);(F/'quality_combination_cp20.json').write_text(json.dumps(manifest,indent=2)+'\n')
print(json.dumps(manifest,indent=2))
