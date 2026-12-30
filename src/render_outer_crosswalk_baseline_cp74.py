"""Matched exact source crossing look along the real mapped footway before
CP74 paint/proxy clips, at CP73 requalified 1.65m eye. Baseline only."""
import sys,pathlib,runpy,json,argparse
from mathutils import Vector
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof';P=argparse.ArgumentParser();P.add_argument('--render',action='store_true');P.add_argument('--camera',choices=('distal_basin','distal_basin_translate2m'),default='distal_basin');A=P.parse_args(sys.argv[sys.argv.index('--')+1:]if '--'in sys.argv else [])
sys.argv=[sys.argv[0],'--','--camera',A.camera,'--eye','fixed'];G=runpy.run_path(str(R/'src/render_distal_basal_grade_cp73.py'))
import bpy,terrace_cp2 as T
S=bpy.context.scene;i=0 if A.camera=='distal_basin'else 1;r=G['eyes'][i];pos=Vector(r['requalified_1p65m_eye_xyz_m']);target=Vector((*T.xy(192.2,38.6),4.15));S.camera.location=pos;S.camera.rotation_euler=(target-pos).to_track_quat('-Z','Y').to_euler()
O={'camera':A.camera,'actual_source_crossing_camera_xyz':list(S.camera.location),'actual_source_crossing_camera_rotation':list(S.camera.rotation_euler),'actual_camera_target_xyz':list(target),'actual_source_eye_support':r,'limits':'Exact CP73 baseline (actual prior physical preflight), separate source-requalified eye1.65m, no stripe/proxy clip. Source directed look along real mapped crossing.'}
(F/f'scene_audit_{A.camera}_crosswalk_baseline_cp74.json').write_text(json.dumps(O,indent=2)+'\n');print(O,flush=True)
if A.render:S.render.filepath=str(F/f'{A.camera}_crosswalk_day_raw_baseline_cp73.png');bpy.ops.render.render(write_still=True)
