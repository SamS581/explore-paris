"""Actual CP40 isolated right-pavilion comparison from saved candidate.
--mode baseline hides exactly eight CP40 objects; CP41 otherwise unchanged.
No visual processing, photo overlay, or altered camera/exposure.
"""
import argparse,bpy,sys,pathlib,json,math
R=pathlib.Path(__file__).resolve().parents[1];P=R/'proof'
a=argparse.ArgumentParser();a.add_argument('--mode',choices=('baseline','candidate','translated'),required=True);args=a.parse_args(sys.argv[sys.argv.index('--')+1:])
A=json.load(open(P/'scene_audit_cp40.json'))['isolated_right_palace_roof_cp40'];S=bpy.context.scene
names=A['actual_roof_object_names'];assert len(names)==8 and all(n.startswith('cp40_right_')for n in names)
for n in names:bpy.data.objects[n].hide_render=args.mode=='baseline'
cam='right_palace_roof_translate2m' if args.mode=='translated' else 'right_palace_roof'
S.camera=bpy.data.objects['AUDIT '+cam];q=next(q for q in A['predeclared_views']if q['name']==cam)
assert len(q['body_radius_24cm_probe_hits'])==0 and abs(q['eye_clearance_above_support_m']-1.65)<.04
assert math.dist(S.camera.location,q['position_m'])<1e-5 and S.camera.data.lens==32
assert S.render.resolution_x==640 and S.render.resolution_y==360 and S.cycles.samples==10
S.render.filepath=str(P/f'right_palace_{args.mode}_day_raw_cp40.png')
bpy.ops.render.render(write_still=True)
