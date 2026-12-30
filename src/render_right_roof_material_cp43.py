"""Isolated generic cap material comparison from exact CP40 saved scene.
No geometry, camera, light, source images, lower fascia or deck changed.
Run Blender only after exclusive slot: -b proof/paris_pilot_static_cp40.blend
-t 1 -P this script -- --render.
"""
import bpy,argparse,sys,json,pathlib,hashlib,struct,math
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof';D=R/'data'
P=argparse.ArgumentParser();P.add_argument('--render',action='store_true');A=P.parse_args(sys.argv[sys.argv.index('--')+1:] if '--' in sys.argv else [])
J=json.load(open(D/'right_roof_cap_material_cp43.json'));src=json.load(open(F/'scene_audit_cp40.json'))['isolated_right_palace_roof_cp40'];S=bpy.context.scene
K=['cp40_right_wall_upper_deck','cp40_right_wall_upper_rim','cp40_right_roof_upper_rim'];old=bpy.data.materials['Pale weathered ashlar, original generic limestone'];assert all(bpy.data.objects[k].data.materials[0]==old for k in K)
def digest(obj):
 m=obj.data;h=hashlib.sha256()
 for v in m.vertices:h.update(struct.pack('<3f',*v.co))
 for p in m.polygons:h.update(struct.pack('<I',len(p.vertices)));h.update(struct.pack('<'+'I'*len(p.vertices),*p.vertices))
 return h.hexdigest()
before={o.name:tuple(m.name for m in o.data.materials)for o in S.objects if o.type=='MESH'}
oldhash={n:digest(bpy.data.objects[n])for n in src['actual_roof_object_names']}
ratio=J['training_relative_rgb_median'];m=old.copy();m.name='CP43 generic darker weathered cap analogue from relative documentary appearance'
m.diffuse_color=(*(old.diffuse_color[i]*ratio[i]for i in range(3)),1)
bs=m.node_tree.nodes.get('Principled BSDF');c=bs.inputs['Base Color'].default_value;assert len(c)==4
bs.inputs['Base Color'].default_value=(*(c[i]*ratio[i]for i in range(3)),1)
ramps=0
for n in m.node_tree.nodes:
 if n.type=='VALTORGB':
  for e in n.color_ramp.elements:
   col=e.color;e.color=(*(col[i]*ratio[i]for i in range(3)),col[3])
  ramps+=1
assert ramps==1
for k in K:bpy.data.objects[k].data.materials[0]=m
after={o.name:tuple(m.name for m in o.data.materials)for o in S.objects if o.type=='MESH'}
assert set(k for k in before if before[k]!=after[k])==set(K)
assert all(digest(bpy.data.objects[n])==h for n,h in oldhash.items())
S.camera=bpy.data.objects['AUDIT right_palace_roof'];q=next(x for x in src['predeclared_views']if x['name']=='right_palace_roof')
assert math.dist(S.camera.location,q['position_m'])<1e-5 and S.camera.data.lens==32 and S.render.resolution_x==640 and S.render.resolution_y==360 and S.cycles.samples==10
assert abs(S.view_settings.exposure+.70)<1e-6 # Blender stores exposure as Float32

audit={'baseline_cp40':'04f3d205122098cac604a47ad5feefec55d3b208','source':J,'actual_changed_objects':[{'name':n,'before':before[n],'after':after[n],'geometry_sha256':oldhash[n]} for n in K],'actual_unchanged_other_mesh_objects':len(before)-len(K),'roof_geometry_hashes_unchanged':oldhash,'actual_exposure_stops':float(S.view_settings.exposure),'actual_new_material_rgb':list(m.diffuse_color[:3]),'predeclared_camera':q,'fixed_cap_roi_xyxy':[300,104,340,113],'fixed_lower_facade_roi_xyxy':[295,125,352,137],'limits':'Material-only generic relative appearance, not actual calibrated albedo. No new geometry/artwork/photographic texture. CP40 broader mass remains experimental. Source and actual ROI ratios not matched photo pixel-error metrics.'}
(F/'scene_audit_cp43.json').write_text(json.dumps(audit,indent=2)+'\n')
print(json.dumps(audit,indent=2),flush=True)
if A.render:
 S.render.filepath=str(F/'right_palace_roof_day_raw_cp43.png');bpy.ops.render.render(write_still=True)
