"""CP50 direct existing PBR material assignment on whole verified source faces.
No world-position shader or geometry change. Same CP47 static source walls.
"""
import bpy,sys,runpy,pathlib,json,gzip,hashlib,struct,argparse
from mathutils import Vector
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof';D=R/'data';P=argparse.ArgumentParser();P.add_argument('--render',action='store_true');P.add_argument('--camera',choices=('palace_glazing_center','right_palace_roof_translate2m'),default='palace_glazing_center');A=P.parse_args(sys.argv[sys.argv.index('--')+1:]if '--'in sys.argv else [])
sys.argv=[sys.argv[0],'--','--camera','palace_glazing_center'];runpy.run_path(str(R/'src/render_upper_flank_walls_cp47.py'));S=bpy.context.scene
Q=json.load(open(D/'upper_passage_material_cp50.json'));J=json.load(gzip.open(F/'low_gap_actual_identity_cp48.json.gz','rt'));t=bpy.data.objects['IGN terrain, 25 m grid, ground datum at tower'];m=t.data
assert len(m.polygons)-Q['source_count']==Q['exact_source_start_in_cp42_47'];assert m.materials[0].name=='IGN open BD ORTHO aerial surface texture'and m.materials[1].name=='Stone paving approximation'
def digest(m):
 h=hashlib.sha256()
 for v in m.vertices:h.update(struct.pack('<3f',*v.co))
 for p in m.polygons:h.update(struct.pack('<I',len(p.vertices)));h.update(struct.pack('<'+'I'*len(p.vertices),*p.vertices))
 return h.hexdigest()
H=digest(m);orig=[p.material_index for p in m.polygons];B={o.name:[k.name for k in o.data.materials]for o in S.objects if o.type=='MESH'}
ids=[Q['exact_source_start_in_cp42_47']+i for i in Q['source_relative_face_ids']];changed=set()
for i in ids:
 p=m.polygons[i]
 if p.material_index==0:p.material_index=1;changed.add(i)
assert digest(m)==H;assert set(p.index for p in m.polygons if p.material_index!=orig[p.index])==changed
assert B=={o.name:[k.name for k in o.data.materials]for o in S.objects if o.type=='MESH'}
bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get();selected=[];maxerr=0.
for k,cam in J['cameras'].items():
 for r in cam['records']:
  h,pt,normal,i,ob,M=S.ray_cast(dg,Vector(r['origin_m']),Vector(r['direction']),distance=3000);a=r['actual_first']
  if not a:assert not h;continue
  assert h and ob.original.name==a['object']and i==a['face'];err=(pt-Vector(a['hit_m'])).length;assert err<.002;maxerr=max(maxerr,err)
  if ob.original.name==t.name and i in changed:
   assert not r['control'];selected.append({'camera':k,'pixel_xy':r['pixel_xy'],'label':r['label'],'face':i})
assert len(selected)==Q['actual_selected_dark']
O={'actual_geometry_sha256':H,'all_mesh_material_bindings_unchanged':len(B),'actual_changed_source_faces':sorted(changed),'actual_changed_source_surface_area_m2':sum(m.polygons[i].area for i in changed),'actual_all_first_hits_unchanged':sum(len(c['records'])for c in J['cameras'].values()),'actual_max_first_hit_change_m':maxerr,'actual_selected_dark_rays':selected,'actual_selected_controls':0,'limits':Q['limits'],'source_material':Q['material']}
(F/f'scene_audit_{A.camera}_cp50.json').write_text(json.dumps(O,indent=2)+'\n');print(json.dumps({'changed_source_whole_faces':len(changed),'selected_dark':len(selected),'control':0,'area_m2':O['actual_changed_source_surface_area_m2'],'all_ray_geometry_unchanged':O['actual_all_first_hits_unchanged']},indent=2),flush=True)
S.camera=bpy.data.objects['AUDIT '+A.camera]
if A.render:S.render.filepath=str(F/f'{A.camera}_day_raw_cp50.png');bpy.ops.render.render(write_still=True)
