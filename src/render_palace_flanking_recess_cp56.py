"""True narrow documentary flanking recesses on exact source right facade.
CP55 optional physical geometry retained, no ornament/inscription replication.
"""
import sys,pathlib,json,runpy,math,argparse,hashlib,struct
import numpy as np
from mathutils import Vector
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof';D=R/'data';P=argparse.ArgumentParser();P.add_argument('--render',action='store_true');P.add_argument('--camera',choices=('right_palace_roof_translate2m','palace_glazing_center'),default='right_palace_roof_translate2m');A=P.parse_args(sys.argv[sys.argv.index('--')+1:]if '--'in sys.argv else [])
sys.argv=[sys.argv[0],'--','--camera',A.camera];runpy.run_path(str(R/'src/render_upper_flank_stair_cp55.py'))
import bpy
S=bpy.context.scene;dg=bpy.context.evaluated_depsgraph_get();Q=json.load(open(D/'palace_flanking_recess_cp56.json'));B=json.load(open(F/'scene_audit_cp42.json'));prior=json.load(open(F/f'scene_audit_{A.camera}_cp55.json'))
assert prior['actual_tread_footings_passed']==265 and len(prior['actual_mapped_connector_support_lost'])==0 and prior['actual_analytical_dark_first_hits_confirmed']==59 and prior['actual_stair_control_hits']==0
o=bpy.data.objects['palace_stone'];old=o.data;V=[tuple(v.co)for v in old.vertices];oldn=len(old.polygons)
# Source face identity strictly geometric, not arbitrary polygon index.
targets={};replace=[]
for q in Q['slots']:
 a,b=[Vector(p[:2])for p in q['source_wall_segment_xyz_endpoints']];lo=q['source_wall_ground_rel_m'];hi=q['source_wall_eave_rel_m'];expected=[Vector((*p,z))for p in [a,b]for z in [lo,hi]];matches=[]
 for f in old.polygons:
  if len(f.vertices)!=4:continue
  verts=[Vector(V[i])for i in f.vertices]
  if all(min((p-x).length for x in verts)<.001 for p in expected):matches.append(f.index)
 assert len(matches)==1,(q['side'],matches);idx=matches[0];targets[idx]=q
 a0,b0=[Vector(p)for p in q['outer_opening_xy_m']];sill=q['modeled_visible_slot_sill_rel_m'];lint=q['source_existing_central_lintel_rel_m']
 # Four nonoverlapping original-plane wall strips, exact original face outside slot.
 def quad(x,y,z0,z1):return [(*x,z0),(*y,z0),(*y,z1),(*x,z1)]
 quads=[quad(a,b,lo,sill),quad(a,b,lint,hi),quad(a,a0,sill,lint),quad(b0,b,sill,lint)]
 area=(b-a).length*(hi-lo);open_area=(b0-a0).length*(lint-sill);res_area=sum((Vector(p[1])-Vector(p[0])).length*(p[2][2]-p[1][2])for p in quads)
 assert abs(area-open_area-res_area)<.002
 replace.append({'source_face':idx,'side':q['side'],'original_area_m2':area,'actual_hole_area_m2':open_area,'retained_original_plane_area_m2':res_area,'quads':quads})
# Preserve every old vertex and every non-target face and original winding.
F0=[];origin=[]
for p in old.polygons:
 if p.index in targets:continue
 F0.append(tuple(p.vertices));origin.append(p.index)
for q in replace:
 N=old.polygons[q['source_face']].normal
 for vv in q['quads']:
  v=[Vector(x)for x in vv]
  if (v[1]-v[0]).cross(v[2]-v[0]).dot(N)<0:v=v[::-1]
  i=len(V);V.extend(tuple(x)for x in v);F0.append(tuple(range(i,i+4)));origin.append(q['source_face'])
m=bpy.data.meshes.new(old.name+' CP56 exact two source wall cutouts');m.from_pydata(V,[],F0);m.update()
for mat in old.materials:m.materials.append(mat)
for p,i in zip(m.polygons,origin):p.material_index=old.polygons[i].material_index;p.use_smooth=old.polygons[i].use_smooth
assert len(old.uv_layers)==0,'preserve actual existing UV if material workflow changes'
assert all(tuple(m.vertices[i].co)==tuple(v.co)for i,v in enumerate(old.vertices))
o.data=m
# Real recessed slit faces and four reveal surfaces, no fake pasted image.
objects=[]
for q in Q['slots']:
 a,b=[Vector(p)for p in q['outer_opening_xy_m']];c,d=[Vector(p)for p in q['recessed_xy_m']];lo=q['modeled_visible_slot_sill_rel_m'];hi=q['source_existing_central_lintel_rel_m']
 v=[(*p,z)for z in (lo,hi)for p in (a,b,c,d)]
 # indices a0 b0 c0 d0 a1 b1 c1 d1 ; interior dark backing and four physical reveals
 f=[(2,3,7,6),(0,2,6,4),(3,1,5,7),(0,1,3,2),(4,6,7,5)]
 mesh=bpy.data.meshes.new('CP56 narrow flanking recess '+q['side']);mesh.from_pydata(v,[],f);mesh.update();ob=bpy.data.objects.new('cp56_right_flanking_'+q['side'],mesh);bpy.context.collection.objects.link(ob)
 mesh.materials.append(bpy.data.materials['CP44 generic dielectric dark interior glazing analogue']);mesh.materials.append(bpy.data.materials['Deep shaded window recess'])
 for p in mesh.polygons:p.material_index=0 if p.index==0 else 1
 objects.append(ob.name)
bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get()
checks=[]
for q in Q['slots']:
 for r in q['actual_predeclared_slot_rays']:
  a=Vector(r['origin_m']);b=Vector(r['target_m']);h,x,n,i,ob,M=S.ray_cast(dg,a,(b-a).normalized(),distance=2.5)
  assert h and ob.original.name=='cp56_right_flanking_'+q['side'] and i==0,(q['side'],r,ob.name if h else None,i)
  err=(x-b).length;assert err<.001
  checks.append({'side':q['side'],'actual_backing':ob.original.name,'actual_depth_residual_m':err})
# Confirm old independently qualified central apertures unchanged after cuts.
central=[]
for q in B['isolated_palace_glazing_cp42']['source_fit']['facades']:
 for r in q['predeclared_actual_rays']:
  z=r['target_z_m'];a=Vector((*r['outside_xy_m'],z));b=Vector((*r['glazing_target_xy_m'],z));h,x,n,i,ob,M=S.ray_cast(dg,a,(b-a).normalized(),distance=3.)
  assert h and ob.original.name=='cp42_'+q['side']+'_glass'and (x-b).length<.001
  central.append((x-b).length)
assert len(checks)==12 and len(central)==28
O={'source':Q,'actual_original_palace_stone_faces':oldn,'actual_target_original_faces':sorted(targets),'actual_unchanged_original_faces':oldn-len(targets),'exact_wall_area_conservation':replace,'actual_recess_objects':objects,'actual_slot_backing_rays':checks,'actual_central_aperture_rays_unchanged':len(central),'actual_central_max_residual_m':max(central),'prior_cp55_tread_footings':prior['actual_tread_footings_passed'],'prior_cp55_connector_support_samples':prior['actual_mapped_connector_support_samples'],'prior_cp55_connector_support_lost':prior['actual_mapped_connector_support_lost'],'limits':Q['limits']}
(F/f'scene_audit_{A.camera}_cp56.json').write_text(json.dumps(O,indent=2)+'\n');print(json.dumps({'actual_wall_faces_removed':len(targets),'actual_unchanged_wall_faces':oldn-len(targets),'actual_slot_backing_rays':len(checks),'actual_slot_max_residual_m':max(x['actual_depth_residual_m']for x in checks),'central_aperture_rays':len(central),'prior_tread_footing':prior['actual_tread_footings_passed']},indent=2),flush=True)
S.camera=bpy.data.objects['AUDIT '+A.camera]
if A.render:S.render.filepath=str(F/f'{A.camera}_day_raw_cp56.png');bpy.ops.render.render(write_still=True)
