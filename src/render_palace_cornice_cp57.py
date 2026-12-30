"""CP57 measured right pavilion ledge top and conservative layered profile.
Replace exactly matching old thin generic cornice boxes only, no roof/glazing
or material edits. CP56 optional physical scene retained.
"""
import sys,pathlib,json,runpy,math,argparse
import numpy as np
from mathutils import Vector
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof';D=R/'data';P=argparse.ArgumentParser();P.add_argument('--render',action='store_true');P.add_argument('--camera',choices=('right_palace_roof_translate2m','palace_glazing_center'),default='right_palace_roof_translate2m');A=P.parse_args(sys.argv[sys.argv.index('--')+1:]if '--'in sys.argv else [])
sys.argv=[sys.argv[0],'--','--camera',A.camera];runpy.run_path(str(R/'src/render_palace_flanking_recess_cp56.py'))
import bpy
S=bpy.context.scene;dg=bpy.context.evaluated_depsgraph_get();Q=json.load(open(D/'right_palace_cornice_fit_cp57.json'));N=np.load(D/'right_palace_cornice_cp57.npz');roof=next(q for q in json.load(open(D/'bdtopo_roof_pilot_cp5_open.json'))['measured_roof_pieces']if q['source_id']==Q['right_source_piece']);P0=[Vector(p[:2])for p in roof['roof_rings_xyz_m'][0]]
o=bpy.data.objects['palace_stone'];old=o.data;V=[tuple(v.co)for v in old.vertices]
def inpoly(p,ring):
 x,y=p;inside=False
 for a,b in zip(ring,ring[1:]+ring[:1]):
  if (a[1]>y)!=(b[1]>y) and x<(b[0]-a[0])*(y-a[1])/(b[1]-a[1])+a[0]:inside=not inside
 return inside
removed=set();boxes=[]
for i in Q['source_wall_segment_indices']:
 a,b=P0[i],P0[i+1];d=b-a;L=d.length;d.normalize();n=Vector((d.y,-d.x));mid=(a+b)/2
 if inpoly(mid+n*.4,P0):n=-n
 # Exact existing build_scene_cp42 palace_wing generic band box:
 # (roof-1.35,.24,.25), centre mid+n*depth*.27, length L+.04.
 center=mid+n*.25*.27;ux=Vector((*d,0));uy=Vector((-ux.y,ux.x,0));c=Vector((*center,Q['source_old_generic_ledge_z_m']))
 vs=[c+ux*x*(L+.04)/2+uy*y*.25/2+Vector((0,0,z*.24/2))for z in(-1,1)for y in(-1,1)for x in(-1,1)]
 matches=[]
 for p in old.polygons:
  if p.index in removed or len(p.vertices)!=4:continue
  pp=[Vector(V[j])for j in p.vertices]
  if all(min((v-q).length for q in vs)<.001 for v in pp):matches.append(p.index)
 assert len(matches)==6,(i,matches);removed.update(matches);boxes.append({'source_segment':i,'removed_exact_prior_box_faces':matches})
assert len(removed)==96
F0=[];origin=[]
for p in old.polygons:
 if p.index in removed:continue
 F0.append(tuple(p.vertices));origin.append(p.index)
m=bpy.data.meshes.new(old.name+' CP57 prior narrow ledge removal');m.from_pydata(V,[],F0);m.update()
for mat in old.materials:m.materials.append(mat)
for p,i in zip(m.polygons,origin):p.material_index=old.polygons[i].material_index;p.use_smooth=old.polygons[i].use_smooth
assert len(old.uv_layers)==0 and all(tuple(m.vertices[i].co)==tuple(v.co)for i,v in enumerate(old.vertices))
o.data=m
new=bpy.data.meshes.new('CP57 measured top original layered cornice');new.from_pydata(N['vertices'].tolist(),[],N['faces'].tolist());new.update();C=bpy.data.objects.new('cp57_right_cornice',new);bpy.context.collection.objects.link(C);new.materials.append(old.materials[0])
bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get()
# Actual support top at held direct LiDAR points inside conservative width;
# source point residual vs model distinct from exact mesh interpolation.
held=[]
for r in Q['actual_source_held_top_probes']:
 x,y,z=r['source_xyz_m'];p=r['fit_z_m'];h,q,n,i=C.ray_cast(Vector((x,y,p+.15)),Vector((0,0,-1)),distance=.4)
 assert h and abs(q.z-p)<.002,(r,q)
 held.append({'source_z_m':z,'fit_z_m':p,'actual_z_m':q.z,'actual_source_abs_error_m':abs(q.z-z),'actual_plane_interp_error_m':abs(q.z-p)})
assert len(held)==29
# Recheck all source upper roof planes; unchanged separate actual objects.
R0=json.load(open(D/'right_palace_roof_fit_cp40.json'));roof_checks=[]
for r in R0['actual_roof_held_probe_targets']:
 ob=bpy.data.objects['cp40_right_roof_'+r['surface']];z=r['model_z_m'];x,y=r['scene_xy_m'];h,loc,n,i=ob.ray_cast(Vector((x,y,z+1)),Vector((0,0,-1)),distance=2);assert h and abs(loc.z-z)<.002
 roof_checks.append(abs(loc.z-z))
assert len(roof_checks)==135
# Prior exact central and narrow documented recess rays still reach backing.
A0=json.load(open(D/'palace_glazing_fit_cp42.json'));slots=json.load(open(D/'palace_flanking_recess_cp56.json'))
center=[];flanks=[]
for r in A0['facades']:
 for q in r['predeclared_actual_rays']:
  z=q['target_z_m'];a=Vector((*q['outside_xy_m'],z));b=Vector((*q['glazing_target_xy_m'],z));h,x,n,i,ob,M=S.ray_cast(dg,a,(b-a).normalized(),distance=3)
  assert h and ob.original.name=='cp42_'+r['side']+'_glass'and (x-b).length<.001;center.append((x-b).length)
for r in slots['slots']:
 for q in r['actual_predeclared_slot_rays']:
  a=Vector(q['origin_m']);b=Vector(q['target_m']);h,x,n,i,ob,M=S.ray_cast(dg,a,(b-a).normalized(),distance=2.5)
  assert h and ob.original.name=='cp56_right_flanking_'+r['side'] and i==0 and (x-b).length<.001;flanks.append((x-b).length)
assert len(center)==28 and len(flanks)==12
previous=json.load(open(F/f'scene_audit_{A.camera}_cp56.json'))
O={'source':Q,'actual_exact_old_thin_boxes_removed':boxes,'actual_old_stone_faces_removed':len(removed),'actual_other_stone_faces_preserved':len(old.polygons)-len(removed),'actual_new_cornice_triangles':len(new.polygons),'actual_top_held_rays':held,'actual_top_source_abs_p90_m':float(np.quantile([q['actual_source_abs_error_m']for q in held],.9)),'actual_top_max_interp_residual_m':max(q['actual_plane_interp_error_m']for q in held),'actual_prior_upper_roof_held_rays':len(roof_checks),'actual_prior_upper_roof_max_interp_m':max(roof_checks),'actual_prior_central_recess_rays':len(center),'actual_prior_flanking_recess_rays':len(flanks),'actual_prior_stair_gate':previous['prior_cp55_tread_footings'],'actual_prior_route_support_samples':previous['prior_cp55_connector_support_samples'],'actual_prior_route_support_lost':previous['prior_cp55_connector_support_lost'],'limits':Q['limits']}
(F/f'scene_audit_{A.camera}_cp57.json').write_text(json.dumps(O,indent=2)+'\n');print(json.dumps({'actual_prior_thin_ledge_faces_removed':len(removed),'actual_other_stone_faces_unchanged':O['actual_other_stone_faces_preserved'],'actual_source_top_held_rays':len(held),'actual_source_top_p90_m':O['actual_top_source_abs_p90_m'],'actual_top_interp_max_m':O['actual_top_max_interp_residual_m'],'actual_upper_roof_rays':len(roof_checks),'central_recess_rays':len(center),'flanking_slot_rays':len(flanks)},indent=2),flush=True)
S.camera=bpy.data.objects['AUDIT '+A.camera]
if A.render:S.render.filepath=str(F/f'{A.camera}_day_raw_cp57.png');bpy.ops.render.render(write_still=True)
