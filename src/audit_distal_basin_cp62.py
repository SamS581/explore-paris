"""Exact baseline CP61 first-hit classification and new mapped-path supported
walking-eye camera, prior to any local basin geometry changes.
"""
import argparse,json,pathlib,sys,runpy,gzip,math
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
P=argparse.ArgumentParser();P.add_argument('--render',action='store_true');P.add_argument('--camera',choices=('distal_basin','distal_basin_translate2m'),default='distal_basin');A=P.parse_args(sys.argv[sys.argv.index('--')+1:]if '--'in sys.argv else [])
sys.argv=[sys.argv[0],'--','--camera','trocadero_actual'];runpy.run_path(str(R/'src/render_tower_arch_pair_cp61.py'))
import bpy
from mathutils import Vector
from mathutils.geometry import intersect_point_line
S=bpy.context.scene;dg=bpy.context.evaluated_depsgraph_get();q=json.load(open(D/'distal_basin_fit_cp62.json'));G=json.load(gzip.open(D/'osm_extract_odbl.json.gz','rt'))if not (D/'osm_extract_odbl.json').exists()else json.load(open(D/'osm_extract_odbl.json'))
import sys;sys.path.insert(0,str(R/'src'));import terrace_cp2 as T
# Original OSM way near the outer crescent, select two actual points 2m
# apart along straight second segment. No source route extension claim.
road=next(r for r in G['roads']if r['source']=='way/1192650211');assert road['kind']=='footway'
p0=Vector((*road['path_m'][-1],0));p1=Vector((*road['path_m'][-2],0));d=(p1-p0).normalized();assert (p1-p0).length>4
positions=[]
for v in (1.0,3.0):
 p=p0+d*v;h,g,n,i,o,M=S.ray_cast(dg,Vector((p.x,p.y,18)),Vector((0,0,-1)),distance=30);assert h and n.z>.5 and -2<g.z<10
 pos=Vector((p.x,p.y,g.z+1.65));blocked=[]
 for zz in (.25,.85,1.4):
  origin=Vector((p.x,p.y,g.z+zz))
  for j in range(8):
   a=j*math.tau/8;h,x,n,i,o2,M=S.ray_cast(dg,origin,Vector((math.cos(a),math.sin(a),0)),distance=.24)
   if h:blocked.append((zz,j,o2.name))
 assert not blocked,blocked
 positions.append({'position_m':list(pos),'support_z_m':float(g.z),'support_object':o.original.name,'mapped_way':road['source'],'along_segment_m':v,'eye_clearance_m':1.65,'body_radius_m':.24,'body_hits':blocked})
assert abs(math.dist(positions[0]['position_m'][:2],positions[1]['position_m'][:2])-2)<.0001
target=Vector((*T.xy(188,-2.16),2.6));i=0 if A.camera=='distal_basin'else 1;C=bpy.data.objects['AUDIT fountain_side'].copy();C.data=C.data.copy();C.name='AUDIT '+A.camera;bpy.context.collection.objects.link(C);C.location=positions[i]['position_m'];C.rotation_euler=(target-C.location).to_track_quat('-Z','Y').to_euler();S.camera=C
assert abs(S.view_settings.exposure+.70)<1e-6 and S.render.resolution_x==640 and S.render.resolution_y==360 and S.cycles.samples==10
def classify(r):
 x,y=r['xy_m'];h=18.;hits=[]
 for j in range(4):
  ok,p,n,i,o,M=S.ray_cast(dg,Vector((x,y,h)),Vector((0,0,-1)),distance=30)
  if not ok:break
  hits.append({'z_m':float(p.z),'object':o.original.name,'polygon_index':int(i),'normal':list(n)})
  h=p.z-.008
 return {**r,'first_hits':hits}
probe=[classify(r)for r in q['actual_scene_predeclared_catch_probe_targets']];controls=[classify(r)for r in q['actual_scene_predeclared_control_targets']]
O={'baseline_cp61':q['baseline_cp61'],'predeclared_catch_hits':probe,'predeclared_controls':controls,'camera':A.camera,'positions':positions,'target_m':list(target),'lens_mm':C.data.lens,'exposure':S.view_settings.exposure,'limits':'Actual baseline mesh first hit identity only; source terrain elevation interpreted separately. New camera on existing mapped footway, supported eye; not claim newly navigable whole route.'}
(F/f'distal_basin_identity_{A.camera}_cp62.json').write_text(json.dumps(O,indent=2)+'\n')
from collections import Counter
print(json.dumps({'camera_positions':positions,'first_hit_above_inferred_water_count':sum(bool(r['first_hits'])and r['first_hits'][0]['z_m']>2.05 for r in probe),'probe_count':len(probe),'first_hit_object_count':dict(Counter(r['first_hits'][0]['object']if r['first_hits']else'no hit'for r in probe))},indent=2),flush=True)
if A.render:S.render.filepath=str(F/f'{A.camera}_day_raw_baseline_cp61.png');bpy.ops.render.render(write_still=True)
