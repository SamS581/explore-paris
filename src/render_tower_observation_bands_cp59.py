"""CP57 fixed baseline or independently source-proportioned CP59 exterior bands.
No interiors, no night lighting or copied decorative elements. Actual physical
source and prior ground/route gates precede any matched render.
"""
import sys,pathlib,json,runpy,argparse,math,hashlib,struct
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof';D=R/'data'
P=argparse.ArgumentParser();P.add_argument('--render',action='store_true');P.add_argument('--baseline',action='store_true');P.add_argument('--camera',choices=('trocadero_actual','trocadero_translate2m_cp59'),default='trocadero_actual');A=P.parse_args(sys.argv[sys.argv.index('--')+1:]if '--'in sys.argv else [])
sys.argv=[sys.argv[0],'--','--camera','palace_glazing_center'];runpy.run_path(str(R/'src/render_palace_cornice_cp57.py'))
import bpy
from mathutils import Vector
S=bpy.context.scene;Q=json.load(open(D/'tower_observation_bands_cp59.json'));p=json.load(open(F/'scene_audit_palace_glazing_center_cp57.json'))
assert abs(S.view_settings.exposure+.70)<1e-6 and S.render.resolution_x==640 and S.render.resolution_y==360 and S.cycles.samples==10
def digest(o):
 h=hashlib.sha256();m=o.data
 for v in m.vertices:h.update(struct.pack('<3f',*v.co))
 for q in m.polygons:h.update(struct.pack('<I',len(q.vertices)));h.update(struct.pack('<'+'I'*len(q.vertices),*q.vertices));h.update(struct.pack('<I?',q.material_index,q.use_smooth))
 h.update(struct.pack('<16f',*(v for row in o.matrix_world for v in row)))
 return h.hexdigest()
old=[o for o in S.objects if o.type=='MESH'];H={o.name:digest(o)for o in old};B={o.name:tuple(m.name for m in o.data.materials)for o in old}
dg=bpy.context.evaluated_depsgraph_get();C=bpy.data.objects['AUDIT trocadero_actual'];base=C.location.copy();target=Vector((0,0,125))
d=target-base;side=Vector((-d.y,d.x,0)).normalized();pos=base.copy()
if A.camera=='trocadero_translate2m_cp59':pos+=side*2
hit,g,no,i,o,M=S.ray_cast(dg,Vector((pos.x,pos.y,pos.z+2)),Vector((0,0,-1)),distance=6);assert hit and no.z>.5 and abs(g.z-base.z+1.65)<.20
pos.z=g.z+1.65
if A.camera=='trocadero_actual':assert (pos-base).length<.0001
def clearance(pos):
 dg=bpy.context.evaluated_depsgraph_get();blocked=[]
 for z in (.25,.85,1.4):
  start=Vector((pos.x,pos.y,pos.z-1.65+z))
  for j in range(8):
   a=j*math.tau/8;h,x,n,i,o,M=S.ray_cast(dg,start,Vector((math.cos(a),math.sin(a),0)),distance=.24)
   if h:blocked.append((z,j,o.name))
 assert not blocked,blocked
clearance(pos)
if A.camera!='trocadero_actual':
 C=C.copy();C.data=C.data.copy();C.name='AUDIT '+A.camera;bpy.context.collection.objects.link(C);C.location=pos;C.rotation_euler=(target-pos).to_track_quat('-Z','Y').to_euler()
S.camera=C
sq=math.sqrt(.5)
def tr(x,y,z,k=0):
 a=k*math.pi/2;xx=x*math.cos(a)-y*math.sin(a);yy=x*math.sin(a)+y*math.cos(a)
 return (sq*(xx-yy),sq*(xx+yy),z)
class Batch:
 def __init__(self,name,material):self.name=name;self.material=material;self.v=[];self.f=[]
 def face(self,vs,k):
  a=len(self.v);self.v+= [tr(*v,k)for v in vs];self.f.append(tuple(range(a,len(self.v))))
 def rib(self,x,y0,y1,z0,z1,dx,dy,k):
  a=len(self.v);self.v += [tr(x+sx*dx/2,y+sy*dy/2,z,k)for z,y in((z0,y0),(z1,y1))for sy in(-1,1)for sx in(-1,1)]
  self.f += [tuple(a+i for i in f)for f in ((0,2,3,1),(4,5,7,6),(0,1,5,4),(2,6,7,3),(0,4,6,2),(1,3,7,5))]
 def build(self):
  m=bpy.data.meshes.new(self.name);m.from_pydata(self.v,[],self.f);m.update();o=bpy.data.objects.new(self.name,m);bpy.context.collection.objects.link(o);m.materials.append(bpy.data.materials[self.material]);return o
def wall(b,w,z0,z1,y0,y1,k):
 b.face([(-w/2,y0,z0),(w/2,y0,z0),(w/2,y1,z1),(-w/2,y1,z1)],k)
def fascia(name,z,w,oldh,h,count):
 # Only source-supported missing extent below prior slab; no replacement
 # of old structure. Simple bounded visual face and rib relief, not exact
 # rivets/inscriptions. Above old lower edge old box remains intact.
 b=Batch(name+'_panels','Shadowed painted iron lattice');rib=Batch(name+'_rib_relief','Painted wrought iron, dark historic visual analogue')
 y=w/2
 for k in range(4):
  wall(b,w-.5,z-h,z-oldh+.018,y-.25,y+.025,k)
  # Thin side trim and solid rib relief spanning existing box and new panel.
  for i in range(count+1):
   x=-w/2+.2+(w-.4)*i/count
   rib.rib(x,y-.12,y+.13,z-h+.06,z-.05,.24 if z==57 else .18,.20,k)
  for zz,yy in ((z-h+.03,y-.12),(z-.10,y+.10)):
   wall(rib,w,zz,zz+.16,yy,yy,k)
 return [b.build(),rib.build()]
new=[];rays=[]
if not A.baseline:
 H0=Q['candidate_rounded_height_m'];w0,w1,w2=Q['prior_deck_width_m'];assert Q['fixed_floor_z_m']==[57,115,276] and all(x['new_abs_proxy_error_m']<x['prior_abs_proxy_error_m'] for x in Q['held_exterior_fascia_proxy_checks'])
 new+=fascia('cp59_first_fascia',57,w0,3.2,H0['first_fascia'],18)
 new+=fascia('cp59_second_fascia',115,w1,3.,H0['second_fascia'],13)
 # Modern photographed pavilion face ONLY (local +y, Trocadero side).
 # Existing lower strip remains z57.7..60.2; add missing upper glazed band.
 w=w0-4;y=w0/2-1.7;zt=57.7+H0['first_glazing'];gb=Batch('cp59_first_documented_upper_glass','Observation glazing, artistic tint');fr=Batch('cp59_first_documented_upper_frame','Painted wrought iron, dark historic visual analogue')
 wall(gb,w,60.2,zt,y,y,0)
 for i in range(24):fr.rib(-w/2+w*i/23,y+.05,y+.05,60.18,zt+.18,.19,.16,0)
 wall(fr,w+.35,zt,zt+.20,y+.10,y+.10,0)
 new += [gb.build(),fr.build()]
 # Official lower enclosed summit, observed exterior band only; no floorplan.
 w=w2-.9;z=276.35;zt=z+H0['summit_enclosed'];g=Batch('cp59_summit_enclosed_exterior','Observation glazing, artistic tint');f=Batch('cp59_summit_enclosed_frames','Painted wrought iron, dark historic visual analogue')
 for k in range(4):
  wall(g,w,z,zt,w/2,w/2,k)
  for i in range(9):f.rib(-w/2+w*i/8,w/2+.06,w/2+.06,z,zt+.14,.17,.16,k)
  wall(f,w+.18,zt,zt+.24,w/2+.12,w/2+.12,k)
 new += [g.build(),f.build()]
 bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get()
 for band,z,w,oldh,h in [('first',57,w0,3.2,H0['first_fascia']),('second',115,w1,3.,H0['second_fascia'])]:
  # New-only lower fascia surface, centre intervals avoiding rib lines.
  obj=bpy.data.objects['cp59_'+band+'_fascia_panels']
  for k in range(4):
   for t in(-.27,0,.27):
    zz=z-(oldh+h)/2;a=Vector(tr(t*w,w/2+2,zz,k));v=Vector(tr(t*w,w/2-2,zz,k))-a
    h0,x,n,i=obj.ray_cast(a,v.normalized(),distance=4)
    assert h0,(band,k,t);rays.append({'band':band,'side':k,'actual_hit':list(x),'expected_z':zz})
 assert len(rays)==24
 assert len(new)==8 and all(min(v.co.z for v in o.data.vertices)>50 for o in new)
assert all(digest(o)==H[o.name]for o in old) and all(tuple(m.name for m in o.data.materials)==B[o.name]for o in old)
clearance(pos)
O={'baseline_mode':A.baseline,'camera':A.camera,'source_fit':Q,'actual_exact_prior_geometry_hashes':H,'actual_unchanged_prior_material_bindings':len(B),'actual_new_objects':[{'name':o.name,'faces':len(o.data.polygons),'vertices':len(o.data.vertices),'z_min':min(v.co.z for v in o.data.vertices),'z_max':max(v.co.z for v in o.data.vertices)}for o in new],'actual_new_fascia_surface_rays':rays,'actual_camera_xyz_m':list(C.location),'actual_camera_rotation':list(C.rotation_euler),'actual_ground_support_m':g.z if A.baseline else float(pos.z-1.65),'actual_horizontal_translation_m':math.hypot(pos.x-base.x,pos.y-base.y),'actual_clearance_m':1.65,'actual_exposure':S.view_settings.exposure,'actual_prior_source_top_held':len(p['actual_top_held_rays']),'actual_prior_roof_held':p['actual_prior_upper_roof_held_rays'],'actual_prior_central_recesses':p['actual_prior_central_recess_rays'],'actual_prior_flanking_recesses':p['actual_prior_flanking_recess_rays'],'actual_prior_tread_footings':p['actual_prior_stair_gate'],'actual_prior_route_support':p['actual_prior_route_support_samples'],'actual_prior_route_support_lost':p['actual_prior_route_support_lost'],'limits':Q['limits']}
tag='baseline_cp57'if A.baseline else'candidate_cp59';(F/f'scene_audit_{A.camera}_{tag}.json').write_text(json.dumps(O,indent=2)+'\n');print(json.dumps({k:O[k]for k in O if k.startswith('actual_')and k!='actual_exact_prior_geometry_hashes'},indent=2),flush=True)
if A.render:S.render.filepath=str(F/f'{A.camera}_day_raw_{tag}.png');bpy.ops.render.render(write_still=True)
