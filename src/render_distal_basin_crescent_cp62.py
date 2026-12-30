"""Source-qualified permanent distal overflow crescent on exact CP61.
Water levels/floor gaps inferred, stone profiles generalized; no jets.
"""
import sys,pathlib,runpy,json,gzip,hashlib,math,argparse,struct
import numpy as np
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
P=argparse.ArgumentParser();P.add_argument('--render',action='store_true');P.add_argument('--camera',choices=('distal_basin','distal_basin_translate2m'),default='distal_basin');A=P.parse_args(sys.argv[sys.argv.index('--')+1:]if '--'in sys.argv else [])
sys.argv=[sys.argv[0],'--','--camera',A.camera];runpy.run_path(str(R/'src/audit_distal_basin_cp62.py'))
import bpy,terrace_cp2 as T,surface_sharp_normals_cp17 as SN
from mathutils import Vector
S=bpy.context.scene;dg=bpy.context.evaluated_depsgraph_get();J=json.load(open(D/'distal_basin_fit_cp62.json'));C=json.load(gzip.open(D/'distal_basin_cut_cp62.json.gz','rt'));Q=json.load(gzip.open(D/'actual_distal_basin_mesh_cp62.json.gz','rt'));base=json.load(open(F/f'distal_basin_identity_{A.camera}_cp62.json'))
sf=D/'actual_distal_basin_mesh_cp62.json.gz';assert hashlib.sha256(sf.read_bytes()).hexdigest()==C['source_mesh_sha256']
route=[]
for a,b in zip(T.DATA['connector']['points_m'],T.DATA['connector']['points_m'][1:]):
 k=max(1,math.ceil(math.dist(a,b)/.5))
 for i in range(k):route.append(tuple(a[j]+(b[j]-a[j])*i/k for j in range(2)))
assert len(route)==417
support_names=['IGN terrain, 25 m grid, ground datum at tower','paving','terrace_treads','terrace_stair_foundations','cp55_upper_flank_stair']
def route_support(x,y):
 a=[]
 for name in support_names:
  o=bpy.data.objects.get(name)
  if o:
   h,p,n,i=o.ray_cast(Vector((x,y,150)),Vector((0,0,-1)),distance=300)
   if h:a.append((float(p.z),name))
 return max(a)if a else None
priorroute=[route_support(*q)for q in route]

def hashmesh(o):
 h=hashlib.sha256();m=o.data
 V=np.empty(len(m.vertices)*3,np.float32);m.vertices.foreach_get('co',V);h.update(V.tobytes())
 for p in m.polygons:h.update(struct.pack('<I',len(p.vertices)));h.update(struct.pack('<'+'I'*len(p.vertices),*p.vertices));h.update(struct.pack('<I?',p.material_index,p.use_smooth))
 return h.hexdigest()
oldobjects=[o for o in S.objects if o.type=='MESH'];H={o.name:hashmesh(o)for o in oldobjects};M={o.name:tuple(m.name for m in o.data.materials)for o in oldobjects}
# Exact source mesh snapshot validation before any local edit.
for name,o0 in Q['objects'].items():
 o=bpy.data.objects[name];m=o.data;assert len(m.vertices)==o0['total_vertices']and len(m.polygons)==o0['total_faces']
 for f in o0['local_faces']:
  p=m.polygons[f['face_id']];assert list(p.vertices)==f['vertex_ids']and p.material_index==f['material_index']and np.array_equal(np.array([list(m.vertices[i].co)for i in p.vertices]),np.array(f['xyz']))
# Replay exact source index cut and interpolate unchanged UV from retained
# parent source plane. Keep full old vertex array & all unaffected triangles.
terrain=bpy.data.objects['IGN terrain, 25 m grid, ground datum at tower'];old=terrain.data;nv=len(old.vertices);nf=len(old.polygons);assert (nv,nf)==(C['source_vertex_count'],C['source_face_count'])
vv=np.empty(nv*3,np.float32);old.vertices.foreach_get('co',vv);V=vv.reshape(-1,3);loops=np.empty(len(old.loops),np.int32);old.loops.foreach_get('vertex_index',loops);FF=loops.reshape(-1,3)
mats=np.empty(nf,np.int32);old.polygons.foreach_get('material_index',mats);idx=np.array(C['removed_source_faces'],np.int32);keep=np.ones(nf,bool);keep[idx]=False;oldkeep=np.flatnonzero(keep)
near=np.unique(FF[idx]);lookup={tuple(np.round(V[i].astype(float),4)):int(i)for i in near};new=[];newfaces=[];parents=[]
for f0 in C['residual_original_plane_triangles']:
 f=[]
 for v in f0['xyz']:
  k=tuple(np.round(v,4));i=lookup.get(k)
  if i is None:i=nv+len(new);lookup[k]=i;new.append(v)
  f.append(i)
 if len(set(f))<3:raise ValueError(('source residual collapse',f0))
 newfaces.append(f);parents.append(f0['parent_face_id'])
VV=np.vstack([V,np.asarray(new,np.float32)]);F2=np.vstack([FF[keep],np.asarray(newfaces,np.int32)]);M2=np.r_[mats[keep],mats[parents]]
mesh=bpy.data.meshes.new(old.name+' CP62 exact permanent crescent terrain cut');mesh.from_pydata(VV.tolist(),[],F2.tolist());mesh.update()
for mat in old.materials:mesh.materials.append(mat)
mesh.polygons.foreach_set('material_index',M2.astype(np.int32))
for uv in old.uv_layers:
 raw=np.empty(len(old.loops)*2,np.float32);uv.data.foreach_get('uv',raw);oldUV=raw.reshape(nf,3,2);out=np.empty((len(F2),3,2),np.float32);out[:len(oldkeep)]=oldUV[keep]
 for j,(i,f)in enumerate(zip(parents,newfaces)):
  a=np.c_[V[FF[i],:2].astype(float),np.ones(3)];coef=np.linalg.solve(a,oldUV[i].astype(float));out[len(oldkeep)+j]=np.c_[VV[f,:2],np.ones(3)]@coef
 u=mesh.uv_layers.new(name=uv.name);u.data.foreach_set('uv',out.ravel())
 assert np.array_equal(out[:len(oldkeep)],oldUV[keep])
assert np.array_equal(VV[:nv],V)and np.array_equal(F2[:len(oldkeep)],FF[keep])
normal=SN.apply_source_smoothing(mesh);terrain.data=mesh
# Exact old CP8 distal rim box removal, keep upstream geometry. Shorten
# right existing straight side before a tiny source-qualified transition.
ring=json.load(open(D/'main_water_shape_cp8.json'))['ring_xy_m'];zmain=J['existing_inferred_main_water_z_m'];s0=C['source_plan_cut_station_m'];R0,R1,R2,R3=C['source_plan_radii_m'];center=J['center_sc_m'];waterz=J['candidate_inferred_catch_water_z_m'];lowz=J['actual_ground_floor_source']['fit_floor_z_m'];crest=J['municipal_source']['outer_crest_fit_z_m'];maincrest=J['municipal_source']['main_side_return_crest_z_m'];transition_start=177.50
def box_coordinates(a,b,width,height,cz):
 d=Vector((b[0]-a[0],b[1]-a[1]));L=d.length;d.normalize();c=(Vector(a)+Vector(b))/2;ux=Vector((*d,0));uy=Vector((-ux.y,ux.x,0));p=Vector((*c,cz))
 return [p+ux*x*(L+.025)/2+uy*y*width/2+Vector((0,0,z*height/2))for z in(-1,1)for y in(-1,1)for x in(-1,1)]
Fbox=[(0,2,3,1),(4,5,7,6),(0,1,5,4),(2,6,7,3),(0,4,6,2),(1,3,7,5)]
rim_removed={}
for name,width,height,cz in [('limestone',.32,.34,zmain+.10),('stone_light',.42,.11,zmain+.29)]:
 o=bpy.data.objects[name];m=o.data;verts=[v.co.copy()for v in m.vertices];kill=set()
 for i in range(4,17):
  a,b=ring[i],ring[i+1];vs=box_coordinates(a,b,width,height,cz);matches=[]
  for p in m.polygons:
   if p.index in kill or len(p.vertices)!=4:continue
   if all(min((verts[j]-v).length for v in vs)<.002 for j in p.vertices):matches.append(p.index)
  assert len(matches)==6,(name,i,matches)
  kill.update(matches)
 assert len(kill)==78;keepidx=[p.index for p in m.polygons if p.index not in kill]
 m2=bpy.data.meshes.new(m.name+' CP62 exact distal coping removal');m2.from_pydata([tuple(v)for v in verts],[],[tuple(m.polygons[i].vertices)for i in keepidx]);m2.update()
 for mat in m.materials:m2.materials.append(mat)
 for p,i in zip(m2.polygons,keepidx):p.material_index=m.polygons[i].material_index;p.use_smooth=m.polygons[i].use_smooth
 for uv in m.uv_layers:
  lay=m2.uv_layers.new(name=uv.name)
  for p,i in zip(m2.polygons,keepidx):
   for a,b in zip(p.loop_indices,m.polygons[i].loop_indices):lay.data[a].uv=uv.data[b].uv
  assert all(tuple(lay.data[a].uv)==tuple(uv.data[b].uv)for p,i in zip(m2.polygons,keepidx)for a,b in zip(p.loop_indices,m.polygons[i].loop_indices))
 o.data=m2;rim_removed[name]={'exact_box_matches':13,'removed_faces':len(kill),'other_faces_unchanged':len(keepidx)}
class Batch:
 def __init__(self,name,material,scale=None):self.name=name;self.mat=material;self.scale=scale;self.v=[];self.f=[]
 def add(self,vs,fs):
  a=len(self.v);self.v.extend([tuple(v)for v in vs]);self.f.extend([tuple(a+j for j in f)for f in fs])
 def tris(self,rows,z):
  for p in rows:
   a=np.array(p);f=(0,1,2)if np.linalg.det(np.c_[a,np.ones(3)])>0 else(0,2,1);self.add([(*xy,z)for xy in p],[f])
 def build(self):
  m=bpy.data.meshes.new(self.name);m.from_pydata(self.v,[],self.f);m.update();o=bpy.data.objects.new(self.name,m);bpy.context.collection.objects.link(o);m.materials.append(bpy.data.materials[self.mat])
  if self.scale:
   uv=m.uv_layers.new(name='World UV')
   for p in m.polygons:
    ax=max(range(3),key=lambda i:abs(p.normal[i]));j,k=((1,2),(0,2),(0,1))[ax]
    for li in p.loop_indices:
     v=m.vertices[m.loops[li].vertex_index].co;uv.data[li].uv=(v[j]/self.scale,v[k]/self.scale)
  return o
stone='Warm limestone approximation';cap='Generic stone band';water='Fountain basin water, inactive jets, inferred optical material';bottom='Fountain basin submerged mineral surface, inferred'
lip=Batch('cp62_rounded_inner_lip',stone,3.);rim=Batch('cp62_municipal_outer_crest',stone,3.);ret=Batch('cp62_retained_shortened_side_wall',stone,3.);rtc=Batch('cp62_retained_shortened_side_cap',cap)
# Exact straight side shortened before the modeled narrow transition.
a=ring[4];b=ring[5];sa,ca=T.station(a);sb,cb=T.station(b);t=(transition_start-sa)/(sb-sa);stop=[a[i]+(b[i]-a[i])*t for i in range(2)]
ret.add(box_coordinates(a,stop,.32,.34,zmain+.10),Fbox);rtc.add(box_coordinates(a,stop,.42,.11,zmain+.29),Fbox)
# Actual source-qualified rounded cap + face, broad inner lip and outer
# municipal crest. Surface of water and flooring independent.
profile=[(R0-.08,zmain),(R0,maincrest-.12),(R0+.13,maincrest-.025),(R0+.28,maincrest),(R0+.55,maincrest),(R0+.74,maincrest-.035),(R1,maincrest-.19),(R1,waterz),(R1,lowz)]
outer_prof=[(R2,lowz),(R2,crest-.10),(R2+.08,crest-.025),(R2+.20,crest),(R3-.08,crest),(R3,crest-.06),(R3,lowz)]
def curve_point(rad,z,j,n):
 maxth=math.acos((s0-center[0])/rad);th=-maxth+2*maxth*j/n
 return (*T.xy(center[0]+rad*math.cos(th),center[1]+rad*math.sin(th)),z)
def sweep(batch,prof):
 N=160
 rows=[[curve_point(r,z,j,N)for j in range(N+1)]for r,z in prof]
 for i in range(len(rows)-1):
  for j in range(N):batch.add([rows[i][j],rows[i+1][j],rows[i+1][j+1],rows[i][j+1]],[(0,1,2,3)])
 return rows
liprows=sweep(lip,profile);rimrows=sweep(rim,outer_prof)
# Right short transition from original side cap to newly supported lip,
# exact source source station line and same existing water level.
st,ct=T.station(stop);end=[T.station(row[-1][:2])for row in liprows];start_profile=[(ct-.06,zmain),(ct-.04,zmain+.22),(ct+.02,zmain+.30),(ct+.08,zmain+.345),(ct+.14,zmain+.345),(ct+.20,zmain+.31),(ct+.21,zmain+.15),(ct+.21,zmain-.07),(ct+.21,zmain-.07)]
for i in range(len(profile)-1):
 a,b0=start_profile[i],start_profile[i+1]
 p=(*T.xy(st,a[0]),a[1]);q=(*T.xy(st,b0[0]),b0[1]);lip.add([p,liprows[i][-1],liprows[i+1][-1],q],[(0,1,2,3)])
new=[ret.build(),rtc.build(),lip.build(),rim.build()]
w=Batch('cp62_catch_water_visual',water);w.tris(C['water_triangles_xy'],waterz);floor=Batch('cp62_inferred_unsupported_floor_only',bottom);floor.tris(C['floor_backing_triangles_xy'],lowz);main=Batch('cp62_main_missing_distal_water_only',water);main.tris(C['main_distal_missing_water_triangles_xy'],zmain);mainfloor=Batch('cp62_main_missing_distal_floor_only',bottom);mainfloor.tris(C['main_distal_missing_water_triangles_xy'],zmain-.42)
new += [w.build(),floor.build(),main.build(),mainfloor.build()]
bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get()
def ray(x,y,h=18):
 ok,p,n,i,o,M=S.ray_cast(dg,Vector((x,y,h)),Vector((0,0,-1)),distance=30)
 return {'object':o.original.name,'z_m':float(p.z),'normal':list(n),'face':i}if ok else None
# All 102 frozen source catch targets must now reach inferred water,
# preserve controls exactly (including old unsupported exterior, if any).
newhits=[];changed=[]
for r in base['predeclared_catch_hits']:
 p=ray(*r['xy_m']);assert p and p['object']=='cp62_catch_water_visual' and abs(p['z_m']-waterz)<.002,(r,p)
 newhits.append(p)
for r in base['predeclared_controls']:
 p=ray(*r['xy_m']);oldh=r['first_hits'][0]if r['first_hits']else None
 if bool(p)!=bool(oldh)or p and (p['object']!=oldh['object']or abs(p['z_m']-oldh['z_m'])>.002):changed.append({'source':r,'after':p})
assert not changed,changed
# Actual source crest rays at 17 angles, exact sampled cap surfaces.
crests=[]
for th in np.linspace(-82.,82.,17):
 a=math.radians(th)
 for kind,r,z,name in [('inner',R0+.4,maincrest,'cp62_rounded_inner_lip'),('outer',R2+.3,crest,'cp62_municipal_outer_crest')]:
  x,y=T.xy(center[0]+r*math.cos(a),center[1]+r*math.sin(a));p=ray(x,y);assert p and p['object']==name and abs(p['z_m']-z)<.025,(kind,th,p,z);crests.append({'type':kind,'point_xy_m':[x,y],'fit_z_m':z,'actual':p})
assert len(crests)==34
# Actual source-supported floor backing only in uncovered low holes.
fo=bpy.data.objects['cp62_inferred_unsupported_floor_only'];floor_checks=[]
substantial=[tri for tri in C['floor_backing_triangles_xy'] if abs(np.linalg.det(np.c_[np.array(tri),np.ones(3)]))*.5>.005];assert len(substantial)>25
for tri in substantial[::max(1,len(substantial)//25)]:
 x,y=np.mean(tri,axis=0);h,p,n,i=fo.ray_cast(Vector((x,y,lowz+.1)),Vector((0,0,-1)),distance=.2);assert h and abs(p.z-lowz)<.002;floor_checks.append(float(p.z))
# Existing mapped source camera path support and clearance remain identical.
for r in base['positions']:
 pos=Vector(r['position_m']);p=ray(pos.x,pos.y,pos.z+.5);assert p and p['object']==r['support_object']and abs(p['z_m']-r['support_z_m'])<.002,(r,p)
 for z in(.25,.85,1.4):
  for j in range(8):
   a=j*math.tau/8;h,*rest=S.ray_cast(dg,Vector((pos.x,pos.y,r['support_z_m']+z)),Vector((math.cos(a),math.sin(a),0)),distance=.24);assert not h
# Exact prior camera and physical scene source gate state unchanged.
afterroute=[route_support(*q)for q in route];assert all(bool(a)==bool(b)and (not a or abs(a[0]-b[0])<.001)for a,b in zip(priorroute,afterroute))
assert all(hashmesh(o)==H[o.name]for o in oldobjects if o.name not in (terrain.name,'limestone','stone_light'))and all(tuple(m.name for m in o.data.materials)==M[o.name]for o in oldobjects)
P61=json.load(open(F/'scene_audit_trocadero_actual_cp61.json'))
O={'source_baseline_cp61':J['baseline_cp61'],'source_cut_summary':{k:C[k]for k in ('removed_high_area_m2','removed_area_by_plan_zone_m2','retained_low_coverage_area_m2','unsupported_floor_backing_area_m2','catch_water_area_m2','main_distal_missing_water_area_m2','max_area_reconstruction_residual_m2')},'actual_source_terrain_other_faces_preserved':len(oldkeep),'actual_source_terrain_cut_faces':len(idx),'actual_exact_residual_faces':len(newfaces),'actual_exact_old_coping_removal':rim_removed,'actual_other_mesh_hashes_unchanged':len(oldobjects)-3,'actual_all_camera_path_support_unchanged':True,'actual_connector_support_samples_after_edit':len(route),'actual_connector_support_loss_after_edit':0,'actual_catch_water_first_hit_count':len(newhits),'actual_controls_changed':changed,'actual_crest_surface_rays':crests,'actual_floor_backing_rays':len(floor_checks),'actual_new_objects':[{'name':o.name,'vertices':len(o.data.vertices),'faces':len(o.data.polygons)}for o in new],'actual_camera':A.camera,'actual_camera_xyz_m':list(S.camera.location),'actual_camera_rotation':list(S.camera.rotation_euler),'actual_exposure':S.view_settings.exposure,'actual_prior_connector_417':P61['actual_prior_route_support'],'actual_prior_connector_loss':P61['actual_prior_route_support_lost'],'actual_prior_treads_265':P61['actual_prior_treads'],'actual_prior_tower_source_support_64':len(P61['actual_arch_endpoint_pedestal_ground_contact']),'limits':J['limits']+' Generic stone/water same prior materials; no new operational jets, current water inferred.'}
(F/f'scene_audit_{A.camera}_candidate_cp62.json').write_text(json.dumps(O,indent=2)+'\n');print(json.dumps({k:v for k,v in O.items()if k.startswith('actual_')and k!='actual_crest_surface_rays'},indent=2),flush=True)
if A.render:S.render.filepath=str(F/f'{A.camera}_day_raw_candidate_cp62.png');bpy.ops.render.render(write_still=True)
