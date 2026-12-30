"""Exact CP54 combined optional scene + source-mapped stair footprint.
Rebuild terrain mesh with original vertices, unchanged outside faces/UV,
exact residual source planes, same material, CP17 normal rule. New tread
mesh replaces mapped footprint only; geometry and physical gates before render.
"""
import sys,pathlib,json,gzip,runpy,math,argparse
import numpy as np
from mathutils import Vector
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof';D=R/'data';P=argparse.ArgumentParser();P.add_argument('--render',action='store_true');P.add_argument('--camera',choices=('right_palace_roof_translate2m','palace_glazing_center'),default='right_palace_roof_translate2m');A=P.parse_args(sys.argv[sys.argv.index('--')+1:]if '--'in sys.argv else [])
sys.argv=[sys.argv[0],'--','--camera',A.camera];runpy.run_path(str(R/'src/render_combined_quality_cp54.py'))
import bpy,terrace_cp2 as T,surface_sharp_normals_cp17 as SN
S=bpy.context.scene;dg=bpy.context.evaluated_depsgraph_get();J=json.load(open(F/'upper_flank_stair_fit_cp55.json'));C=np.load(D/'upper_stair_terrain_cut_cp55.npz');Q=json.load(open(F/'upper_stair_terrain_cut_cp55.json'));N=np.load(D/'upper_flank_stair_cp55.npz')
terrain=bpy.data.objects['IGN terrain, 25 m grid, ground datum at tower'];old=terrain.data
assert len(old.polygons)-Q['source_face_count']==Q['source_face_start_cp42']
route=T.DATA['connector']['points_m'];xy=[]
for a,b in zip(route,route[1:]):
 k=max(1,math.ceil(math.dist(a,b)/.5))
 for i in range(k):xy.append(tuple(a[j]+(b[j]-a[j])*i/k for j in range(2)))
names=['IGN terrain, 25 m grid, ground datum at tower','paving','terrace_treads','terrace_stair_foundations','cp55_upper_flank_stair']
def support(x,y):
 a=[]
 for n in names:
  o=bpy.data.objects.get(n)
  if o:
   h,p,normal,i=o.ray_cast(Vector((x,y,150)),Vector((0,0,-1)),distance=300)
   if h:a.append((p.z,n))
 return max(a)if a else None
prior=[support(*q)for q in xy]
nv=len(old.vertices);nf=len(old.polygons);vv=np.empty(nv*3,np.float32);old.vertices.foreach_get('co',vv);V=vv.reshape(-1,3)
counts=np.empty(nf,np.int32);old.polygons.foreach_get('loop_total',counts);assert np.all(counts==3)
loops=np.empty(len(old.loops),np.int32);old.loops.foreach_get('vertex_index',loops);FF=loops.reshape(-1,3)
mats=np.empty(nf,np.int32);old.polygons.foreach_get('material_index',mats);idx=C['removed_source_face_ids']+Q['source_face_start_cp42'];keep=np.ones(nf,bool);keep[idx]=False;oldkeep=np.flatnonzero(keep)
# Retain original full vertex array exactly. Weld residual vertices only
# to exact original source vertex coordinates or same local 0.1mm key.
near=np.unique(FF[idx]);lookup={tuple(np.round(V[i].astype(float),4)):int(i)for i in near};new=[];newfaces=[]
for tri in C['outside_triangles']:
 f=[]
 for v in tri:
  k=tuple(np.round(v.astype(float),4));i=lookup.get(k)
  if i is None:i=nv+len(new);lookup[k]=i;new.append(v)
  f.append(i)
 assert len(set(f))==3;newfaces.append(f)
VV=np.vstack([V,np.asarray(new,np.float32)]);F2=np.vstack([FF[keep],np.asarray(newfaces,np.int32)])
parents=C['outside_parent_source_face']+Q['source_face_start_cp42'];M2=np.r_[mats[keep],mats[parents]]
mesh=bpy.data.meshes.new(old.name+' CP55 exact mapped stair cut');mesh.from_pydata(VV.tolist(),[],F2.tolist());mesh.update()
for m in old.materials:mesh.materials.append(m)
mesh.polygons.foreach_set('material_index',M2.astype(np.int32))
# Copy original UVs for every unaffected face byte-for-byte. Interpolate
# parent source UVs on the residual triangular plane; no texture seams added
# from invented UV coordinate systems outside the exact mapped cut.
for uv in old.uv_layers:
 raw=np.empty(len(old.loops)*2,np.float32);uv.data.foreach_get('uv',raw);oldUV=raw.reshape(nf,3,2);out=np.empty((len(F2),3,2),np.float32);out[:len(oldkeep)]=oldUV[keep]
 for j,(i,f)in enumerate(zip(parents,newfaces)):
  q=V[FF[i]].astype(float);a=np.c_[q[:,:2],np.ones(3)];coef=np.linalg.solve(a,oldUV[i].astype(float));out[len(oldkeep)+j]=np.c_[VV[f,:2],np.ones(3)]@coef
 u=mesh.uv_layers.new(name=uv.name);u.data.foreach_set('uv',out.ravel())
assert len(mesh.polygons)==len(F2) and np.array_equal(F2[:len(oldkeep)],FF[keep]) and np.array_equal(VV[:nv],V)
normal_audit=SN.apply_source_smoothing(mesh);terrain.data=mesh
# Source nosing plan edges/tread risers independent geometry, same physical
# existing 1.5m generic paving scan. No new lighting or glass changes.
st=bpy.data.meshes.new('CP55 exact source mapped upper flank treads');st.from_pydata(N['vertices'].tolist(),[],N['faces'].tolist());st.update()
o=bpy.data.objects.new('cp55_upper_flank_stair',st);bpy.context.collection.objects.link(o);st.materials.append(bpy.data.materials['Stone paving approximation'])
uv=st.uv_layers.new(name='World UV')
for p in st.polygons:
 n=p.normal;axis=max(range(3),key=lambda i:abs(n[i]));u,v=(0,1)if axis==2 else((1,2)if axis==0 else(0,2))
 for j in p.loop_indices:
  co=st.vertices[st.loops[j].vertex_index].co;uv.data[j].uv=(co[u]/1.5,co[v]/1.5)
bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get()
def ray(origin,d,dist=3000):
 h,p,n,i,ob,M=S.ray_cast(dg,Vector(origin),Vector(d).normalized(),distance=dist)
 return {'object':ob.original.name,'face':i,'point':list(p),'normal':list(n),'distance_m':(p-Vector(origin)).length}if h else None
# Actual tread centers across five width fractions per source interval.
fit=J['tread_height_coef_interval_station'];lines=[np.array(q['endpoints_station_cross_m'])for q in J['lines']]
foot=[]
for i in range(53):
 a,b=lines[i:i+2]
 for frac in (.1,.3,.5,.7,.9):
  sc=.5*((1-frac)*a[0]+frac*a[1]+(1-frac)*b[0]+frac*b[1]);x,y=T.xy(*sc);z=float(fit[0]+i*fit[1]+fit[2]*(sc[0]-14))
  h=ray((x,y,z+.40),(0,0,-1),.8);assert h and h['object']==o.name and abs(h['point'][2]-z)<.002,(i,frac,h,z)
  foot.append({'interval':i,'fraction':frac,'position_m':[x,y,z],'actual':h})
# Prior mapped connector alignment untouched; support must not be lost.
post=[support(*q)for q in xy];lost=[];changes=[];treadroute=[]
for i,(a,z)in enumerate(zip(prior,post)):
 if a and not z:lost.append(i)
 if a and z and abs(a[0]-z[0])>.0001:changes.append({'point_index':i,'xy_m':xy[i],'prior_support':a,'actual_support':z,'delta_m':z[0]-a[0]})
 if z and z[1]==o.name:
  x,y=xy[i];blocks=[]
  for h in [.35,1.10,1.60]:
   for k in range(12):
    ang=k*math.tau/12;r=ray((x,y,z[0]+h),(math.cos(ang),math.sin(ang),0),.24)
    if r:blocks.append(r['object'])
  assert not blocks,(i,blocks);treadroute.append(i)
assert not lost and all(abs(q['delta_m'])<.15 for q in changes),(lost,changes)
base=json.load(open(F/'scene_audit_cp42.json'));eyes=[];stair_eye_correction=None
for q in base['camera_checks']:
 if 'actual_support_m'not in q:continue
 p=Vector(q['position_m']);h=ray(p,(0,0,-1),6);assert h,(q['name'],h)
 if q['name']=='stair_mid':
  # This non-rendered diagnostic eye is on the source-mapped staircase itself.
  # Report source-supported grade correction, retain fixed render cameras and
  # every other exact support gate. Original strict equality failure archived.
  delta=h['point'][2]-q['actual_support_m'];assert h['object']==o.name and abs(delta)<.15,(q['name'],delta,h)
  old_eye=list(p);p.z=h['point'][2]+1.65;camera_obj=bpy.data.objects['AUDIT stair_mid'];camera_obj.location=p
  camera_obj.rotation_euler=(Vector(q['target_m'])-p).to_track_quat('-Z','Y').to_euler()
  stair_eye_correction={'name':'stair_mid','prior_support_m':q['actual_support_m'],'new_source_tread_support_m':h['point'][2],'grade_delta_m':delta,'prior_diagnostic_eye_m':old_eye,'actual_diagnostic_eye_m':list(p),'eye_clearance_m':float(p.z-h['point'][2]),'only_nonrendered_diagnostic_reanchored':True}
 else:assert abs(h['point'][2]-q['actual_support_m'])<.001,(q['name'],h)
 for z0 in [.35,1.10,1.60]:
  for k in range(16):
   a=k*math.tau/16;assert ray((p.x,p.y,h['point'][2]+z0),(math.cos(a),math.sin(a),0),.24) is None,q['name']
 eyes.append(q['name'])
# Existing residual CP48 actual rays: check analytical source staircase
# intersections genuinely yield stair first hits; controls may not be covered.
RAYS=json.load(gzip.open(F/'low_gap_actual_identity_cp48.json.gz','rt'));pred={(q['camera'],tuple(q['pixel_xy'])) for q in J['analytical_prior_dark_ray_intersections']};hits=[]
for k,cam in RAYS['cameras'].items():
 for q in cam['records']:
  h=ray(q['origin_m'],q['direction'])
  hit=bool(h and h['object']==o.name)
  if hit or (k,tuple(q['pixel_xy']))in pred:hits.append({'camera':k,'pixel_xy':q['pixel_xy'],'label':q['label'],'control':q['control'],'actual_stair_first_hit':hit,'actual_first':h,'analytical_expected':(k,tuple(q['pixel_xy']))in pred})
confirmed=sum(x['actual_stair_first_hit']and x['analytical_expected']for x in hits);controls=sum(x['actual_stair_first_hit']and x['control']for x in hits)
assert confirmed>=55 and controls==0,(confirmed,controls)
O={'source_stair_fit':J,'source_terrain_cut':Q,'actual_old_terrain_vertices_unchanged':nv,'actual_old_terrain_faces_unchanged':len(oldkeep),'actual_new_residual_source_faces':len(newfaces),'actual_new_stair_tread_footings':foot,'actual_tread_footings_passed':len(foot),'actual_mapped_connector_support_samples':len(xy),'actual_mapped_connector_support_lost':lost,'actual_connector_source_grade_changes':changes,'actual_connector_tread_body_clear_samples':len(treadroute),'actual_prior_eye_clearance':eyes,'explicit_stair_mid_diagnostic_reanchor':stair_eye_correction,'actual_analytical_dark_first_hits_confirmed':confirmed,'actual_stair_control_hits':controls,'actual_gap_ray_results':hits,'normal_rule':normal_audit,'limits':'CP55 inferred tread heights constrained to exact mapped nose lines/source held grade. Existing route alignment preserved; actual local grade correction reported, no expanded walkability claim. 21.66m² previously missing source terrain inside mapped stair footprint modeled with source-supported physical treads; no surrounding fills.'}
(F/f'scene_audit_{A.camera}_cp55.json').write_text(json.dumps(O,indent=2)+'\n')
print(json.dumps({'actual_tread_footings':len(foot),'actual_connector_samples':len(xy),'actual_connector_lost':len(lost),'actual_connector_grade_changed':len(changes),'actual_connector_max_grade_change_m':max(abs(q['delta_m'])for q in changes)if changes else 0,'actual_tread_route_body_clear':len(treadroute),'actual_eyes':len(eyes),'explicit_stair_mid_diagnostic_reanchor':stair_eye_correction,'actual_analytical_confirmed':confirmed,'actual_stair_controls':controls,'actual_unchanged_terrain_faces':len(oldkeep)},indent=2),flush=True)
S.camera=bpy.data.objects['AUDIT '+A.camera]
if A.render:S.render.filepath=str(F/f'{A.camera}_day_raw_cp55.png');bpy.ops.render.render(write_still=True)
