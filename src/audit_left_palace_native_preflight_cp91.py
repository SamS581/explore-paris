"""CP91 native read-only preflight on exact selected CP88 .blend.
All frozen controls replayed, no geometry mutation/render or scene save.
Inspect actual old left roof supports at selected source-cell centers and
protected lower cells. Verify source-supported roof view visibility first.
"""
import sys,pathlib,json,hashlib,subprocess,collections, numpy as np
import bpy
from mathutils import Vector
from bpy_extras.object_utils import world_to_camera_view
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
sys.path.insert(0,str(R/'src'))
from acquire_terrain import to_xy
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for q in iter(lambda:f.read(1024*1024),b''):h.update(q)
 return h.hexdigest()
C=F/'cp88_selected_cache_context_cp89.json';assert sha(C)=='cbd3caf1612848a5c385f9bcd5d13943096fd71432509423f4a247d5cabb2541'
J=json.load(open(C));assert J['source_CP88_fixed_semantic_audit_sha256']=='54c399e55571c5084d0a85049125a3bde0b8c802b23a7ce5d3c859fa8a951570'
assert sha(pathlib.Path(bpy.data.filepath))==J['serialized_blend_sha256']=='6f9864bad6e7d883963f97629dfaaecb1d7c82e84831ef267568f550f2dbdd3e'
Q=D/'left_palace_mns_tier_fit_cp91.json';assert sha(Q)=='1925a80e59b14163f6148675850759c0d86b34fc4134f58793c28383ce876b68'
T=json.load(open(Q));assert T['central_protected_source_cells_under88_5']==876 and T['central_very_low_source_cells_under85']==280
S=bpy.context.scene;bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get()
def cast(o,d,dist=3000):
 h,p,n,i,ob,M=S.ray_cast(dg,Vector(o),Vector(d),distance=dist)
 return {'object':ob.original.name,'face':int(i),'xyz_m':list(p),'normal':list(n)}if h else None
def same(a,b):
 return bool(a)==bool(b)and(not a or(a['object']==b['object']and np.linalg.norm(np.array(a['xyz_m'])-np.array(b['xyz_m']))<.002 and np.linalg.norm(np.array(a['normal'])-np.array(b['normal']))<.002))
def bindings():
 return {o.name:[o.data.name,len(o.data.vertices),len(o.data.polygons),[m.name for m in o.data.materials]]for o in S.objects if o.type=='MESH'}
assert bindings()==J['actual_scene_mesh_bindings']
def support(x,y):
 a=[]
 for n in J['source_support_object_names']:
  obj=bpy.data.objects.get(n)
  if obj:
   h,p,nn,i=obj.ray_cast(Vector((x,y,150)),Vector((0,0,-1)),distance=300)
   if h:a.append((float(p.z),n))
 return max(a)if a else None
def controls():
 for p,g,h in zip(J['source_route_xy_m'],J['actual_route_support'],J['actual_route_head_first_hits']):
  x=support(*p);assert bool(x)==bool(g) and(not x or x[1]==g[1] and abs(x[0]-g[0])<.001),(p,x,g)
  assert same(h,cast((*p,x[0]+.04),(0,0,1),2.16)if x else None)
 for r,h in J['source_protected_CP912']:assert same(h,cast(r['origin_m'],r['direction']))
 for r,h in J['source_protected_CP692']:assert same(h,cast(J['source_protected_CP692_origin_m'],r['direction']))
 for p,h in J['source_basin154']:assert same(h,cast((*p[:2],p[2]if len(p)>2 else 18),(0,0,-1),50))
 for p,h in J['source_fence74']:assert same(h,cast(p,(0,0,-1),50))
 for p,h in J['source_eyes2']:assert same(h,cast((*p[:2],p[2]+.5),(0,0,-1),50))
controls()
# Exact original fit center coordinates, no approximate affine transform
# or inferred lower court layout. Query only local static gdaltransform.
def rowcol(k):
 if k=='protected_lower':return T['protected_native_rows_cols']
 return [[r['row'],c]for r in T[k]['native_runs']for c in range(*r['columns_half_open'])]
def coords(rc):
 q=np.array([[647716.75+.5*(i+.5),6862712.75-.5*(j+.5)]for j,i in rc])
 raw=subprocess.check_output(['gdaltransform','-s_srs','EPSG:2154','-t_srs','EPSG:4326'],input=''.join(f'{a:.9f} {b:.9f}\n' for a,b in q).encode()).decode()
 return [to_xy(*map(float,l.split()[:2]))for l in raw.splitlines()]
out={}
for k,n in [('intermediate',4540),('upper',1372),('protected_lower',876)]:
 rc=rowcol(k);assert len(rc)==n
 xy=coords(rc);hits=[cast((*p,100),(0,0,-1),100)for p in xy]
 counts=collections.Counter(h['object']if h else 'miss'for h in hits)
 roofs=[h['xyz_m'][2]for h in hits if h and h['object']=='roof']
 out[k]={'count':n,'object_counts':dict(counts),'existing_roof_z_m_quantiles':np.quantile(roofs,[0,.1,.5,.9,1]).tolist()if roofs else [],'rows':[{'rowcol':r,'xy_m':p,'hit':h}for r,p,h in zip(rc,xy,hits)]}
# Camera fixed on documented pre-existing walking-eye pose, CP88 upstream
# geometry may alter ground support; verify actual current pose and clearance.
A=json.load(open(F/'scene_audit_cp42.json'));views={}
for name in ('palace_glazing_center','palace_reverse','right_palace_roof','right_palace_roof_translate2m'):
 cam=bpy.data.objects.get('AUDIT '+name);assert cam
 a=next(q for q in A['camera_checks']if q['name']==name);p=cam.matrix_world.translation
 assert np.linalg.norm(np.array(p)-np.array(a['position_m']))<.001 and cam.data.lens==a['lens_mm']
 g=support(p.x,p.y);eye=float(p.z-g[0])if g else None
 clear=not cast((p.x,p.y,g[0]+.04),(0,0,1),2.16)if g else False
 v={}
 for k in ('intermediate','upper'):
  pts=[Vector((*q['xy_m'],q['model_z_rel_m']))for q in T[k]['held_actual_probes']]
  proj=[world_to_camera_view(S,cam,q)for q in pts]
  visible=[i for i,u in enumerate(proj)if 0<=u.x<=1 and 0<=u.y<=1 and u.z>0]
  # Old scene occlusion from same eye toward proposed source height.
  exposed=0
  for i in visible:
   d=pts[i]-p; h=cast(p,d.normalized(),float(d.length)-.1)
   if not h:exposed+=1
  v[k]={'held_projected_in_frame':len(visible),'old_scene_open_to_proposed_source_height':exposed,'pixel_bbox':[float(min(proj[i].x for i in visible)*640),float((1-max(proj[i].y for i in visible))*360),float(max(proj[i].x for i in visible)*640),float((1-min(proj[i].y for i in visible))*360)]if visible else None}
 views[name]={'eye_position_m':list(p),'lens_mm':cam.data.lens,'pose_supported_eye_m':eye,'vertical_clearance':clear,'rotation':list(cam.rotation_euler),'source_visibility':v}
O={'source_CP88_exact_cache_sha':J['serialized_blend_sha256'],'source_fit_sha':sha(Q),'all_prior_mesh_bindings_exact':len(bindings()),'prior_actual_controls_passed':{'route_support_head':417,'source_CP912':912,'source_CP692':692,'basin':154,'fence':74,'eyes':2},'source_cell_actual_supports':out,'existing_camera_source_visibility':views,'limits':'Read-only actual native first-hit evidence, no geometry placed. Existing roof first-hit support may include inaccurate generic facade; source contours remain candidate only, no blanket overlap, no new roof access or hidden courtyard claim.'}
import gzip
with gzip.open(F/'left_palace_native_preflight_cp91.json.gz','wt')as f:json.dump(O,f,separators=(',',':'))
print('CP91 PREVIEW NATIVE SUPPORT',[(k,q['object_counts'],q['existing_roof_z_m_quantiles'])for k,q in out.items()],flush=True)
print('CP91 EXISTING VIEWS',json.dumps(views),flush=True)
print('PASS exact CP88 prior controls; no geometry mutation',flush=True)
