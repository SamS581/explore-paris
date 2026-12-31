"""CP99 source-envelope two-tree native candidate; exact prior CP97 actual comparison.
Only two old synthetic proxy components are removed; no other source tree,
geometry, material, light or camera changed. Actual color/shape remains inferred.
"""
import sys,pathlib,json,gzip,hashlib,argparse,math,collections,numpy as np
import bpy
from mathutils import Vector,Euler
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
P=argparse.ArgumentParser();P.add_argument('--camera',choices=('fixed','translated'),required=True);P.add_argument('--render',action='store_true');A=P.parse_args(sys.argv[sys.argv.index('--')+1:]if '--'in sys.argv else [])
pj=F/'visible_palace_crown_native_preflight_cp99.json.gz';gm=D/'visible_palace_crown_geometry_cp99.json.gz';assert sha(pj)=='1ac5a07f5efdff11d10c8f3cd5e2e5d36e1aa0c76b7141a5da7b067aa01d0467' and sha(gm)=='d60e5b64dce52eaada78b0106dbd9de8fd9a1850b6923eab8d4fee934f052f1b'
J=json.load(gzip.open(pj));M=json.load(gzip.open(gm));assert M['source_native_preflight_sha256']==sha(pj)and J['source_native_contact_gate'] and J['actual_combined_target_hits']==1040
rp=R/'src/audit_visible_palace_crown_native_cp99.py';assert sha(rp)=='af15df53c563124c6fed00cc6a48af0dcff1975f684c1c923dd5da9ed628b30b';s=rp.read_text();marker="with gzip.open(F/'visible_palace_crown_native_preflight_cp99.json.gz','wt')";assert s.count(marker)==1
E={'__file__':str(rp),'__name__':'__main__'};exec(compile(s[:s.index(marker)],str(rp),'exec'),E);assert E['O']==J
G=E['G'];H=G['G'];S=bpy.context.scene
def refresh():
 bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get();G['dg']=dg;H['dg']=dg;return dg
dg=refresh()
def cast(o,d,dist=3000):
 h,p,n,i,ob,Mtx=S.ray_cast(dg,Vector(o),Vector(d),distance=dist);return {'object':ob.original.name,'face':int(i),'xyz_m':list(p),'normal':list(n)}if h else None
def same(a,b):return G['same'](a,b)
B0=H['bindings']();assert len(B0)==242
selected={q['osm_id']:q for q in J['actual_selected']};models={m['osm_id']:m for m in M['models']};assert set(selected)==set(models)=={'node/3098031345','node/3098031333'}
assert sum(m['source_card_count']for m in models.values())==6552 and sum(len(m['branch_segments'])for m in models.values())==504
# Exact existing disconnected components and original vertex coordinates/world
# transforms. Delete only the specified vertices and their incident faces.
rm=collections.defaultdict(lambda:{'vertices':set(),'faces':set()})
for q in selected.values():
 for k in ('leaf','trunk'):
  r=q[k];o=bpy.data.objects[r['object']];m=o.data;ids=r['vertices'];fis=r['faces']
  w=np.array([list(o.matrix_world@m.vertices[i].co)for i in ids],dtype='<f8');assert hashlib.sha256(w.tobytes()).hexdigest()==r['geometry_sha256']
  assert {p.index for p in m.polygons if set(p.vertices)&set(ids)}==set(fis)
  assert not rm[o.name]['vertices'].intersection(ids)and not rm[o.name]['faces'].intersection(fis)
  rm[o.name]['vertices'].update(ids);rm[o.name]['faces'].update(fis)
assert sum(len(q['vertices'])for q in rm.values())==48 and set(rm)=={'leaf1','leaf3','trunk'}
for name,q in rm.items():
 obj=bpy.data.objects[name];old=obj.data;assert not old.has_custom_normals
 ids=q['vertices'];fis=q['faces'];keepv=[v.index for v in old.vertices if v.index not in ids];keepf=[p.index for p in old.polygons if p.index not in fis];idx={i:k for k,i in enumerate(keepv)}
 new=bpy.data.meshes.new(name+' CP99 exact two crown clip');new.from_pydata([tuple(old.vertices[i].co)for i in keepv],[],[tuple(idx[i]for i in old.polygons[j].vertices)for j in keepf]);new.update()
 for mat in old.materials:new.materials.append(mat)
 for p,j in zip(new.polygons,keepf):p.material_index=old.polygons[j].material_index;p.use_smooth=old.polygons[j].use_smooth
 for layer in old.uv_layers:
  nu=new.uv_layers.new(name=layer.name)
  for p,j in zip(new.polygons,keepf):
   for l,k in zip(p.loop_indices,old.polygons[j].loop_indices):nu.data[l].uv=layer.data[k].uv
 assert all(tuple(new.vertices[k].co)==tuple(old.vertices[i].co)for k,i in enumerate(keepv))
 assert all(tuple(keepv[i]for i in p.vertices)==tuple(old.polygons[j].vertices)and p.material_index==old.polygons[j].material_index and p.use_smooth==old.polygons[j].use_smooth for p,j in zip(new.polygons,keepf))
 assert len(new.vertices)==len(old.vertices)-len(ids)and len(new.polygons)==len(old.polygons)-len(fis)
 obj.data=new
dg=refresh()
# All inferred branch centrelines checked against actual static nonvegetation.
# Additional source-qualified old vegetation may naturally intersect projected
# crown envelope; no building/roof or terrain crossing allowed. Base starts .05m
# beneath measured footing; centerline collision test starts .10m above footing.
branch_checks=[]
VEG=('leaf','detail_leaf','trunk','plane_','paulownia_','CP80 tree ','CP88 context ','CP31 ','CP34 ')
for oid,m in models.items():
 for k,r in enumerate(m['branch_segments']):
  a,b=Vector(r['a']),Vector(r['b']);d=(b-a).normalized();a=a+d*(.15 if k==0 else .025);end=b-d*.015;remaining=(end-a).dot(d);assert remaining>=0
  skip=0
  while remaining>0:
   h=cast(a,d,remaining)
   if not h:break
   assert h['object'].startswith(VEG),(oid,k,h)
   a=Vector(h['xyz_m'])+d*.025;remaining=(end-a).dot(d);skip+=1;assert skip<50
  branch_checks.append({'osm_id':oid,'segment':k,'vegetation_hits_skipped':skip})
assert len(branch_checks)==504
newnames={};actual_sizes=[]
def mesh_obj(name,verts,faces,mat,smooth=False):
 me=bpy.data.meshes.new(name);me.from_pydata(verts,[],faces);me.update();assert not me.validate(verbose=False,clean_customdata=False)
 obj=bpy.data.objects.new(name,me);S.collection.objects.link(obj);me.materials.append(mat)
 if smooth:
  for p in me.polygons:p.use_smooth=True
 return obj
def tube(v,f,a,b,ra,rb):
 a,b=Vector(a),Vector(b);d=(b-a).normalized();basis=d.cross(Vector((0,0,1)))
 if basis.length<1e-6:basis=d.cross(Vector((0,1,0)))
 u=basis.normalized();w=d.cross(u);i=len(v);n=10
 for p,r in ((a,ra),(b,rb)):
  for j in range(n):
   t=j*math.tau/n;v.append(tuple(p+r*(math.cos(t)*u+math.sin(t)*w)))
 for j in range(n):f.append((i+j,i+(j+1)%n,i+n+(j+1)%n,i+n+j))
 f.extend((tuple(i+j for j in range(n-1,-1,-1)),tuple(i+n+j for j in range(n))))
for oid,m in models.items():
 q=selected[oid];generic=q['mutual_municipal_source'] is None;prefix='CP99 source crown '+oid.split('/')[-1];bark='CP88 generic modeled broadleaf bark'if generic else 'CP80 generic gray brown Aesculus bark original inference'
 mat=bpy.data.materials[bark];v=[];f=[]
 for seg in m['branch_segments']:tube(v,f,seg['a'],seg['b'],seg['radius_a'],seg['radius_b'])
 ob=mesh_obj(prefix+' bark',v,f,mat,True);newnames[ob.name]=oid
 C=np.array(m['card_vertices_m']);var=np.array(m['card_variant']);lo,hi=np.array(m['source_envelope_min_max_xyz_m']);assert np.all(C>=lo)and np.all(C<=hi)
 actual_card_objects=[]
 for k in range(4):
  ix=np.flatnonzero(var==k);c=C[ix];v=c.reshape(-1,3).tolist();f=[tuple(range(i,i+4))for i in range(0,len(v),4)]
  name='CP88 original generic broadleaf twig '+str(k)if generic else 'CP80 original compound Aesculus leaf spray '+str(k)
  mat=bpy.data.materials[name];assert mat.use_nodes
  images=[n.image for n in mat.node_tree.nodes if n.type=='TEX_IMAGE' and n.image];assert images and all(i.packed_file for i in images)
  ob=mesh_obj(prefix+' spray'+str(k),v,f,mat);uv=ob.data.uv_layers.new(name='UVMap')
  for p in ob.data.polygons:
   for l,uv0 in zip(p.loop_indices,((0,0),(1,0),(1,1),(0,1))):uv.data[l].uv=uv0
  newnames[ob.name]=oid;actual_card_objects.append({'name':ob.name,'card_count':len(ix),'existing_packed_material':name,'image_names':[i.name for i in images]})
 actual_sizes.append({'osm_id':oid,'actual_bark_segments':len(m['branch_segments']),'actual_card_count':sum(q['card_count']for q in actual_card_objects),'card_objects':actual_card_objects,'source_held_p90_anchor_m':m['source_held_nearest_card_center_p90_m'],'source_held_within1p5m_fraction':m['source_held_within1p5m_fraction']})
dg=refresh();B=H['bindings']();assert set(B)==set(B0)|set(newnames)
for n,r in B0.items():
 if n in rm:assert B[n]==[bpy.data.objects[n].data.name,r[1]-len(rm[n]['vertices']),r[2]-len(rm[n]['faces']),r[3]]
 else:assert B[n]==r
# Existing CP88 + CP91 + CP97 physically relevant source/route/roof controls.
G['prior']();assert G['body']()==(G['ground'],G['bc'])
for r in G['held']:
 x,y,z=r['source']['source_xyz_m'];assert same(r['actual'],cast((x,y,100),(0,0,-1),100))
C0=bpy.data.objects['cp97_left_palace_cornice'];Q=G['Q'];W=np.array(Q['vertices']);nprofile=len(Q['profile_fraction_dz']);samples=[Vector((W[i*nprofile+1]+W[i*nprofile+2])/2)for i in range(0,len(W)//nprofile,4)]
outer=[]
for name,p in G['K']['prior_camera_candidates']['trocadero_actual'].items():
 eye=Vector(p['position_m']);hits=0
 for t in samples:
  d=t-eye;h=cast(eye,d.normalized(),float(d.length)+.10)
  if h and h['object']==C0.name:hits+=1
 assert hits>=.70*len(samples),(name,hits,len(samples));outer.append({'camera':name,'hits':hits,'samples':len(samples)})
# Recheck actual ground source and mapped-route contacts of both selected trees.
for oid,q in selected.items():
 x,y=q['osm_xy_m'];a=H['support'](x,y);assert a and a[1]==q['actual_ground_object'] and abs(a[0]-q['actual_ground_support_z_m'])<.001
 for x,y,g,n in q['actual_footprint_support']:
  a=H['support'](x,y);assert a and a[1]==n and abs(a[0]-g)<.001
# Full frozen actual two-view rays. Other rays must either remain exact or
# be newly occluded by source-bounded geometry demonstrably in front.
# Alpha card geometry hit is not an opaque rendered-pixel claim.
counts=collections.Counter();rows=[]
for r in J['rows']:
 camera=r['camera'];origin=E['pose'][camera]['position_m'];h=cast(origin,r['direction']);old=r['hit'];oid=r['candidate_osm_id'];tgt=oid in selected;now=newnames.get(h['object'])if h else None
 if not tgt:
  if same(old,h):kind='unrelated_unchanged'
  else:
   assert now and (not old or math.dist(origin,h['xyz_m'])<math.dist(origin,old['xyz_m'])+.002),(r,h)
   kind='new_source_crown_occlusion'
 elif now:kind='target_new_source_crown'
 else:
  assert not same(old,h),(r,h)
  kind='target_revealed_existing_context'
 counts[(camera,kind)]+=1;rows.append({'camera':camera,'pixel_xy':r['pixel_xy'],'old':old,'new':h,'kind':kind,'target_id':oid,'new_source_id':now})
assert len(rows)==1857 and sum(counts[(n,k)]for n in ('fixed','translated')for k in ('target_new_source_crown','target_revealed_existing_context'))==1040
assert all(counts[(n,'target_new_source_crown')]>=150 for n in ('fixed','translated')) and sum(counts[(n,'target_new_source_crown')]for n in ('fixed','translated'))>=.55*1040
# Exact previously rendered camera and source-aligned supported eye. Fixed
# replay used for all previous gates; translated pose is frozen CP97 actual.
p=E['pose'][A.camera];cam=S.camera;cam.location=Vector(p['position_m']);cam.rotation_euler=Euler(p['rotation']);cam.data.lens=p['lens_mm'];dg=refresh()
assert math.dist(cam.location,p['position_m'])<.001 and math.dist(cam.rotation_euler,p['rotation'])<1e-6
assert cam.data.lens==35 and abs(S.view_settings.exposure-p['exposure'])<1e-6 and S.cycles.samples==p['samples']==10 and [S.render.resolution_x,S.render.resolution_y]==p['resolution']==[640,360]
g=H['support'](*p['position_m'][:2]);assert g and abs(p['position_m'][2]-g[0]-1.65)<.002
for r in p['body_probes']:
 xy=np.array(p['position_m'][:2])+[r['dx'],r['dy']];a=H['support'](*xy);assert a and a[1]==r['ground'][1]and abs(a[0]-r['ground'][0])<.001
 assert cast((*xy,max(g[0],a[0])+.04),(0,0,1),2.16) is None
O={'camera':p,'source_geometry_sha256':sha(gm),'source_native_preflight_sha256':sha(pj),'source_CP97_exact_baseline_raw_sha256':E['H'][A.camera]['raw'],'actual_other_mesh_bindings':len(B0)-len(rm),'actual_removed_vertices':48,'actual_removed_components':4,'actual_new_meshes':len(newnames),'actual_branch_clearance_checks':branch_checks,'actual_tree_models':actual_sizes,'actual_CP97_outer_visibility':outer,'actual_prior_controls':[417,912,692,154,74,2,160,876,28,12,135,31,17],'actual_frozen_1857_ray_counts':[{'camera':k[0],'kind':k[1],'count':v}for k,v in sorted(counts.items())],'actual_ray_rows':rows,'limits':'Two source-qualified mapped center crown envelopes; inferred foliage and branch interior. Same-flight held anchor proximity not surveyed crown geometry. Municipal Aesculus only 1333. Geometry-ray card hits do not establish opaque material pixel coverage. No overall lifelike or photometric claim.'}
with gzip.open(F/f'visible_palace_crown_{A.camera}_candidate_audit_cp99.json.gz','wt')as f:json.dump(O,f,separators=(',',':'))
print('PASS CP99 native exact candidate',A.camera,'two trees',actual_sizes,'raycounts',counts,'outer',outer,flush=True)
if A.render:
 S.render.filepath=str(F/f'visible_palace_crown_{A.camera}_candidate_day_raw_cp99.png');bpy.ops.render.render(write_still=True)
