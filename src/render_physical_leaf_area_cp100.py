"""CP100 direct physical leaf mesh candidate on exact CP97 baseline.
CP99 rejected alpha canopy is not selected; exact old proxy removal and branch
geometry retained, leaves replace alpha cards with fixed physical leaf-area
model. No emission, alpha compositing, camera/lighting or unrelated edits.
"""
import sys,pathlib,json,gzip,hashlib,argparse,math,collections,numpy as np
import bpy
from mathutils import Vector,Euler
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
P=argparse.ArgumentParser();P.add_argument('--camera',choices=('fixed','translated'),required=True);P.add_argument('--render',action='store_true');A=P.parse_args(sys.argv[sys.argv.index('--')+1:]if '--'in sys.argv else [])
pj=F/'visible_palace_crown_native_preflight_cp99.json.gz';gm=D/'visible_palace_crown_geometry_cp99.json.gz';assert sha(pj)=='1ac5a07f5efdff11d10c8f3cd5e2e5d36e1aa0c76b7141a5da7b067aa01d0467' and sha(gm)=='d60e5b64dce52eaada78b0106dbd9de8fd9a1850b6923eab8d4fee934f052f1b'
J=json.load(gzip.open(pj));M=json.load(gzip.open(gm));assert M['source_native_preflight_sha256']==sha(pj)and J['source_native_contact_gate'] and J['actual_combined_target_hits']==1040
lp=F/'physical_leaf_area_source_gate_cp100.json';npz=D/'visible_palace_physical_leaf_geometry_cp100.npz';assert sha(lp)=='9c314063970a15ed37b60a94833d4755b57dbcbbc92d02bea04a7ebaf87c7eb3' and sha(npz)=='0842d0cad8daacdadb5d40c33067299b7f997fd7c30e8af679aaaf9dc68dc0fd'
L=json.load(open(lp));assert L['CP99_exact_source_geometry_sha256']==sha(gm) and L['CP99_native_preflight_sha256']==sha(pj) and L['source_geometry_npz_sha256']==sha(npz)
LEAF=np.load(npz);LM={r['osm_id']:r for r in L['models']};assert sum(r['triangle_count']for r in LM.values())==638620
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
 new=bpy.data.meshes.new(name+' CP100 exact two crown clip');new.from_pydata([tuple(old.vertices[i].co)for i in keepv],[],[tuple(idx[i]for i in old.polygons[j].vertices)for j in keepf]);new.update()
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
 q=selected[oid];generic=q['mutual_municipal_source'] is None;prefix='CP100 source crown '+oid.split('/')[-1];bark='CP88 generic modeled broadleaf bark'if generic else 'CP80 generic gray brown Aesculus bark original inference'
 mat=bpy.data.materials[bark];v=[];f=[]
 for seg in m['branch_segments']:tube(v,f,seg['a'],seg['b'],seg['radius_a'],seg['radius_b'])
 ob=mesh_obj(prefix+' bark',v,f,mat,True);newnames[ob.name]=oid
 # Explicit physical leaves (5 vertices each, folded four triangles);
 # material geometry is untextured, no transparent BSDF or alpha channel.
 k0=oid.split('/')[-1];V=LEAF['leaf_xyz_'+k0];variants=LEAF['variant_'+k0];lo,hi=np.array(m['source_envelope_min_max_xyz_m']);assert len(V)==len(variants)==LM[oid]['leaf_count'] and np.all(V>=lo-.0001)and np.all(V<=hi+.0001)
 # Source-inspired RGB diffuse/transmitted analogy, not exact spectral calibration.
 # 0.24 translucent lobe with green RGB energy ~0.05 PAR proxy.
 # Rough dielectric diffuse reflection and transmitted light, no emitted
 # or transparent light. Deterministic four gentle physiologic color variants.
 actual_leaf_objects=[]
 for k in range(4):
  ix=np.flatnonzero(variants==k);leaves=V[ix];verts=leaves.reshape(-1,3);n=len(leaves)
  faces=np.array([[0,1,4],[1,2,4],[2,3,4],[3,0,4]],dtype=np.int32)[None,:,:]+5*np.arange(n,dtype=np.int32)[:,None,None]
  faces=faces.reshape(-1,3);assert len(faces)==4*n
  mname='CP100 original real-scale '+('generic broadleaf'if generic else'Aesculus leaflet')+' '+str(k)
  mat=bpy.data.materials.new(mname);mat.use_nodes=True;N=mat.node_tree.nodes;N.clear();T=mat.node_tree.links
  factor=(.90,.97,1.04,1.10)[k]
  base=np.array([.075,.205,.043]if generic else [.082,.218,.042])*factor
  trans=np.array([.055,.218,.033])*factor
  pr=N.new('ShaderNodeBsdfPrincipled');pr.inputs['Base Color'].default_value=(*base,1);pr.inputs['Metallic'].default_value=0.;pr.inputs['Roughness'].default_value=.65;pr.inputs['IOR'].default_value=1.43;pr.inputs['Alpha'].default_value=1.
  tr=N.new('ShaderNodeBsdfTranslucent');tr.inputs['Color'].default_value=(*trans,1);mix=N.new('ShaderNodeMixShader');mix.inputs[0].default_value=.24;out=N.new('ShaderNodeOutputMaterial')
  T.new(pr.outputs['BSDF'],mix.inputs[1]);T.new(tr.outputs['BSDF'],mix.inputs[2]);T.new(mix.outputs['Shader'],out.inputs['Surface']);mat.diffuse_color=(*base,1)
  assert not any(x.type in ('BSDF_TRANSPARENT','EMISSION','TEX_IMAGE')for x in N)
  ob=mesh_obj(prefix+' leaf'+str(k),verts.tolist(),faces.tolist(),mat);newnames[ob.name]=oid
  assert len(ob.data.vertices)==5*n and len(ob.data.polygons)==4*n
  # Area recomputed on native float32 geometry; exact modeled physical
  # leaf area, not card-alpha estimate or image-density fit.
  ar=sum(p.area for p in ob.data.polygons)
  actual_leaf_objects.append({'name':ob.name,'leaf_count':int(n),'triangle_count':4*int(n),'native_leaf_area_m2':ar,'material':mname,'diffuse_linear_RGB':base.tolist(),'translucent_linear_RGB':trans.tolist(),'translucent_mix':.24,'roughness':.65,'IOR':1.43})
 total_area=sum(q['native_leaf_area_m2']for q in actual_leaf_objects)
 assert abs(total_area-LM[oid]['actual_leaf_area_m2'])<.005
 actual_sizes.append({'osm_id':oid,'actual_bark_segments':len(m['branch_segments']),'actual_leaf_count':sum(q['leaf_count']for q in actual_leaf_objects),'actual_triangle_count':sum(q['triangle_count']for q in actual_leaf_objects),'native_leaf_area_m2':total_area,'native_representative_LAI':total_area/LM[oid]['inferred_source_training_convex_hull_footprint_m2'],'leaf_objects':actual_leaf_objects,'source_held_p90_occupied_cell_m':LM[oid]['held_nearest_occupied_cell_p90_m'],'source_held_within1p5m_fraction':LM[oid]['held_within1p5m_fraction']})
assert sum(r['actual_triangle_count']for r in actual_sizes)==638620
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
O={'camera':p,'source_physical_leaf_geometry_sha256':sha(npz),'source_physical_leaf_area_proof_sha256':sha(lp),'source_CP99_branch_geometry_sha256':sha(gm),'source_native_preflight_sha256':sha(pj),'source_CP97_exact_baseline_raw_sha256':E['H'][A.camera]['raw'],'actual_other_mesh_bindings':len(B0)-len(rm),'actual_removed_vertices':48,'actual_removed_components':4,'actual_new_meshes':len(newnames),'actual_branch_clearance_checks':branch_checks,'actual_tree_models':actual_sizes,'actual_CP97_outer_visibility':outer,'actual_prior_controls':[417,912,692,154,74,2,160,876,28,12,135,31,17],'actual_frozen_1857_ray_counts':[{'camera':k[0],'kind':k[1],'count':v}for k,v in sorted(counts.items())],'actual_ray_rows':rows,'limits':'Two source-qualified mapped centers, direct physical leaf mesh density representative LAI4 and4.5; not measured individual Paris LAI or exact botanical crown. Same-flight held occupied-cell proximity is not leaf surface error. Municipal Aesculus only 1333. Optical material approximate source-inspired RGB, no alpha, no emission or exact photometric claim. No overall lifelike claim.'}
with gzip.open(F/f'visible_palace_physical_leaf_{A.camera}_candidate_audit_cp100.json.gz','wt')as f:json.dump(O,f,separators=(',',':'))
print('PASS CP100 native physical leaf candidate',A.camera,'two trees',actual_sizes,'raycounts',counts,'outer',outer,flush=True)
if A.render:
 S.render.filepath=str(F/f'visible_palace_physical_leaf_{A.camera}_candidate_day_raw_cp100.png');bpy.ops.render.render(write_still=True)
