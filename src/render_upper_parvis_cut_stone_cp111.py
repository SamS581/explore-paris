"""CP111 exact naturally supported reverse-axis matched baseline/candidate.
Candidate swaps only original stone scan maps on exact qualified whole faces;
same actual geometry, same native provider2m UV, no tint/rescale, no claim
actual Paris granite. Baseline unchanged CP100 selected replay."""
import sys,pathlib,json,gzip,hashlib,argparse,collections,numpy as np
from mathutils import Vector,Euler
import bpy
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def blob(p):
 q=p.read_bytes();return hashlib.sha1(b'blob '+str(len(q)).encode()+b'\0'+q).hexdigest()
P=argparse.ArgumentParser();P.add_argument('--camera',choices=('fixed','translated'),required=True);P.add_argument('--variant',choices=('baseline','candidate'),required=True);P.add_argument('--render',action='store_true');A=P.parse_args(sys.argv[sys.argv.index('--')+1:]if '--'in sys.argv else [])
p0=F/'upper_parvis_cut_stone_native_preflight_cp111.json.gz';assert sha(p0)=='ba554c409c64ca63831366e9a15c69b918d5a563868ac8d23b01950ab7fcda4f';J=json.load(gzip.open(p0));assert J['predeclared_broad_native_scope_gate'] and J['exact_whole_face_scope_count']==67128
rp=R/'src/audit_upper_parvis_cut_stone_cp111.py';assert blob(rp)=='c4b34fc79c77982ed3d7afde1d1b8abbbce746db';s=rp.read_text();marker="with gzip.open(F/'upper_parvis_cut_stone_native_preflight_cp111.json.gz','wt')";assert s.count(marker)==1
E={'__file__':str(rp),'__name__':'__main__'};exec(compile(s[:s.index(marker)],str(rp),'exec'),E);assert json.dumps(E['O'],sort_keys=True,separators=(',',':'),allow_nan=False)==json.dumps(J,sort_keys=True,separators=(',',':'),allow_nan=False) # exact canonical replay, source diagnostic confirmed tuple/list only
V=E['E'];K=V['E'];C=K['G'];G=C['G'];H=C['H'];S=bpy.context.scene
def refresh():
 bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get()
 for en in (V,K,C,G,H):en['dg']=dg
 return dg
dg=refresh()
o=E['o'];m=o.data;old=E['old'];oldslot=E['slot'];scope=set(J['exact_whole_face_indices']);assert len(scope)==67128
B0=H['bindings']();before_hash=E['meshhash'](m);assert before_hash==J['actual_original_terrain_topology_sha256']
indices=np.empty(len(m.polygons),np.int32);m.polygons.foreach_get('material_index',indices);assert np.all(indices[list(scope)]==oldslot)
# Record original UVs and topology unchanged, including both named layers.
def uvhash(me):
 h=hashlib.sha256()
 for layer in me.uv_layers:
  h.update(layer.name.encode());a=np.empty(len(me.loops)*2,np.float32);layer.data.foreach_get('uv',a);h.update(a.tobytes())
 return h.hexdigest()
uv0=uvhash(m);oldslots=[x.name for x in m.materials]
def graph(mat):
 return {'nodes':[(n.name,n.bl_idname)for n in mat.node_tree.nodes],'links':[(l.from_node.name,l.from_socket.name,l.to_node.name,l.to_socket.name)for l in mat.node_tree.links],'images':[(n.name,n.image.name)for n in mat.node_tree.nodes if n.type=='TEX_IMAGE'],'uv':[(n.name,n.uv_map)for n in mat.node_tree.nodes if n.type in ('UVMAP','NORMAL_MAP')]}
orig=graph(old);M=F/'upper_parvis_granite_analogue_complete_cp111.json';assert sha(M)=='2933bc975bce5aeb7108eb092e9342fd64f1e1caf427a1417b9229fcdabafc2d';Q=json.load(open(M));assert Q['provider_dimensions_mm']==[2000,2000]and Q['all_three_exact_1k_maps_bytes']==2419076
assert all(sha(R/q['path'])==q['sha256']for q in Q['files_1k'])
target_name=None;newslot=None;mat=None;mat_records=[]
if A.variant=='candidate':
 # Exact same original shader and normal strength; only image roles and
 # UV physical repeat change. No tint/normal amplification or added nodes.
 mat=old.copy();mat.name='CP111 upper parvis native 2m stone analogue';target_name=mat.name
 mat['pbr_scale_m']=2.;mat['pbr_uv_name']='World UV 2m'
 N=mat.node_tree.nodes;assert len(N)==len(old.node_tree.nodes)
 files={q['role']:q for q in Q['files_1k']}
 for n in N:
  if n.type=='UVMAP':assert n.uv_map=='World UV';n.uv_map='World UV 2m'
  elif n.type=='NORMAL_MAP':assert n.uv_map=='World UV';n.uv_map='World UV 2m'
  elif n.type=='TEX_IMAGE':
   name=n.image.name.lower();role='normal' if 'normal' in name or 'nor_gl' in name else 'rough' if 'rough' in name else 'diff' if 'diff' in name else None
   assert role in files,(name,role);q=files[role]
   prev=n.image;im=bpy.data.images.load(str(R/q['path']),check_existing=False);assert list(im.size)==[1024,1024]
   im.colorspace_settings.name=prev.colorspace_settings.name;im.pack();assert hashlib.sha256(bytes(im.packed_file.data)).hexdigest()==q['sha256'];n.image=im
   mat_records.append({'role':role,'original_image':prev.name,'actual_new_image':im.name,'source_sha256':q['sha256'],'color_space':im.colorspace_settings.name})
 assert len(mat_records)==3 and len({q['role']for q in mat_records})==3
 assert graph(mat)['nodes']==orig['nodes']and graph(mat)['links']==orig['links']and graph(old)==orig
 # All prior geometry and vertex UV coordinates unchanged; exact existing
 # candidate2m UV used, no native map resize or appearance tuning.
 m.materials.append(mat);newslot=len(m.materials)-1
 ii=indices.copy();ii[list(scope)]=newslot;m.polygons.foreach_set('material_index',ii);m.update()
else:ii=indices.copy()
dg=refresh();actual=np.empty_like(indices);m.polygons.foreach_get('material_index',actual);assert np.array_equal(actual,ii)
assert E['meshhash'](m)==before_hash and uvhash(m)==uv0 and graph(old)==orig
B=H['bindings']();assert set(B)==set(B0)
for name,r in B0.items():
 if name==o.name and A.variant=='candidate':assert B[name][:3]==r[:3]and B[name][3][:-1]==r[3]and B[name][3][-1]==target_name
 else:assert B[name]==r
# Actual 4608 natural-view source rays and 3216 previous CP102 source/
# screen rays exact physical first-hit identity, permitted material only.
def cmp(a,b):
 assert bool(a)==bool(b),(a,b)
 if not a:return False
 assert {k:v for k,v in a.items()if k!='material'}=={k:v for k,v in b.items()if k!='material'},(a,b)
 hit=a['object']==o.name and a['face']in scope
 assert b['material']==(target_name if hit and A.variant=='candidate' else a['material']),(a,b)
 return hit
counts=collections.Counter()
for r in E['J']['rows']: # exact CP108 source rows, not CP111 preflight scope
 h=K['cast'](r['origin_m'],r['direction']);hit=cmp(r['actual'],h);counts[('natural',r['camera'],'scope'if hit else'outside')]+=1
assert counts['natural','fixed','scope']>=1190 and counts['natural','translated','scope']>=1206
for r in V['J']['actual_direct_probes']:
 h=K['cast'](r['origin_m'],r['direction'],8.);hit=cmp(r['actual_hit'],h);counts['prior_direct','scope'if hit else'outside']+=1
for r in V['J']['actual_screen_rows']:
 h=K['cast'](r['origin_m'],r['direction']);hit=cmp(r['actual'],h);counts['prior_screen',r['camera'],r['region'],'scope'if hit else'outside']+=1
G['prior']();assert G['body']()==(G['ground'],G['bc'])
for r in G['held']:
 x,y,z=r['source']['source_xyz_m'];assert G['same'](r['actual'],G['cast']((x,y,100),(0,0,-1),100))
p=next(c for c in E['J']['cameras']if c['name']==A.camera)
cam=S.camera;cam.location=Vector(p['position_m']);cam.rotation_euler=Euler(p['rotation']);cam.data.lens=p['lens_mm'];dg=refresh()
assert np.linalg.norm(np.asarray(cam.location)-p['position_m'])<.002 and np.linalg.norm(np.asarray(cam.rotation_euler)-p['rotation'])<1e-6
assert cam.data.lens==35 and S.render.resolution_x==640 and S.render.resolution_y==360 and S.cycles.samples==10 and abs(S.view_settings.exposure-p['exposure'])<1e-6
g=H['support'](*p['position_m'][:2]);assert g and abs(p['position_m'][2]-g[0]-1.65)<.002
for r in p['body_probes']:
 xy=np.array(p['position_m'][:2])+[r['dx'],r['dy']];a=H['support'](*xy);assert a and a[1]==r['ground'][1]and abs(a[0]-r['ground'][0])<.001
 assert K['cast']((*xy,max(g[0],a[0])+.04),(0,0,1),2.16)is None
baseline_raw=None
if A.variant=='candidate':
 b=F/f'upper_parvis_cut_stone_{A.camera}_baseline_audit_cp111.json';raw=F/f'upper_parvis_cut_stone_{A.camera}_baseline_day_raw_cp111.png';assert b.exists()and raw.exists()
 B=json.load(open(b));assert B['camera']==p and B['native_preflight_sha256']==sha(p0) and B['actual_terrain_topology_sha256']==before_hash and B['actual_all_uv_hash']==uv0
 baseline_raw=sha(raw)
O={'variant':A.variant,'camera':p,'native_preflight_sha256':sha(p0),'complete_CC0_asset_manifest_sha256':sha(M),'baseline_exact_raw_sha256':baseline_raw,'actual_terrain_topology_sha256':before_hash,'actual_all_uv_hash':uv0,'actual_mesh_and_all_uv_coordinates_unchanged':True,'actual_other_mesh_bindings_unchanged':len(B0)-1,'actual_source_whole_faces':len(scope),'actual_new_slot':newslot,'actual_original_graph_unchanged':True,'actual_scan_roles':mat_records,'actual_native_ray_replay':[{'key':list(k),'count':v}for k,v in sorted(counts.items())],'actual_prior_CP100_controls_preserved':True,'limits':'CP111 unaltered generic natural cut stone scan analogue, native2m repeat and .400m slabs, exact upper-parvis source scope. No claim actual granite, exact paving placement/reflectance, no tint or new geometry. Visual comparison mandatory.'}
(F/f'upper_parvis_cut_stone_{A.camera}_{A.variant}_audit_cp111.json').write_text(json.dumps(O,indent=2)+'\n')
print('PASS CP111 natural vista',A.camera,A.variant,'scope',len(scope),'rays',counts,flush=True)
if A.render:
 S.render.filepath=str(F/f'upper_parvis_cut_stone_{A.camera}_{A.variant}_day_raw_cp111.png');bpy.ops.render.render(write_still=True)
