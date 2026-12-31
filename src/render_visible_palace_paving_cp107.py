"""CP107 approximate nominal-map geometric stone bands, material-only.
No CP105/106 registration success claimed. No geometry change or source
pixels. Original stone graph copied; only terrain source-square AABB face
candidates receive a shader whose multiplier is exactly 1 outside bands.
Exact CP100 scene and CP102 3216 rays replay, native ground contact gate."""
import sys,pathlib,json,gzip,hashlib,argparse,collections,numpy as np,math
from mathutils import Vector,Euler
import bpy
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
P=argparse.ArgumentParser();P.add_argument('--camera',choices=('fixed','translated'),required=True);P.add_argument('--render',action='store_true');A=P.parse_args(sys.argv[sys.argv.index('--')+1:]if '--'in sys.argv else [])
src=F/'visible_palace_paving_nominal_source_cp107.json';audit=F/'west_pavilion_native_identity_cp102.json.gz'
assert sha(src)=='fd0418cf491d07fa2aa6710c6c71f8c4f31578b3adab14ac7629116537080398' and sha(audit)=='a4086ac6e780db7dc442d01157cc05207d6e33491f0bd71ff4c040b8a44a4c06'
Q=json.load(open(src));J=json.load(gzip.open(audit));assert Q['predeclared_nominal_pattern_source_gate'] and all(q['nominal_cross_epoch_gate']for q in Q['source_independent_nominal_motif_fits'])
rp=R/'src/audit_west_pavilion_native_identity_cp102.py';z=rp.read_bytes();assert hashlib.sha1(b'blob '+str(len(z)).encode()+b'\0'+z).hexdigest()=='9a19a2907d6e9bea71760a50751276f6a3e83c6b'
s=z.decode();marker="with gzip.open(F/'west_pavilion_native_identity_cp102.json.gz','wt')";assert s.count(marker)==1
E={'__file__':str(rp),'__name__':'__main__'};exec(compile(s[:s.index(marker)],str(rp),'exec'),E);assert E['O']==J
C=E['G'];G=C['G'];H=C['H'];S=bpy.context.scene
def refresh():
 bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get()
 for env in (E,C,G,H):env['dg']=dg
 return dg
dg=refresh()
obj=bpy.data.objects['IGN terrain, 25 m grid, ground datum at tower'];m=obj.data;assert m.users==1
old=bpy.data.materials['Stone paving approximation'];assert old.use_nodes and old in m.materials[:]
oldslots=[i for i,x in enumerate(m.materials)if x==old];assert len(oldslots)==1
slot=oldslots[0];B0=H['bindings']()
# Source centers and band radii are mean of the two *independent* nominal
# epoch fits, no ground registration transform. Only negative-contrast
# bands with bounded outer edge; fourth central zone not qualified.
motifs=[]
for q in Q['source_independent_nominal_motif_fits']:
 a,b=q['epochs'].values();c=(np.array(a['center_world_m'])+b['center_world_m'])/2;rr=(np.array(a['strongest_edge_radii_px'])+b['strongest_edge_radii_px'])*.1
 th=math.radians(-(a['angle_deg_image']+b['angle_deg_image'])/2);rot=np.array([[math.cos(th),-math.sin(th)],[math.sin(th),math.cos(th)]])
 assert len(rr) in (4,5)
 bands=[(0.,rr[0],.78),(rr[1],rr[2],.78),(rr[3],rr[4],.72)] if len(rr)==5 else [(rr[0],rr[1],.78),(rr[2],rr[3],.72)]
 corners=(np.array([[-1,-1],[-1,1],[1,1],[1,-1]])*rr[-1])@rot.T+c
 motifs.append((c,th,rot,bands,corners))
assert len(motifs)==4
# All actual square midlines must hit exact front-facing stone paving terrain.
# This is physical contact/visibility, not new source survey. Other objects
# or missing support reject before mutation, no through-surface probing.
probes=[]
for i,(c,th,rot,bands,corners)in enumerate(motifs):
 for lo,hi,fac in bands:
  radius=(lo+hi)/2
  for side in range(4):
   for t in (-.6,0.,.6):
    q=np.array([radius,t*radius]);q=np.roll(q,side%2);q*=(-1 if side>=2 else 1)
    xy=q@rot.T+c;hit=E['cast']((*xy,100),(0,0,-1),100)
    assert hit and hit['object']==obj.name and hit['material']==old.name and hit['normal'][2]>.75,(i,xy,hit)
    probes.append({'motif':i,'xy_m':xy.tolist(),'band':[float(lo),float(hi)],'before':hit})
# Conservative vectorized candidate faces. Geometry positions exact and
# unchanged. Only actual old stone faces whose XY AABB overlaps one
# source square AABB may be switched; shader returns factor1 beyond
# the exact rotated source squares, including residual outside AABBs.
def meshhash(me):
 h=hashlib.sha256()
 for data,attr,n,dtype in [(me.vertices,'co',3,np.float32),(me.loops,'vertex_index',1,np.int32),(me.polygons,'loop_start',1,np.int32),(me.polygons,'loop_total',1,np.int32),(me.edges,'vertices',2,np.int32)]:
  a=np.empty(len(data)*n,dtype);data.foreach_get(attr,a);h.update(a.tobytes())
 return h.hexdigest()
before_hash=meshhash(m);original_slots=[x.name for x in m.materials];indices=np.empty(len(m.polygons),np.int32);m.polygons.foreach_get('material_index',indices)
co=np.empty(len(m.vertices)*3,np.float32);m.vertices.foreach_get('co',co);co=co.reshape(-1,3)
Mw=np.array(obj.matrix_world);world=co@Mw[:3,:3].T+Mw[:3,3]
ls=np.empty(len(m.polygons),np.int32);lt=np.empty_like(ls);m.polygons.foreach_get('loop_start',ls);m.polygons.foreach_get('loop_total',lt)
lv=np.empty(len(m.loops),np.int32);m.loops.foreach_get('vertex_index',lv)
cand=np.flatnonzero(indices==slot);assert len(cand)>1000
# Bounding prefilter only, shape mask exact in shader.
selected=set()
for _,_,_,_,corners in motifs:
 lo=corners.min(0)-.03;hi=corners.max(0)+.03
 for i in cand:
  xy=world[lv[ls[i]:ls[i]+lt[i]],:2]
  if np.all(xy.max(0)>=lo) and np.all(xy.min(0)<=hi):selected.add(int(i))
assert selected and len(selected)<len(cand)/3
assert all(p['before']['face']in selected for p in probes)
def factor(xy):
 out=1.
 for c,th,rot,bands,_ in motifs:
  r=float(np.max(abs((np.asarray(xy)-c)@rot)))
  for lo,hi,f in bands:
   if lo<=r<hi:out=min(out,f)
 return out
# Actual independently frozen screen source motif sample counts.
precounts=collections.Counter()
for r in J['actual_screen_rows']:
 h=r['actual']
 if h and h['object']==obj.name and h['material']==old.name and factor(h['xyz_m'][:2])<1:
  assert h['face']in selected
  precounts[(r['camera'],r['region'])]+=1
assert precounts['fixed','ground']>0 and precounts['translated','ground']>0
def matgraph(mat):return {'nodes':[(n.name,n.bl_idname)for n in mat.node_tree.nodes],'links':[(l.from_node.name,l.from_socket.name,l.to_node.name,l.to_socket.name)for l in mat.node_tree.links]}
oldgraph=matgraph(old);mat=old.copy();mat.name='CP107 approximate upper parvis stone bands';N=mat.node_tree.nodes;L=mat.node_tree.links
pr=[n for n in N if n.type=='BSDF_PRINCIPLED'];assert len(pr)==1;pr=pr[0]
base=pr.inputs['Base Color'];bsrc=base.links[0].from_socket if base.is_linked else None;bdefault=tuple(base.default_value)
normal=pr.inputs['Normal'];nsrc=normal.links[0].from_socket if normal.is_linked else None
rough=pr.inputs['Roughness'];rsrc=rough.links[0].from_socket if rough.is_linked else None;rdefault=rough.default_value
def op(nm,typ,a,b=None):
 n=N.new('ShaderNodeMath');n.name='CP107 '+nm;n.operation=typ
 for i,v in enumerate((a,b)):
  if v is None:continue
  if isinstance(v,(float,int,np.floating)):n.inputs[i].default_value=float(v)
  else:L.new(v,n.inputs[i])
 return n.outputs[0]
geo=N.new('ShaderNodeNewGeometry');sep=N.new('ShaderNodeSeparateXYZ');L.new(geo.outputs['Position'],sep.inputs[0]);x,y=sep.outputs['X'],sep.outputs['Y'];result=1.
for i,(c,th,rot,bands,corners)in enumerate(motifs):
 dx=op(f'{i} x offset','SUBTRACT',x,c[0]);dy=op(f'{i} y offset','SUBTRACT',y,c[1])
 xx=op(f'{i} x prime','ADD',op('x cos','MULTIPLY',dx,rot[0,0]),op('y sin','MULTIPLY',dy,rot[1,0]))
 yy=op(f'{i} y prime','ADD',op('x -sin','MULTIPLY',dx,rot[0,1]),op('y cos','MULTIPLY',dy,rot[1,1]))
 radius=op(f'{i} square half side','MAXIMUM',op('abs x','ABSOLUTE',xx),op('abs y','ABSOLUTE',yy))
 for j,(lo,hi,fac)in enumerate(bands):
  # Exactly neutral outside bands, no displacement or source pixels.
  outer=op(f'{i}/{j} outer','LESS_THAN',radius,hi)
  mask=outer if lo==0 else op(f'{i}/{j} bounded annulus','MULTIPLY',outer,op('inner','GREATER_THAN',radius,lo))
  v=op('relative dark mineral','SUBTRACT',1.,op('contrast only','MULTIPLY',mask,1.-fac))
  result=op('union mineral bands','MINIMUM',result,v)
mix=N.new('ShaderNodeMixRGB');mix.name='CP107 preserve original stone multiplied';mix.blend_type='MULTIPLY';mix.inputs[0].default_value=1.
if bsrc:L.new(bsrc,mix.inputs[1])
else:mix.inputs[1].default_value=bdefault
L.new(result,mix.inputs[2]);L.new(mix.outputs['Color'],base)
assert matgraph(old)==oldgraph and base.links[0].from_node==mix
assert (normal.links[0].from_socket==nsrc if nsrc else not normal.is_linked)
assert (rough.links[0].from_socket==rsrc if rsrc else not rough.is_linked) and rough.default_value==rdefault
m.materials.append(mat);newslot=len(m.materials)-1
nextindices=indices.copy();nextindices[list(selected)]=newslot;m.polygons.foreach_set('material_index',nextindices);m.update();dg=refresh()
assert meshhash(m)==before_hash and matgraph(old)==oldgraph
actual=np.empty_like(indices);m.polygons.foreach_get('material_index',actual);assert np.array_equal(actual,nextindices)
assert [q.name for q in m.materials][:len(original_slots)]==original_slots
B=H['bindings']();assert set(B)==set(B0)
for n,r in B0.items():
 if n==obj.name:assert B[n][:3]==r[:3]and B[n][3][:len(r[3])]==r[3]and len(B[n][3])==len(r[3])+1
 else:assert B[n]==r
def compare(oldhit,h):
 assert bool(oldhit)==bool(h),(oldhit,h)
 if not oldhit:return False
 assert {k:v for k,v in oldhit.items()if k!='material'}=={k:v for k,v in h.items()if k!='material'},(oldhit,h)
 tgt=oldhit['object']==obj.name and oldhit['face']in selected
 assert h['material']==(mat.name if tgt else oldhit['material'])
 return tgt
counts=collections.Counter()
for r in J['actual_direct_probes']:
 h=E['cast'](r['origin_m'],r['direction'],8.);tgt=compare(r['actual_hit'],h);counts[('direct','bound'if tgt else'unchanged')]+=1
for r in J['actual_screen_rows']:
 h=E['cast'](r['origin_m'],r['direction']);tgt=compare(r['actual'],h);counts[(r['camera'],r['region'],'bound'if tgt else'unchanged')]+=1
for r in probes:
 h=E['cast']((*r['xy_m'],100),(0,0,-1),100);assert compare(r['before'],h)
# Higher-level prior helpers may compare exact material names on source
# probes; source motif binding applies only to exact upper stone faces.
# Keep physical gate and compare all unaffected names via the CP102 replay.
G['prior']();assert G['body']()==(G['ground'],G['bc'])
for r in G['held']:
 x,y,z=r['source']['source_xyz_m'];assert G['same'](r['actual'],G['cast']((x,y,100),(0,0,-1),100))
p=E['A'if A.camera=='fixed'else 'B']['camera'];cam=S.camera;cam.location=Vector(p['position_m']);cam.rotation_euler=Euler(p['rotation']);cam.data.lens=p['lens_mm'];dg=refresh()
assert np.linalg.norm(np.array(cam.location)-p['position_m'])<.001 and np.linalg.norm(np.array(cam.rotation_euler)-p['rotation'])<1e-6 and cam.data.lens==35 and abs(S.view_settings.exposure-p['exposure'])<1e-6 and S.cycles.samples==p['samples']==10
g=H['support'](*p['position_m'][:2]);assert g and abs(p['position_m'][2]-g[0]-1.65)<.002
for r in p['body_probes']:
 xy=np.array(p['position_m'][:2])+[r['dx'],r['dy']];a=H['support'](*xy);assert a and a[1]==r['ground'][1]and abs(a[0]-r['ground'][0])<.001
 assert E['cast']((*xy,max(g[0],a[0])+.04),(0,0,1),2.16)is None
raw=F/f'visible_palace_physical_leaf_{A.camera}_candidate_day_raw_cp100.png';raw_sha={'fixed':'e59fbaf10f48be5cdd48708b5dc6efb0e7456f36db5b0cec364341aa054db259','translated':'e491ec50a9547e62e14112e23ae10d85edf8212ac6fe72907f4914ed520b6cf7'}[A.camera];assert sha(raw)==raw_sha
O={'camera':p,'source_CP107_sha256':sha(src),'source_CP102_native_sha256':sha(audit),'source_CP100_exact_baseline_raw_sha256':raw_sha,'CP105_CP106_registration_rejected_nominal_map_only':True,'actual_terrain_topology_sha256':before_hash,'actual_mesh_topology_unchanged':True,'actual_original_material_graph_preserved':True,'actual_other_mesh_bindings_unchanged':len(B0)-1,'actual_candidate_face_indices':sorted(selected),'actual_bounded_stone_face_count':len(selected),'actual_original_material_indices_preserved_outside_scope':len(m.polygons)-len(selected),'actual_ground_band_contact_probes':probes,'actual_native_replayed_counts':[{'key':list(k),'count':v}for k,v in sorted(counts.items())],'actual_individual_band_sample_counts':[{'key':list(k),'count':v}for k,v in sorted(precounts.items())],'approximate_motif_parameters':[{'center_world_m':c.tolist(),'angle_deg_world':math.degrees(th),'band_half_side_m_and_relative_color_factor':[[float(a),float(b),float(f)]for a,b,f in bands],'outer_corners_world_m':corners.tolist()}for c,th,rot,bands,corners in motifs],'actual_prior_CP100_controls_preserved':True,'limits':'Approximate nominal map placement only, not surveyed motif positions or precise mineral reflectance. Source geometric patterns independently observed; generic original stone material multiplied with conservative relative contrast. No source pixel texture, no displacement, no other material changes. Small actual extent hit count, not scene-wide quality claim.'}
(F/f'visible_palace_paving_{A.camera}_candidate_audit_cp107.json').write_text(json.dumps(O,indent=2)+'\n')
print('PASS CP107 approximate paving',A.camera,'native source contact',len(probes),'candidate faces',len(selected),'actual dark band hits',precounts,'all prior controls exact',flush=True)
if A.render:
 S.render.filepath=str(F/f'visible_palace_paving_{A.camera}_candidate_day_raw_cp107.png');bpy.ops.render.render(write_still=True)
