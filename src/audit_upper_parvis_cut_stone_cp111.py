"""CP111 read-only current mapped upper Parvis old scan and exact native face scope.
Replays CP100/102/108 controls, no texture change or render. Native source
old graph/UV and candidate original2m coordinates must be verified."""
import sys,pathlib,json,gzip,hashlib,collections,numpy as np
import bpy
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def blob(p):
 q=p.read_bytes();return hashlib.sha1(b'blob '+str(len(q)).encode()+b'\0'+q).hexdigest()
p=F/'upper_parvis_natural_vista_identity_cp108.json.gz';assert sha(p)=='5151786b895b203b5826318aa39d620ac4a4e0862f64e07a100022a9f43fafb7';J=json.load(gzip.open(p))
q=F/'upper_parvis_granite_native_scale_cp111.json';assert sha(q)=='3ee3fb77dc9237e396de7748144be62c2ac0428e340f93b76f6991fed1b41075'
assert json.load(open(q))['native_scale_and_fine_joint_gate']
rp=R/'src/audit_upper_parvis_natural_vista_cp108.py';assert blob(rp)=='6c44dd815c1bf618af3df649edde567bf174b064';s=rp.read_text();marker="with gzip.open(F/'upper_parvis_natural_vista_identity_cp108.json.gz','wt')";assert s.count(marker)==1
E={'__file__':str(rp),'__name__':'__main__'};exec(compile(s[:s.index(marker)],str(rp),'exec'),E);assert E['O']==J
m0=D/'terrace_osm_odbl.json';assert blob(m0)=='5c996531a0620958976ed17a94554ccbef624d0c';P=np.array(next(r['points_m']for r in json.load(open(m0))['paving_areas']if r['source']=='way/79749382'))
o=bpy.data.objects['IGN terrain, 25 m grid, ground datum at tower'];m=o.data
old=bpy.data.materials['Stone paving approximation'];assert old.use_nodes and m.users==1
slot=[i for i,x in enumerate(m.materials)if x==old];assert len(slot)==1;slot=slot[0]
N=old.node_tree.nodes;L=old.node_tree.links;ps=[n for n in N if n.type=='BSDF_PRINCIPLED'];assert len(ps)==1;pr=ps[0]
nodes=[{'name':n.name,'type':n.bl_idname,**({'uv_map':n.uv_map}if n.type=='UVMAP'else{})}for n in N]
links=[(l.from_node.name,l.from_socket.name,l.to_node.name,l.to_socket.name)for l in L]
imgs=[]
for n in N:
 if n.type!='TEX_IMAGE':continue
 im=n.image;assert im and im.packed_file
 b=bytes(im.packed_file.data);imgs.append({'node':n.name,'image':im.name,'packed_sha256':hashlib.sha256(b).hexdigest(),'packed_bytes':len(b),'color_space':im.colorspace_settings.name,'size':list(im.size),'vector_from':[(l.from_node.name,l.from_socket.name)for l in n.inputs['Vector'].links]})
assert len(imgs)==3 and all('pavement_01' in x['image'] for x in imgs)
assert abs(float(old.get('pbr_scale_m',0))-1.5)<1e-8 and old.get('pbr_uv_name')=='World UV'
assert all(x in m.uv_layers for x in ('World UV','World UV 2m'))
# Scope only actual terrain front-facing original paving polygons whose
# *whole face* and edge samples interior to exact mapped upper polygon by
# .05m. No material bleed across lower terrace or arbitrary mask correction.
co=np.empty(len(m.vertices)*3,np.float32);m.vertices.foreach_get('co',co);co=co.reshape(-1,3);Mw=np.array(o.matrix_world);world=co@Mw[:3,:3].T+Mw[:3,3]
ls=np.empty(len(m.polygons),np.int32);lt=np.empty_like(ls);ix=np.empty_like(ls);m.polygons.foreach_get('loop_start',ls);m.polygons.foreach_get('loop_total',lt);m.polygons.foreach_get('material_index',ix)
n=np.empty(len(m.polygons)*3,np.float32);m.polygons.foreach_get('normal',n);n=n.reshape(-1,3)
lv=np.empty(len(m.loops),np.int32);m.loops.foreach_get('vertex_index',lv)
UV={}
for k in ('World UV','World UV 2m'):
 a=np.empty(len(m.loops)*2,np.float32);m.uv_layers[k].data.foreach_get('uv',a);UV[k]=a.reshape(-1,2)
def interior(X):
 b=np.zeros(len(X),bool);d=np.full(len(X),np.inf)
 for a,z in zip(P,np.roll(P,-1,axis=0)):
  e=z-a;den=e@e
  if den<1e-12:continue
  if e[1]!=0:b^=((a[1]>X[:,1])!=(z[1]>X[:,1]))&(X[:,0]<a[0]+(X[:,1]-a[1])*e[0]/e[1])
  f=np.clip((X-a)@e/den,0,1);d=np.minimum(d,np.linalg.norm(X-a-f[:,None]*e,axis=1))
 return b&(d>=.05)
cand=np.flatnonzero((ix==slot)&(n[:,2]>=.80));assert len(cand)>1000
# Vectorized exact native triangle loop eligibility. Polygons not triangles
# conservatively excluded rather than assume topology.
cand=cand[lt[cand]==3];loops=ls[cand,None]+np.arange(3)[None,:];xyz=world[lv[loops],:2]
lo=P.min(0);hi=P.max(0);area=np.all((xyz>=lo)&(xyz<=hi),axis=(1,2));cand=cand[area];loops=loops[area];xyz=xyz[area]
p=np.concatenate([xyz,(xyz+np.roll(xyz,-1,axis=1))/2,xyz.mean(1)[:,None,:]],axis=1)
valid=interior(p.reshape(-1,2)).reshape(len(p),7).all(1);cand=cand[valid];loops=loops[valid];xyz=xyz[valid]
assert len(cand)>1000
# UV exact physical scale on the whole source-qualified faces. Old and
# already-existing candidate2m UV arrays must correspond to world XY.
errors={}
for k,scale in [('World UV',1.5),('World UV 2m',2.)]:
 a=UV[k][loops];e=np.linalg.norm(a-xyz/scale,axis=2);errors[k]={'repeat_m':scale,'max_abs_uv_residual':float(e.max()),'p90_abs_uv_residual':float(np.quantile(e,.9))}
 assert e.max()<.001,(k,e.max())
scope=set(map(int,cand));by={}
for name in ('fixed','translated'):
 rows=[r for r in J['rows']if r['camera']==name and r['mapped_upper_stone']]
 count=sum(r['actual']['face']in scope for r in rows)
 by[name]={'original_actual_mapped_upper_stone_hits':len(rows),'eligible_exact_whole_face_hits':count}
assert by['fixed']['original_actual_mapped_upper_stone_hits']==1213 and by['translated']['original_actual_mapped_upper_stone_hits']==1207
gate=all(v['eligible_exact_whole_face_hits']>=1000 for v in by.values())
def meshhash(me):
 h=hashlib.sha256()
 for data,attr,n0,dtype in [(me.vertices,'co',3,np.float32),(me.loops,'vertex_index',1,np.int32),(me.polygons,'loop_start',1,np.int32),(me.polygons,'loop_total',1,np.int32),(me.edges,'vertices',2,np.int32)]:
  a=np.empty(len(data)*n0,dtype);data.foreach_get(attr,a);h.update(a.tobytes())
 return h.hexdigest()
O={'source_CP108_actual_sha256':sha(F/'upper_parvis_natural_vista_identity_cp108.json.gz'),'source_CP111_native_scale_sha256':sha(q),'actual_original_terrain_topology_sha256':meshhash(m),'actual_terrain_mesh':m.name,'actual_original_paving_slot':slot,'actual_original_paving_nodes':nodes,'actual_original_paving_links':links,'actual_original_packed_scan_maps':imgs,'actual_original_1_5m_and_candidate_existing_2m_uv':errors,'exact_whole_face_scope_count':len(scope),'exact_whole_face_indices':sorted(scope),'actual_natural_view_source_scope':by,'predeclared_broad_native_scope_gate':bool(gate),'limits':'Actual original current stone material already genuine scan, old1.5m rough-hewn paving analogue. This read-only audit finds exact native2m UV and whole upper Parvis faces without geometry mutation. Candidate new granite analog could render darker than documentary; no measured mineral or reflectance, no tint/rescale, no actual visual proof yet.'}
with gzip.open(F/'upper_parvis_cut_stone_native_preflight_cp111.json.gz','wt')as f:json.dump(O,f,separators=(',',':'))
print('CP111 original native graph/UV exact',errors,'scope faces',len(scope),'view scope',by,'gate',gate,flush=True)
