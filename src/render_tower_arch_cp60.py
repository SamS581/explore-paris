"""CP60 historical elevation-proportioned decorative arch, original exact
beam removal and source-bounded inner pedestal support. No structural CAD.
"""
import sys,pathlib,json,runpy,math,argparse,hashlib,struct,gzip
import numpy as np
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof';D=R/'data'
P=argparse.ArgumentParser();P.add_argument('--render',action='store_true');P.add_argument('--camera',choices=('trocadero_actual','trocadero_translate2m_cp59'),default='trocadero_actual');A=P.parse_args(sys.argv[sys.argv.index('--')+1:]if '--'in sys.argv else [])
sys.argv=[sys.argv[0],'--','--camera',A.camera];runpy.run_path(str(R/'src/render_tower_observation_bands_cp59.py'))
import bpy
from mathutils import Vector
from mathutils.kdtree import KDTree
S=bpy.context.scene;Q=json.load(open(D/'tower_arch_source_fit_cp60.json'));prior=json.load(open(F/f'scene_audit_{A.camera}_candidate_cp59.json'));dg=bpy.context.evaluated_depsgraph_get();SQ=math.sqrt(.5)
def t(x,y,z,k=0):
 a=k*math.pi/2;xx=x*math.cos(a)-y*math.sin(a);yy=x*math.sin(a)+y*math.cos(a)
 return Vector((SQ*(xx-yy),SQ*(xx+yy),z))
def beam_vertices(a,b,r,s=4):
 a=Vector(a);b=Vector(b);d=b-a
 if d.length<.001:return [],[]
 d.normalize();u=d.cross(Vector((0,0,1)))
 if u.length<.01:u=d.cross(Vector((0,1,0)))
 u.normalize();v=d.cross(u).normalized()
 vs=[p+(u*math.cos(i*2*math.pi/s)+v*math.sin(i*2*math.pi/s))*r for p in(a,b)for i in range(s)];fs=[tuple(range(s-1,-1,-1)),tuple(range(s,2*s))]+[(i,(i+1)%s,(i+1)%s+s,i+s)for i in range(s)]
 return vs,fs
def digest(o):
 h=hashlib.sha256();m=o.data
 for v in m.vertices:h.update(struct.pack('<3f',*v.co))
 for p in m.polygons:h.update(struct.pack('<I',len(p.vertices)));h.update(struct.pack('<'+'I'*len(p.vertices),*p.vertices));h.update(struct.pack('<I?',p.material_index,p.use_smooth))
 h.update(struct.pack('<16f',*(v for row in o.matrix_world for v in row)));return h.hexdigest()
old=[o for o in S.objects if o.type=='MESH'];H={o.name:digest(o)for o in old};M={o.name:tuple(x.name for x in o.data.materials)for o in old}
# Main original mapped route: only samples within 150m of tower, 2m
# along each source segment. Compare before/after actual first hits exactly.
gp=D/'osm_extract_odbl.json';G=json.load(open(gp))if gp.exists()else json.load(gzip.open(str(gp)+'.gz','rt'));route=[]
for a,b in zip(G['route']['points_m'],G['route']['points_m'][1:]):
 a=np.array(a);b=np.array(b);L=np.linalg.norm(b-a)
 for j in range(max(1,math.ceil(L/2))):
  q=a+(b-a)*j/max(1,math.ceil(L/2))
  if np.linalg.norm(q)<150:route.append(q.tolist())
route.append(G['route']['points_m'][-1]);assert len(route)>20
def route_checks():
 dg=bpy.context.evaluated_depsgraph_get();O=[]
 for x,y in route:
  h,p,n,i,o,M=S.ray_cast(dg,Vector((x,y,20)),Vector((0,0,-1)),distance=40)
  O.append({'xy_m':[x,y],'hit':bool(h),'z_m':float(p.z)if h else None,'object':o.original.name if h else None})
 return O
before=route_checks()
# Exact reproduction of CP42 decorative arch only; old leg/upper lattice
# untouched. Locate contiguous 8-vertex beam components within actual mesh.
expected={'iron':[],'iron_dark':[]}
def prev_beam(key,a,b,r,k):expected[key].append(beam_vertices(t(*a,k),t(*b,k),r))
for k in range(4):
 prev=None
 for j in range(31):
  q=-1+2*j/30;x=42*q;z=7+35*math.sqrt(max(0,1-q*q));y=45-9*(z/42);p0=(x,y,z);p2=(x*.97,y,z+3.1)
  if prev:prev_beam('iron',prev,p0,.93,k);prev_beam('iron',prev2,p2,.78,k);prev_beam('iron_dark',prev,p2,.35,k)
  prev_beam('iron',p0,p2,.3,k)
  if j%3==0:prev_beam('iron_dark',p2,(x*.94,y,min(57,z+6.8)),.40,k)
  prev=p0;prev2=p2
assert [len(expected[k])for k in ('iron','iron_dark')]==[364,164]
removed={}
for key,arr in expected.items():
 o=bpy.data.objects[key];m=o.data;assert not m.uv_layers;V=[v.co.copy()for v in m.vertices];kd=KDTree(len(V))
 for i,v in enumerate(V):kd.insert(v,i)
 kd.balance();face_by_verts={tuple(sorted(p.vertices)):p.index for p in m.polygons};kill=set();starts=set()
 for vs,fs in arr:
  matches=[]
  for _,i,d in kd.find_range(vs[0],.002):
   if i+len(vs)<=len(V)and all((V[i+j]-v).length<.002 for j,v in enumerate(vs)):
    idx=[face_by_verts.get(tuple(sorted(i+j for j in f)))for f in fs]
    if None not in idx and len(idx)==6 and all(j not in kill for j in idx):matches.append((i,idx))
  assert len(matches)==1,(key,len(matches),len(kill),list(vs[0]))
  i,idx=matches[0];starts.add(i);kill.update(idx)
 assert len(kill)==len(arr)*6
 faces=[tuple(p.vertices)for p in m.polygons if p.index not in kill];keep=[p.index for p in m.polygons if p.index not in kill]
 mm=bpy.data.meshes.new(m.name+' CP60 exact decorative arch removal');mm.from_pydata([tuple(v)for v in V],[],faces);mm.update()
 for mat in m.materials:mm.materials.append(mat)
 for p,i in zip(mm.polygons,keep):p.material_index=m.polygons[i].material_index;p.use_smooth=m.polygons[i].use_smooth
 assert all(tuple(v.co)==tuple(V[i])for i,v in enumerate(mm.vertices))and all(tuple(p.vertices)==tuple(m.polygons[i].vertices)for p,i in zip(mm.polygons,keep));o.data=mm
 removed[key]={'exact_beam_components':len(starts),'exact_removed_faces':len(kill),'other_faces_preserved':len(faces)}
class Batch:
 def __init__(self,n,mat):self.n=n;self.mat=mat;self.v=[];self.f=[]
 def add(self,vs,fs):
  a=len(self.v);self.v += [tuple(v)for v in vs];self.f += [tuple(i+a for i in f)for f in fs]
 def beam(self,a,b,r,s=4):self.add(*beam_vertices(a,b,r,s))
 def box(self,x0,x1,y0,y1,z0,z1,k):
  vs=[t(x,y,z,k)for z in(z0,z1)for y in(y0,y1)for x in(x0,x1)];self.add(vs,[(0,2,3,1),(4,5,7,6),(0,1,5,4),(2,6,7,3),(0,4,6,2),(1,3,7,5)])
 def build(self):
  mm=bpy.data.meshes.new(self.n);mm.from_pydata(self.v,[],self.f);mm.update();o=bpy.data.objects.new(self.n,mm);bpy.context.collection.objects.link(o);mm.materials.append(bpy.data.materials[self.mat])
  if self.n=='cp60_pedestal_inner_support':
   uv=mm.uv_layers.new(name='World UV')
   for p in mm.polygons:
    ax=max(range(3),key=lambda i:abs(p.normal[i]));j,k=((1,2),(0,2),(0,1))[ax]
    for li in p.loop_indices:
     v=mm.vertices[mm.loops[li].vertex_index].co;uv.data[li].uv=(v[j]/3,v[k]/3)
  return o
rx=Q['fit_inner_halfspan_m'];hh=Q['fit_inner_apex_z_m'];width=Q['candidate_visible_arch_band_radial_width_m_from_apex'];assert (rx,hh,width)==(38.1,39.,3.5)
# Source inner pedestal footprint extension, only the two disjoint inward
# rectangles adjoining old 16.6m square. Existing outer62.8m footprint
# and top .155m / bottom -1.195m stay unchanged.
foot=Batch('cp60_pedestal_inner_support','Warm limestone approximation');lo=rx-.15;oldlo=46.2;hi=62.8;top=.155;bottom=-1.195
for k in range(4):
 foot.box(lo,oldlo,lo,hi,bottom,top,k);foot.box(oldlo,hi,lo,oldlo,bottom,top,k)
footob=foot.build()
edge=Batch('cp60_arch_source_chords','Painted wrought iron, dark historic visual analogue');web=Batch('cp60_arch_radial_open_web','Shadowed painted iron lattice');sp=Batch('cp60_first_floor_open_spandrel','Painted wrought iron, dark historic visual analogue')
# Decorative arch lower/outer chord centres offset outward by visual member
# radius, independent source sampled inside aperture. Preserve existing
# inferred depth curve, not claimed surveyed depth.
def pt(a,k,offset):
 x=(rx+offset)*math.sin(a);z=top+(hh+offset)*math.cos(a);y=45-9*(z/42)
 return t(x,y,z,k)
def near(x,z,k):return t(x,45-9*(z/42),z,k)
support=[]
for k in range(4):
 N=40;angs=np.linspace(-math.pi/2,math.pi/2,N+1);inner=[pt(a,k,.48)for a in angs];outer=[pt(a,k,width-.42)for a in angs]
 for j in range(N):
  edge.beam(inner[j],inner[j+1],.48,6);edge.beam(outer[j],outer[j+1],.42,6)
 for j in range(0,N+1,2):
  web.beam(inner[j],outer[j],.20,4)
  if j+2<=N:web.beam(inner[j],outer[j+2],.17,4)
 # Source original drawing has bounded horizontal open X braced rectangle
 # over crown under first floor; don't fill spandrel as a solid surface.
 # Top beam at prior fascia bottom z51.4 and bottom z44.65; measured source extent +/-24m.
 X=np.linspace(-24,24,13);z0=44.65;z1=51.4
 for j,x in enumerate(X):
  sp.beam(near(x,z0,k),near(x,z1,k),.23)
  if j+1<len(X):
   p=X[j+1]
   for a,b in [(near(x,z0,k),near(p,z0,k)),(near(x,z1,k),near(p,z1,k)),(near(x,z0,k),near(p,z1,k)),(near(x,z1,k),near(p,z0,k))]:sp.beam(a,b,.25 if abs(a.z-b.z)<.1 else .18)
 # Vertical/canted open struts from source outer curve to lower lattice.
 for x in np.linspace(-24,24,13):
  a=math.asin(x/(rx+width-.42));a0=pt(a,k,width-.42);b=near(x,z0,k)
  if (b-a0).length>.25:web.beam(a0,b,.18)
 for p in (inner[0],inner[-1],outer[0],outer[-1]):support.append(tuple(p))
new=[footob,edge.build(),web.build(),sp.build()];bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get()
# Actual new pedestal top and adjoining old supports exactly. Terrain must
# intersect or touch bottom within .5m to prevent floating foot.
contacts=[];terrain=bpy.data.objects['IGN terrain, 25 m grid, ground datum at tower']
for p in support:
 a=Vector(p);h,x,n,i=footob.ray_cast(a+Vector((0,0,.25)),Vector((0,0,-1)),distance=.5);assert h and abs(x.z-top)<.002,(p,x)
 h0,g,no,i0=terrain.ray_cast(Vector((a.x,a.y,5)),Vector((0,0,-1)),distance=10)
 assert h0 and g.z>=bottom-.5,(p,list(g),h0)
 contacts.append({'arch_endpoint_xyz_m':list(a),'actual_pedestal_top_m':float(x.z),'actual_terrain_z_m':float(g.z),'bottom_gap_m':max(0.,bottom-g.z)})
assert len(contacts)==16
# Source spandrel top edge physically meets CP59 first-floor fascia panel:
# actual face ray at z51.42, measured center-to-face gap under .25m.
joins=[];fascia=bpy.data.objects['cp59_first_fascia_panels']
for k in range(4):
 for xx in (-18.,18.):
  a=near(xx,51.42,k);v=(t(xx,46,51.42,k)-a).normalized();h,x,n,i=fascia.ray_cast(a,v,distance=.5)
  assert h and (x-a).length<.25,(k,xx,h,list(x))
  joins.append({'side':k,'x_m':xx,'actual_top_chord_to_fascia_m':float((x-a).length)})
assert len(joins)==8
# Route clearance (new foot strips analytically > 24cm from every 2m route
# sample); no old first-hit support change nearer landmark, prior connector gates.
def distance_to_rect(x,y,lo,hi):return math.hypot(max(lo-x,0,x-hi),max(lo-y,0,y-hi))
minclear=1e9
for x,y in route:
 xx=SQ*(x+y);yy=SQ*(-x+y);d=distance_to_rect(abs(xx),abs(yy),lo,hi);minclear=min(minclear,d)
assert minclear>.24,minclear
after=route_checks();assert all(a['hit']==b['hit']and (not a['hit']or abs(a['z_m']-b['z_m'])<.002)for a,b in zip(before,after))
assert all(digest(o)==H[o.name]for o in old if o.name not in removed)and all(tuple(m.name for m in o.data.materials)==M[o.name]for o in old)
O={'source_fit':Q,'actual_exact_prior_arch_removal':removed,'actual_old_other_mesh_hashes_unchanged':len(H)-2,'actual_new_objects':[{'name':o.name,'vertices':len(o.data.vertices),'faces':len(o.data.polygons)}for o in new],'actual_arch_endpoint_pedestal_ground_contact':contacts,'actual_spandrel_fascia_contact_rays':joins,'actual_max_foot_bottom_gap_m':max(r['bottom_gap_m']for r in contacts),'actual_main_route_source_samples_near_tower':len(route),'actual_main_route_nearest_footprint_clearance_m':minclear,'actual_main_route_first_hit_height_unchanged':True,'actual_prior_route_support':prior['actual_prior_route_support'],'actual_prior_route_support_lost':prior['actual_prior_route_support_lost'],'actual_prior_treads':prior['actual_prior_tread_footings'],'actual_prior_new_fascia_rays':len(prior['actual_new_fascia_surface_rays']),'actual_camera':prior['actual_camera_xyz_m'],'actual_exposure':S.view_settings.exposure,'limits':Q['limits']}
(F/f'scene_audit_{A.camera}_cp60.json').write_text(json.dumps(O,indent=2)+'\n');print(json.dumps({k:v for k,v in O.items()if k.startswith('actual_')},indent=2),flush=True)
if A.render:S.render.filepath=str(F/f'{A.camera}_day_raw_cp60.png');bpy.ops.render.render(write_still=True)
