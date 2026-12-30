"""Build CP0019 Paris terrace/landmark physical scene in Blender 4.x.
  blender -b -t 1 -P src/build_scene_cp42.py -- [--render]
No interactive engine assumed. Optional raw audit render, never a reference photo.
"""
import argparse, collections, gzip, json, math, pathlib, random, sys, statistics
import bpy
from mathutils import Vector
from mathutils.bvhtree import BVHTree
import numpy as np
from mathutils.geometry import tessellate_polygon
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'));import terrace_cp2 as TC
import terrace_cut_cp3 as CUT
import surface_sharp_normals_cp17 as SN
import context_facade_cp14 as CF
import mapped_yew_geometry_cp15 as YEW
import plane_context_geometry_cp31 as PLANE
import measured_paulownia_geometry_cp34 as PAUL

P=argparse.ArgumentParser(); P.add_argument('--render',action='store_true');P.add_argument('--show-unassigned-source-cluster',action='store_true'); P.add_argument('--camera',default='trocadero');P.add_argument('--resolution',type=int,default=640);P.add_argument('--samples',type=int,default=10);P.add_argument('--render-additional',default='');A=P.parse_args(sys.argv[sys.argv.index('--')+1:] if '--' in sys.argv else [])
D=ROOT/'data';F=ROOT/'proof';F.mkdir(exist_ok=True)
def load_map():
 p=D/'osm_extract_odbl.json';return json.load(open(p)) if p.exists() else json.load(gzip.open(str(p)+'.gz','rt'))
G=load_map();T=json.load(open(D/'terrain_ign_open.json'));B=G['bounds_m'];nx,ny=T['nx'],T['ny'];Z=T['z_m'];step=T['step_m'];datum=T['anchors']['tower']['elevation_m']
DETAIL_PATH=D/'terrain_detail_ign_open.json';DETAIL=json.load(open(DETAIL_PATH)) if DETAIL_PATH.exists() else None
def coarse_ground(x,y):
 a=max(0,min(nx-1.0000001,(x-T['x0'])/step));b=max(0,min(ny-1.0000001,(y-T['y0'])/step));i,j=int(a),int(b);u,v=a-i,b-j
 return ((1-u)*(1-v)*Z[j*nx+i]+u*(1-v)*Z[j*nx+i+1]+(1-u)*v*Z[(j+1)*nx+i]+u*v*Z[(j+1)*nx+i+1])-datum

def prior_ground(x,y):
 base=TC.ground_detail((x,y),coarse_ground(x,y))
 if not DETAIL:return base
 n,m=DETAIL['nx'],DETAIL['ny'];d=DETAIL['step_m'];xx=(x-DETAIL['x0'])/d;yy=(y-DETAIL['y0'])/d
 if not(0<=xx<=n-1 and 0<=yy<=m-1):return base
 i,j=min(n-2,int(xx)),min(m-2,int(yy));a,b=xx-i,yy-j;z=DETAIL['z_m'];v=((1-a)*(1-b)*z[j*n+i]+a*(1-b)*z[j*n+i+1]+(1-a)*b*z[(j+1)*n+i]+a*b*z[(j+1)*n+i+1])-datum
 blend=min(1, min(xx,yy,n-1-xx,m-1-yy)/2);return base*(1-blend)+v*blend

MEASURED=np.load(D/'lidar_joined_ground_cp8.npz');MV=MEASURED['vertices'].tolist();EXTRA=np.load(D/'adaptive_ground_gap_faces_cp9.npz');BASE_MF=MEASURED['faces'].tolist()+EXTRA['faces'].tolist()
# Exact material-only subdivision of existing source planes, no reshaping.
CLIP=np.load(D/'path_material_exact_cp13.npz');replaced=set(CLIP['replace_face_indices'].tolist());inside=set(CLIP['whole_inside_indices'].tolist());MF=[];MF_ASPHALT=[]
for i,f0 in enumerate(BASE_MF):
 if i in replaced:continue
 MF.append(f0);MF_ASPHALT.append(i in inside)
WELD=np.load(D/'path_material_exact_welded_cp20.npz');MV.extend(WELD['vertices_new'].tolist());MF.extend(WELD['new_faces'].tolist());MF_ASPHALT.extend(CLIP['new_inside_flags'].tolist())
assert len(MF)==len(MF_ASPHALT)
# CP41: independent disjoint CP36 and CP37+39 terrace composition; source data stays intact
# on disk. Preserve original face identities for CP29 semantics outside cut.
REST=json.load(open(D/'pre_event_apron_cp36.json'));EAST=json.load(open(D/'east_flank_apron_fit_cp37.json'));RESTCUT=np.load(D/'two_terraces_cut_cp41.npz');EDGEPROOF=json.load(open(F/'east_flank_edge_correction_cp39.json'))
source_original_count=len(MF);rest_removed=set(RESTCUT['removed_face_indices'].tolist())
rest_old_centers={i:np.mean([MV[j][:2]for j in MF[i]],axis=0)for i in rest_removed}
MF_ORIGINAL=[i for i in range(len(MF))if i not in rest_removed]
MF=[q for i,q in enumerate(MF)if i not in rest_removed];MF_ASPHALT=[q for i,q in enumerate(MF_ASPHALT)if i not in rest_removed]
MV.extend(RESTCUT['new_vertices'].tolist());MF.extend(RESTCUT['new_faces'].tolist());MF_ASPHALT.extend(RESTCUT['new_inside_flags'].tolist());MF_ORIGINAL.extend(RESTCUT['new_original_face_indices'].tolist())
rest_start=len(MF);rest_v=len(MV);MV.extend(RESTCUT['apron_vertices'].tolist());MF.extend((RESTCUT['apron_faces']+rest_v).tolist());MF_ASPHALT.extend([False]*len(RESTCUT['apron_faces']));MF_ORIGINAL.extend([-1]*len(RESTCUT['apron_faces']))
assert len(MF)==len(MF_ASPHALT)==len(MF_ORIGINAL)
JOIN=json.load(open(F/'joined_ground_fit_cp8.json'))
CROPS=JOIN['crop_rectangles_scene_xy_m'];CROP=CROPS[0] # original measured vegetation scope
MBVH=BVHTree.FromPolygons([Vector(q)for q in MV],MF,all_triangles=True)
def in_rect(p,r):return r[0]<=p[0]<=r[2] and r[1]<=p[1]<=r[3]
def in_crop(p):return any(in_rect(p,r)for r in CROPS)
def in_original_crop(p):return in_rect(p,CROP)
def measured_surface(x,y):
 if not in_crop((x,y)):return None
 loc,normal,index,dist=MBVH.ray_cast(Vector((x,y,140)),Vector((0,0,-1)),300)
 return float(loc.z)if loc is not None else None
def ground(x,y):
 z=measured_surface(x,y);return prior_ground(x,y)if z is None else z
def overlaps_crop(a,b,margin=0):
 return any(max(a[0],b[0])+margin>=r[0] and min(a[0],b[0])-margin<=r[2] and max(a[1],b[1])+margin>=r[1] and min(a[1],b[1])-margin<=r[3] for r in CROPS)
# Measured-only crop: suppress old inferred flights whose footprint touches source
# crop and old retaining wall segments inside, even when measured geometry has holes.
oldstairs=list(TC.STAIRS);TC.STAIRS[:]=[q for q in oldstairs if not overlaps_crop(q['start_xy_m'],q['end_xy_m'],q['width_m']/2)]
OMITTED_STAIRS=[q['source']for q in oldstairs if q not in TC.STAIRS]
CROP_RECTS=[{'source':'actual measured crop rectangle '+str(i),'origin':(r[0],(r[1]+r[3])/2),'u':(1,0),'v':(0,1),'min_t':0,'max_t':r[2]-r[0],'w':(r[3]-r[1])/2,'bbox':r}for i,r in enumerate(CROPS)]
REG={r['osm_id']:r for r in json.load(gzip.open(D/'context_building_sources_cp14.json.gz','rt'))['records']}
VISIBLE={r['osm_id']:[v['camera'] for v in r['projected_views']] for r in json.load(open(D/'visible_context_cp14.json'))['selected']}
CAMPOS={r['name']:r['position_m'][:2] for r in json.load(open(F/'scene_audit_cp12.json'))['camera_checks']}
context_audit={'source_eave_buildings':0,'declared_floor_buildings':0,'frustum_detail_buildings':0,'original_modeled_context_windows':0,'wall_material_families':{},'roof_material_families':{},'invalid_eave_candidates':0,'source_limit':'Source eave height and declared floors/structural material; generic model windows and finishes, not surveyed.'}
VEG=json.load(gzip.open(D/'measured_vegetation_pilot_cp5.json.gz','rt'));ROOFS=json.load(open(D/'bdtopo_roof_pilot_cp5_open.json'))

def inpoly(p,ring):
 x,y=p;inside=False
 for a,b in zip(ring,ring[1:]+ring[:1]):
  if (a[1]>y)!=(b[1]>y) and x<(b[0]-a[0])*(y-a[1])/(b[1]-a[1])+a[0]:inside=not inside
 return inside

def length2(p):return sum(math.dist(a,b) for a,b in zip(p,p[1:]))
def segdist(p,a,b):
 x,y=p;dx=b[0]-a[0];dy=b[1]-a[1];l=dx*dx+dy*dy
 t=0 if l<1e-10 else max(0,min(1,((x-a[0])*dx+(y-a[1])*dy)/l));return math.hypot(x-a[0]-t*dx,y-a[1]-t*dy)

bpy.ops.object.select_all(action='SELECT');bpy.ops.object.delete(use_global=False)
s=bpy.context.scene;s.unit_settings.system='METRIC';s.unit_settings.scale_length=1.;random.seed(1890)
s.render.engine='CYCLES';s.cycles.samples=A.samples;s.cycles.use_denoising=False;s.cycles.adaptive_threshold=.12;s.render.threads_mode='FIXED';s.render.threads=1
s.cycles.max_bounces=5;s.cycles.diffuse_bounces=2;s.cycles.glossy_bounces=2;s.cycles.transmission_bounces=2;s.view_settings.view_transform='AgX';s.render.resolution_x=A.resolution;s.render.resolution_y=round(A.resolution*9/16);s.render.resolution_percentage=100

def material(name,col,rough=.68,metal=0,noise=None,bump=None):
 m=bpy.data.materials.new(name);m.use_nodes=True;m.diffuse_color=(*col,1);n=m.node_tree.nodes;l=m.node_tree.links;p=n.get('Principled BSDF');p.inputs['Base Color'].default_value=(*col,1);p.inputs['Roughness'].default_value=rough;p.inputs['Metallic'].default_value=metal
 if noise:
  t=n.new('ShaderNodeTexNoise');t.inputs['Scale'].default_value=noise[0];t.inputs['Detail'].default_value=3.;coord=n.new('ShaderNodeTexCoord');l.new(coord.outputs['Object'],t.inputs['Vector']);r=n.new('ShaderNodeValToRGB');r.color_ramp.elements[0].position=.22;r.color_ramp.elements[1].position=.8;r.color_ramp.elements[0].color=(*(c*.6 for c in col),1);r.color_ramp.elements[1].color=(*(min(1,c*1.28) for c in col),1);l.new(t.outputs['Fac'],r.inputs[0]);l.new(r.outputs[0],p.inputs['Base Color'])
  if bump:
   b=n.new('ShaderNodeBump');b.inputs['Strength'].default_value=bump[0];b.inputs['Distance'].default_value=bump[1];l.new(t.outputs['Fac'],b.inputs['Height']);l.new(b.outputs['Normal'],p.inputs['Normal'])
 return m

mats={}
mats['iron']=material('Painted wrought iron, dark historic visual analogue',(.105,.082,.053),.46,.18,(11,),(.13,.017))
mats['iron_dark']=material('Shadowed painted iron lattice',(.06,.044,.027),.51,.12)
mats['glass']=material('Observation glazing, artistic tint',(.12,.18,.22),.23,.15)
mats['limestone']=material('Warm limestone approximation',(.64,.59,.49),.83,0,(4,),(.19,.018))
mats['wall']=material('Paris limestone and plaster, generic context',(.53,.47,.37),.85,0,(5,),(.22,.024))
mats['roof']=material('Generic weathered zinc roofs',(.22,.25,.26),.63,.45,(3,),(.16,.018))
mats['palace_stone']=material('Pale weathered ashlar, original generic limestone',(.38,.35,.29),.89,0,(2.8,),(.25,.018))
mats['palace_shadow']=material('Deep shaded window recess',(.095,.082,.065),.91,0,(8,),(.12,.012))
mats['window_frame']=material('Weathered dark window mullions',(.037,.034,.029),.51,.27)
mats['window']=material('Generic recessed dark window',(.047,.071,.080),.31,.18)
mats['stone_light']=material('Generic stone band',(.68,.62,.52),.78,0,(5,),(.21,.016))
mats['paving']=material('Stone paving approximation',(.48,.43,.36),.79,0,(11,),(.28,.012))
mats['road']=material('Asphalt approximation',(.105,.108,.108),.9,0,(40,),(.18,.009))
mats['garden_asphalt']=material('Mapped garden asphalt, scanned generic analogue',(.09,.072,.05),.86)
mats['grass']=material('Vegetated lawn, plausible diffuse color',(.045,.103,.022),.95,0,(17,),(.33,.025))
mats['trunk']=material('Generic bark',(.15,.102,.056),.88,0,(28,),(.28,.03))
for i,c in enumerate(((.045,.105,.022),(.036,.078,.016),(.056,.12,.024),(.073,.14,.032))):
 mats['leaf'+str(i)]=material('Procedural leaves '+str(i),c,.82,0,(15,),(.16,.018))
 mats['leaf'+str(i)].node_tree.nodes.get('Principled BSDF').inputs['Subsurface Weight'].default_value=.055
 mats['detail_leaf'+str(i)]=material('Three-dimensional leaf clusters '+str(i),c,.69,0,(22,),(.14,.003))
 bs=mats['detail_leaf'+str(i)].node_tree.nodes.get('Principled BSDF');bs.inputs['Subsurface Weight'].default_value=.075;bs.inputs['Subsurface Scale'].default_value=.015
# Original procedural London plane bark characteristic mottled pale/gray
# appearance. Not a site scan; leaf-spray image assets entirely original.
mats['plane_bark_cp31']=material('London plane mottled bark original modeled material',(.23,.20,.15),.85,0)
m=mats['plane_bark_cp31'];n=m.node_tree.nodes;l=m.node_tree.links;bs=n.get('Principled BSDF')
coord=n.new('ShaderNodeTexCoord');noise=n.new('ShaderNodeTexNoise');noise.inputs['Scale'].default_value=3.8;noise.inputs['Detail'].default_value=2.5;l.new(coord.outputs['Object'],noise.inputs['Vector'])
ramp=n.new('ShaderNodeValToRGB');ramp.color_ramp.elements[0].position=.27;ramp.color_ramp.elements[0].color=(.12,.104,.074,1);ramp.color_ramp.elements[1].position=.69;ramp.color_ramp.elements[1].color=(.45,.40,.30,1);ramp.color_ramp.elements.new(.49).color=(.24,.26,.20,1);l.new(noise.outputs['Fac'],ramp.inputs['Fac']);l.new(ramp.outputs['Color'],bs.inputs['Base Color'])
small=n.new('ShaderNodeTexNoise');small.inputs['Scale'].default_value=19.;small.inputs['Detail'].default_value=3.;l.new(coord.outputs['Object'],small.inputs['Vector']);bm=n.new('ShaderNodeBump');bm.inputs['Strength'].default_value=.23;bm.inputs['Distance'].default_value=.012;l.new(small.outputs['Fac'],bm.inputs['Height']);l.new(bm.outputs['Normal'],bs.inputs['Normal'])
for i in range(4):
 k='plane_spray_cp31_'+str(i);m=material('Original lobed plane leaf spray '+str(i),(.06,.13,.025),.72,0);mats[k]=m;n=m.node_tree.nodes;l=m.node_tree.links;bs=n.get('Principled BSDF');im=n.new('ShaderNodeTexImage');im.image=bpy.data.images.load(str(ROOT/'materials'/f'original_plane_spray_cp31_{i}.png'));im.image.pack();im.extension='CLIP';uv=n.new('ShaderNodeUVMap');uv.uv_map='Spray UV';l.new(uv.outputs['UV'],im.inputs['Vector']);l.new(im.outputs['Color'],bs.inputs['Base Color']);l.new(im.outputs['Alpha'],bs.inputs['Alpha']);bs.inputs['Roughness'].default_value=.72;bs.inputs['Subsurface Weight'].default_value=.045;bs.inputs['Subsurface Scale'].default_value=.008
mats['paulownia_bark_cp34']=material('Original rough gray brown Paulownia bark',(.17,.145,.105),.89,0,(17,),(.22,.013))
for i in range(3):
 k='paulownia_spray_cp34_'+str(i);m=material('Original cordate Paulownia leaf spray '+str(i),(.06,.13,.04),.76,0);mats[k]=m;n=m.node_tree.nodes;l=m.node_tree.links;bs=n.get('Principled BSDF');im=n.new('ShaderNodeTexImage');im.image=bpy.data.images.load(str(ROOT/'materials'/f'original_paulownia_spray_cp34_{i}.png'));im.image.pack();im.extension='CLIP';uv=n.new('ShaderNodeUVMap');uv.uv_map='Spray UV';l.new(uv.outputs['UV'],im.inputs['Vector']);l.new(im.outputs['Color'],bs.inputs['Base Color']);l.new(im.outputs['Alpha'],bs.inputs['Alpha']);bs.inputs['Roughness'].default_value=.76;bs.inputs['Subsurface Weight'].default_value=.065;bs.inputs['Subsurface Scale'].default_value=.01
mats['water']=material('Seine water (inferred level/BRDF, no measured waves)',(.12,.18,.14),.22,.05,(2.3,),(.28,.065))
p=mats['water'].node_tree.nodes.get('Principled BSDF');p.inputs['IOR'].default_value=1.333
mats['basin']=material('Fountain basin water, inactive jets, inferred optical material',(.19,.31,.25),.13,0,(2.1,),(.14,.015))
bs=mats['basin'].node_tree.nodes.get('Principled BSDF');bs.inputs['IOR'].default_value=1.333;bs.inputs['Transmission Weight'].default_value=.66
mats['basin_bottom']=material('Fountain basin submerged mineral surface, inferred',(.23,.32,.26),.86,0,(7,),(.15,.011))
mats['nozzles']=material('Inactive fountain nozzle visual metal analogue',(.10,.077,.041),.45,.68)
# Two generic scanned CC0 stone materials. World UV repeats at provider physical width.
def pbr_stone(key,asset,width,uvname='World UV',tint=None):
 m=mats[key];m['pbr_scale_m']=width;m['pbr_uv_name']=uvname;n=m.node_tree.nodes;l=m.node_tree.links;bs=n.get('Principled BSDF');out=n.get('Material Output')
 for x in list(n):
  if x not in (bs,out):n.remove(x)
 uv=n.new('ShaderNodeUVMap');uv.uv_map=uvname;tex={}
 for role in ('diff','normal','rough'):
  p=ROOT/'materials'/f'{asset}_{role}_1k.jpg';assert p.is_file(),p
  t=n.new('ShaderNodeTexImage');t.image=bpy.data.images.load(str(p));t.image.pack();t.extension='REPEAT';l.new(uv.outputs['UV'],t.inputs['Vector']);tex[role]=t
  if role!='diff':t.image.colorspace_settings.name='Non-Color'
 if tint:
  tm=n.new('ShaderNodeVectorMath');tm.operation='MULTIPLY';tm.inputs[1].default_value=tint;l.new(tex['diff'].outputs['Color'],tm.inputs[0]);l.new(tm.outputs['Vector'],bs.inputs['Base Color'])
 else:l.new(tex['diff'].outputs['Color'],bs.inputs['Base Color'])
 l.new(tex['rough'].outputs['Color'],bs.inputs['Roughness']);b=n.new('ShaderNodeNormalMap');b.uv_map=uvname;b.inputs['Strength'].default_value=.65;l.new(tex['normal'].outputs['Color'],b.inputs['Color']);l.new(b.outputs['Normal'],bs.inputs['Normal']);bs.inputs['Metallic'].default_value=0
pbr_stone('paving','pavement_01',1.5);pbr_stone('limestone','sandstone_blocks_08',3.)
NORM=json.load(open(F/'normalized_scan_material_cp19.json'))['materials'];pbr_stone('grass','leafy_grass',2.,'World UV 2m',NORM['grass']['multiplier']);pbr_stone('garden_asphalt','asphalt_03',2.,'World UV 2m',NORM['garden_asphalt']['multiplier'])


def add_world_uv(mesh,scale,name='World UV'):
 uv=mesh.uv_layers.new(name=name)
 for p in mesh.polygons:
  normal=p.normal;axis=max(range(3),key=lambda i:abs(normal[i]));u,v=(0,1) if axis==2 else ((1,2) if axis==0 else (0,2))
  for li in p.loop_indices:
   q=mesh.vertices[mesh.loops[li].vertex_index].co;uv.data[li].uv=(q[u]/scale,q[v]/scale)

class Batch:
 def __init__(self,name,mat):self.name=name;self.mat=mat;self.v=[];self.f=[]
 def add(self,verts,faces):
  o=len(self.v);self.v.extend([tuple(v)for v in verts]);self.f.extend(tuple(o+i for i in f)for f in faces)
 def obj(self):
  if not self.v:return None
  m=bpy.data.meshes.new(self.name);m.from_pydata(self.v,[],self.f);m.validate(verbose=False);m.update();o=bpy.data.objects.new(self.name,m);bpy.context.collection.objects.link(o);o.data.materials.append(self.mat)
  if self.mat.get('pbr_scale_m'):add_world_uv(m,float(self.mat['pbr_scale_m']),self.mat.get('pbr_uv_name','World UV'))
  if self.name.startswith('leaf'):
   for p in m.polygons:p.use_smooth=True
  return o
# Source declared structural families, rendered as indicative generic materials;
# no claim they establish actual exterior finishes.
for key,c,rough,metal in [
 ('city_stone',(.30,.267,.219),.88,0),
 ('city_stone_brick',(.27,.194,.138),.89,0),
 ('city_millstone',(.23,.17,.11),.92,0),
 ('city_brick',(.25,.105,.065),.89,0),
 ('city_concrete',(.25,.25,.23),.88,0),
 ('city_wood',(.16,.105,.072),.89,0),
 ('city_slate_zinc',(.12,.15,.17),.68,.22),
 ('city_slate',(.095,.12,.15),.79,.08),
 ('city_tile',(.23,.096,.053),.87,0),
 ('city_roof_concrete',(.23,.23,.22),.89,0)]:
 mats[key]=material(key+' generic structural appearance',c,rough,metal,(4,),(.18,.012))
batches={k:Batch(k,m)for k,m in mats.items()}
for tag,k in [('terrace_treads','paving'),('terrace_retaining_walls','limestone'),('terrace_wall_caps','stone_light'),('terrace_stair_rails','iron_dark'),('terrace_stair_foundations','limestone')]:batches[tag]=Batch(tag,mats[k])
def box(k,c,extent,axis=(1,0,0)):
 c=Vector(c);ux=Vector(axis).normalized();uy=Vector((-ux.y,ux.x,0));uz=Vector((0,0,1));a,b,d=extent
 v=[c+ux*x*a/2+uy*y*b/2+uz*z*d/2 for z in(-1,1)for y in(-1,1)for x in(-1,1)];f=[(0,2,3,1),(4,5,7,6),(0,1,5,4),(2,6,7,3),(0,4,6,2),(1,3,7,5)];batches[k].add(v,f)
def beam(k,a,b,radius,sides=4,r2=None):
 a=Vector(a);b=Vector(b);d=b-a
 if d.length<.001:return
 d.normalize();u=d.cross(Vector((0,0,1)))
 if u.length<.01:u=d.cross(Vector((0,1,0)))
 u.normalize();v=d.cross(u).normalized();r2=radius if r2 is None else r2
 vs=[p+(u*math.cos(i*2*math.pi/sides)+v*math.sin(i*2*math.pi/sides))*r for p,r in ((a,radius),(b,r2)) for i in range(sides)];fs=[tuple(range(sides-1,-1,-1)),tuple(range(sides,2*sides))]+[(i,(i+1)%sides,(i+1)%sides+sides,i+sides) for i in range(sides)];batches[k].add(vs,fs)
def polygon_tri(p):
 v=[Vector((x,y,0))for x,y in p];tri=tessellate_polygon([v]);lut={tuple(q):i for i,q in enumerate(v)};return [tuple(int(q) if isinstance(q,int) else lut[tuple(q)] for q in tr) for tr in tri]
def poly(k,p,heights):
 if len(p)<3:return
 try:faces=polygon_tri(p)
 except (ValueError,KeyError):return
 batches[k].add([(x,y,z)for (x,y),z in zip(p,heights)],faces)
def extrude(p,h,z,wall='wall',roof='roof'):
 if len(p)<3:return
 n=len(p);batches[wall].add([(x,y,z)for x,y in p]+[(x,y,z+h)for x,y in p],[(i,(i+1)%n,(i+1)%n+n,i+n)for i in range(n)]);poly(roof,p,[z+h]*n)

def ribbon(k,a,b,width,za,zb):
 d=Vector((b[0]-a[0],b[1]-a[1]));
 if d.length<.01:return
 n=Vector((-d.y,d.x)).normalized()*width/2; a=Vector(a);b=Vector(b);p=[a+n,a-n,b-n,b+n];batches[k].add([(v.x,v.y,z)for v,z in zip(p,[za,za,zb,zb])],[(0,1,2,3)])

# Named terrace basins retain source OSM outlines but use separate level planes.
for b in TC.BASIN_PLANES:
 if b['level_rel_m'] is None:
  b['level_rel_m']=sorted(ground(x,y)for x,y in b['ring_m'])[len(b['ring_m'])//2]-.07
BASINS=TC.BASIN_PLANES;TERRACE_AREAS=TC.DATA['paving_areas'];STAIRS=TC.STAIRS
for q in BASINS+TERRACE_AREAS:
 ring=q.get('ring_m',q.get('points_m'));q['_bbox']=[min(x for x,y in ring),min(y for x,y in ring),max(x for x,y in ring),max(y for x,y in ring)]
def contained_2d(p,q):
 x,y=p;a,b,c,d=q['_bbox'];return a<=x<=c and b<=y<=d and TC.inpoly(p,q.get('ring_m',q.get('points_m')))

def water_under(p):
 levels=[b['level_rel_m'] for b in BASINS if contained_2d(p,b)]
 return min(levels) if levels else None

def terrain_z(x,y):
 z=prior_ground(x,y);w=water_under((x,y));st=TC.stair_surface((x,y),margin=.45)
 if w is not None:z=min(z,w-.27)
 if st is not None:z=min(z,st-.12)
 return z

def terrace_terrain_kind(p):
 # PBR surfaces follow explicit mapped plaza polygons. Two lawn strips are
 # photo-informed estimates from visible axial gardens, not official survey lines.
 if any(contained_2d(p,r)for r in TERRACE_AREAS):return 'paving'
 s0,t0=TC.station(p)
 if in_crop(p) and 23.5<=s0<=47 and -28<=t0<=37:return 'paving' # material analogue for validated, inferred lower apron extent
 s,t=TC.station(p)
 if 90<=s<=177 and ((-36<=t<=-16.5) or (10<=t<=29.5)) and water_under(p) is None:return 'grass'
 return None

river=next(f for f in G['surfaces'] if f['kind']=='river')['ring_m'];river_zs=[Z[j*nx+i]-datum for j in range(ny)for i in range(nx) if inpoly((T['x0']+i*step,T['y0']+j*step),river)];river_z=sorted(river_zs)[len(river_zs)//2]+.12
# Underwater ground moved below the inferred free surface only; shore boundaries remain mapped.
v=[];faces=[]
xs=[T['x0']+i*step for i in range(nx)];ys=[T['y0']+i*step for i in range(ny)]
if DETAIL:
 xs=sorted(set(xs+[DETAIL['x0']+i*DETAIL['step_m'] for i in range(DETAIL['nx'])]));ys=sorted(set(ys+[DETAIL['y0']+i*DETAIL['step_m'] for i in range(DETAIL['ny'])]))
# Source 5m garden grid plus interpolated 0.8m mesh tessellation near the steps; not additional source samples.
xs=sorted(set(xs+[TC.IGN['x0']+i*TC.IGN['step_m'] for i in range(TC.IGN['nx'])]+[round(-470+.8*i,3) for i in range(139)]));ys=sorted(set(ys+[TC.IGN['y0']+i*TC.IGN['step_m'] for i in range(TC.IGN['ny'])]+[round(350+.8*i,3) for i in range(146)]))
mesh_nx,mesh_ny=len(xs),len(ys)
for y in ys:
 for x in xs:
  z=terrain_z(x,y)
  if inpoly((x,y),river):z=min(z,river_z-.6)
  v.append((x,y,z))
for j in range(mesh_ny-1):
 for i in range(mesh_nx-1):
  k=j*mesh_nx+i;faces.extend([(k,k+1,k+mesh_nx+1),(k,k+mesh_nx+1,k+mesh_nx)])
v,faces,cut_audit=CUT.cut_faces(v,faces,CROP_RECTS+[CUT.rectangle(q)for q in STAIRS])
# Actual source over the rectangle only. Rejected gaps stay open, never tiled with guessed wall faces.
basevertex=len(v);source_face_start=len(faces);v.extend(MV);faces.extend(tuple(basevertex+i for i in q)for q in MF)
terrain_mesh=bpy.data.meshes.new('IGN sampled terrain, exact footprint cuts');terrain_mesh.from_pydata(v,[],faces);terrain_mesh.update();terrain=bpy.data.objects.new('IGN terrain, 25 m grid, ground datum at tower',terrain_mesh);bpy.context.collection.objects.link(terrain)
ortho=D/'ortho_ign_open.jpg'
if ortho.exists():
 m=material('IGN open BD ORTHO aerial surface texture',(.23,.25,.17),.91);nodes=m.node_tree.nodes;tex=nodes.new('ShaderNodeTexImage');tex.image=bpy.data.images.load(str(ortho));tex.image.pack();m.node_tree.links.new(tex.outputs['Color'],nodes.get('Principled BSDF').inputs['Base Color']);uv_node=nodes.new('ShaderNodeUVMap');uv_node.uv_map='Geographic UV';m.node_tree.links.new(uv_node.outputs['UV'],tex.inputs['Vector']);uv=terrain_mesh.uv_layers.new(name='Geographic UV')
 for p in terrain_mesh.polygons:
  for li in p.loop_indices:
   x,y,_=v[terrain_mesh.loops[li].vertex_index];uv.data[li].uv=((x-B[0])/(B[2]-B[0]),(y-B[1])/(B[3]-B[1]))
 terrain.data.materials.append(m)
else:terrain.data.materials.append(mats['grass'])
terrain.data.materials.append(mats['paving']);terrain.data.materials.append(mats['grass']);terrain.data.materials.append(mats['garden_asphalt']);add_world_uv(terrain_mesh,1.5);add_world_uv(terrain_mesh,2.,'World UV 2m')
terrain_kind_counts=collections.Counter()
for p in terrain_mesh.polygons:
 c=p.center;kind=terrace_terrain_kind((c.x,c.y))
 if p.index>=source_face_start:
  ri=p.index-source_face_start;orig=MF_ORIGINAL[ri]
  if orig in rest_old_centers:kind=terrace_terrain_kind(rest_old_centers[orig])
  if MF_ASPHALT[ri]:kind='garden_asphalt'
  if orig==-1:kind='paving'
 if kind:p.material_index={'paving':1,'grass':2,'garden_asphalt':3}[kind];terrain_kind_counts[kind]+=1
# Isolated CP29 material-only regional correction. Replace coarse aerial
# texture by the existing provider-verified physically scaled mineral scan on
# wholly contained measured source triangles only, no subdivision or z edits.
AP=json.load(open(F/'apron_mineral_mask_cp29.json'));AP_AUDIT={'actual_faces_changed':0,'actual_surface_area_m2':0.,'by_region':{},'unchanged_geometry':True}
QUAL=json.load(open(F/'apron_material_eligible_faces_cp29.json'));assert source_original_count==QUAL['source_face_count']
AP_AUDIT['source_exact_face_qualification_count']=QUAL['whole_triangles_eligible']
qmap={i:k for k,r in QUAL['regions'].items()for i in r['source_relative_face_indices']}
for p in terrain_mesh.polygons:
 if p.index<source_face_start or p.material_index!=0:continue
 name=qmap.get(MF_ORIGINAL[p.index-source_face_start])
 if name is None:continue
 p.material_index=1
 AP_AUDIT['actual_faces_changed']+=1;AP_AUDIT['actual_surface_area_m2']+=p.area
 z=AP_AUDIT['by_region'].setdefault(name,{'faces':0,'surface_area_m2':0.});z['faces']+=1;z['surface_area_m2']+=p.area
assert AP_AUDIT['actual_faces_changed']>0
# Direct source-boundary height join only where both sides remain within
# the predeclared 24cm evidence cap. No blanket transition walls.
batches['two_terraces_boundary_cp41']=Batch('two_terraces_boundary_cp41',mats['limestone'])
batches['two_terraces_boundary_cp41'].add(RESTCUT['transition_vertices'].tolist(),RESTCUT['transition_faces'].tolist())
normal_audit=SN.apply_source_smoothing(terrain_mesh)
poly('water',river,[river_z]*len(river))
for f in G['surfaces']:
 p=f['ring_m'];kind=f['kind']
 if kind=='basin':
  if any(f['source']==b['source'] for b in BASINS):continue
  z=max(ground(x,y) for x,y in p)+.03 # no survey of water level, so basin modeled on sampled surface
  poly('basin',p,[z]*len(p));
  for a,b in zip(p,p[1:]+p[:1]):beam('limestone',(*a,z+.16),(*b,z+.16),.20,4)
 elif kind=='paving':
  if not any(f['source']==r['source']for r in TERRACE_AREAS) and not any(in_crop(q)for q in p):poly('paving',p,[ground(x,y)+.08 for x,y in p])
 # grass source ortho remains visible; no duplicate park surfaces over the texture.

# Explicit source-counted stone treads. Model only bounded fits; reject source
# surfaces with impossible endpoint-rise / count rather than fabricate precision.
tread_audit_targets=[]
for st in STAIRS:
 n=st['modeled_step_count'];width=st['width_m'];a=Vector(st['start_xy_m']);b=Vector(st['end_xy_m']);du=(b-a).normalized();dv=Vector((-du.y,du.x));h=max(.18,st['riser_m']+.11)
 for i in range(n):
  pa,pb,z=TC.tread_at(st,i);c=(Vector(pa)+Vector(pb))/2;box('terrace_treads',(*c,z-h/2),(math.dist(pa,pb)+.018,width,h),(*du,0));tread_audit_targets.append((st['source'],tuple(c),z))
  # Solid inferred underpinning, not a floating tread plate. Do not project above tread.
  basez=min(z-.28,ground(*c)-.50);box('terrace_stair_foundations',(*c,(basez+z-.06)/2),(math.dist(pa,pb)+.018,width-.012,z-.06-basez),(*du,0))
 if st['handrail'] in ('yes','center'):
  sides=[0] if st['handrail']=='center' else [-width*.45,width*.45]
  for shift in sides:
   last=None
   for i in range(0,n,max(1,round(2.4/st['tread_depth_m']))):
    pa,pb,z=TC.tread_at(st,i);c=(Vector(pa)+Vector(pb))/2+dv*shift;beam('terrace_stair_rails',(*c,z),(*c,z+.95),.028,6)
    if last:beam('terrace_stair_rails',last,(*c,z+.95),.038,6)
    last=(*c,z+.95)
# Physical retaining segments use nearby bare-earth side samples, not a survey
# of vertical stone faces or cap design. No wall fabricated in unmapped locations.
wall_audit={'mapped_segments_drawn':0,'graded_stair_side_caps':0,'crossing_rejected':0}
def graded_wall(k,a,b,width,za0,za1,zb0,zb1):
 a,b=Vector(a),Vector(b);u=(b-a).normalized();n=Vector((-u.y,u.x))*width/2
 v=[(*(P+sign*n),z)for P,z0,z1 in ((a,za0,za1),(b,zb0,zb1)) for z in (z0,z1) for sign in (-1,1)]
 f=[(0,1,5,4),(2,6,7,3),(0,4,6,2),(1,3,7,5),(0,2,3,1),(4,5,7,6)]
 batches[k].add(v,f)
for wall in TC.WALL_SEGMENTS:
 if overlaps_crop(*wall['segment_m']):continue # source-only crop: no old inferred retaining bridge
 a,b=map(Vector,wall['segment_m']);d=b-a;L=d.length
 if L<.02:continue
 d.normalize();c=(a+b)/2;lo,hi=wall['bottom_m'],wall['top_m'];h=min(11,hi-lo)
 if TC.stair_surface(tuple(c),margin=-.35) is not None:wall_audit['crossing_rejected']+=1;continue
 side_fit=None
 for st in STAIRS:
  aa,bb=map(Vector,(st['start_xy_m'],st['end_xy_m']));du=(bb-aa).normalized();out=TC.intersect_station(tuple(c),tuple(aa),tuple(bb))
  if out and -.05<=out[0]<=1.05 and abs(abs(out[1])-st['width_m']/2)<1.0 and abs(d.dot(du))>.86:
   side_fit=st;break
 if side_fit:
  def zg(q):
   t,lat,_=TC.intersect_station(tuple(q),side_fit['start_xy_m'],side_fit['end_xy_m']);t=max(0,min(1,t));return side_fit['ground_start_m']*(1-t)+side_fit['ground_end_m']*t
  za,zb=zg(a),zg(b);height=.72
  graded_wall('terrace_retaining_walls',a,b,.40,min(za-.45,lo),za+height,min(zb-.45,lo),zb+height)
  graded_wall('terrace_wall_caps',a,b,.49,za+height,za+height+.12,zb+height,zb+height+.12);wall_audit['graded_stair_side_caps']+=1
 else:
  box('terrace_retaining_walls',(*c,hi-h/2),(L+.025,.40,h),(*d,0));box('terrace_wall_caps',(*c,hi+.07),(L+.03,.55,.14),(*d,0))
 wall_audit['mapped_segments_drawn']+=1
# Measured independent point-supported surface pieces: no full wall fill.
# All-return planes selected before viewing actual render; materials remain
# generic stone analogue rather than unregistered photograph transfer.
WMEAS=np.load(D/'measured_central_wall_cp6.npz')
# Source-bounded continuous faces now replace fragmented main face patches.
# All nine intervening openings remain separate from this structure.
WPIERS=np.load(D/'measured_piers_cp6.npz')
batches['limestone'].add(WPIERS['vertices'].tolist(),WPIERS['faces'].tolist())
WSECOND=np.load(D/'measured_wall_secondary_cp6.npz')
# Paired official surveyed wall lines define continuous narrow central parapet.
# Cap top fit independently held-sector validated; inferred vertical faces
# bounded by adjacent measured rear grade; exact clipped source cap retained outside.
PVP=np.load(D/'mapped_upper_parapet_cp21.npz')
for part,material in [('cap','limestone'),('ledge','limestone')]:
 v,f=(PVP['retained_cap_vertices'],PVP['retained_cap_faces']) if part=='cap' else (WSECOND[part+'_vertices'],WSECOND[part+'_faces'])
 batches[material].add(v.tolist(),f.tolist())
 wall_audit['source_'+part+'_triangles']=len(f)
batches['limestone'].add(PVP['vertices'].tolist(),PVP['faces'].tolist())
wall_audit['pvp_upper_parapet']=json.load(open(F/'mapped_upper_parapet_fit_cp21.json'))
wall_audit['source_main_face_triangles']=len(WMEAS['faces'])
wall_audit['source_pier_faces_drawn']=len(WPIERS['faces'])
# Nine distinct physically recessed bays corroborated by licensed reference.
# No photo radiance or protected reliefs transferred. Heights of upper stone
# and glass inferred from visible proportions; lower ledger z16.43 independently
# measured. Window shape/depth approximate, not directly measured glazing.
PIER=json.load(open(F/'pier_fit_cp6.json'))['piers']
BACK=json.load(open(F/'wall_secondary_fit_cp6.json'))
RW=BACK['recess_plane']['coefficient_s_cross_z_minus20']
LEDGE=BACK['lower_ledge']['coefficient_z_cross_s_minus7_2'][0]
wall_audit['photo_supported_inferred_recess_bays']=0
for i,(left,right) in enumerate(zip(PIER,PIER[1:])):
 q0=left['front_cross_bounds'][1];q1=right['front_cross_bounds'][0]
 bottom=max(left['drawn_height_bounds_m'][0],right['drawn_height_bounds_m'][0])
 top=min(left['drawn_height_bounds_m'][1],right['drawn_height_bounds_m'][1])
 zglaze=min(top-.25,22.0)
 st=RW[0]+RW[1]*(q0+q1)/2 # source recess depth at z20; panel vertical and inferred
 def panel(k,h0,h1):
  if h1-h0<.05:return
  batches[k].add([(*TC.xy(st,q),h)for q,h in [(q0,h0),(q1,h0),(q1,h1),(q0,h1)]],[(0,1,2,3)])
 panel('palace_stone',zglaze,top)
 panel('window',LEDGE,zglaze)
 panel('window',bottom,LEDGE)
 # Plain mullions from visually observed subdivisions, not protected relief
 # geometry or ornament copied. Neutral metal material, modest dimensions.
 for h in (LEDGE,LEDGE+(zglaze-LEDGE)*.42,LEDGE+(zglaze-LEDGE)*.78):
  beam('window_frame',(*TC.xy(st+.025,q0),h),(*TC.xy(st+.025,q1),h),.045,4)
 for q in (q0,q1,(q0+q1)/2):
  beam('window_frame',(*TC.xy(st+.025,q),bottom),(*TC.xy(st+.025,q),zglaze),.04,4)
 wall_audit['photo_supported_inferred_recess_bays']+=1

# Bounded lateral retaining walls: independently qualified face plus crest/base.
WLATERAL=np.load(D/'measured_lateral_walls_cp7.npz')
WCAPCON=np.load(D/'measured_cap_connection_cp7.npz')
for q in (WLATERAL,WCAPCON):
 batches['limestone'].add(q['vertices'].tolist(),q['faces'].tolist())
wall_audit['source_lateral_qualified_segments']=len(WLATERAL['faces'])
wall_audit['source_cap_fascia_qualified_segments']=len(WCAPCON['faces'])
# Older and new disjoint low-floor source patches. No inferred head water
# over the actual higher apron. Main surface inferred from source ends and
# the official/map 100m pool; no center ground or temporary enclosure modeled.
for fname in ('measured_basin_floor_cp7.npz','measured_head_water_cp8.npz'):
 q=np.load(D/fname);batches['basin'].add(q['vertices'].tolist(),q['faces'].tolist())
FALL=np.load(D/'fountain_side_fallback_cp8.npz')
batches['paving'].add(FALL['vertices'].tolist(),FALL['faces'].tolist())
wmain=json.load(open(D/'main_water_shape_cp8.json'));p=wmain['ring_xy_m'];z=wmain['inferred_water_surface_rel_m']
poly('basin',p,[z]*len(p));poly('basin_bottom',p,[z-.42]*len(p))
# Physically inferred modest continuous stone coping around verified map/low
# floor-constrained main perimeter. Not a measured exact rim profile.
for a,b in zip(p,p[1:]+p[:1]):
 d=Vector((b[0]-a[0],b[1]-a[1]));L=d.length
 if L<.06:continue
 d.normalize();q=(Vector(a)+Vector(b))/2
 box('limestone',(*q,z+.10),(L+.025,.32,.34),(*d,0))
 box('stone_light',(*q,z+.29),(L+.025,.42,.11),(*d,0))
wall_audit['source_head_water_triangles']=sum(len(np.load(D/n)['faces'])for n in ('measured_basin_floor_cp7.npz','measured_head_water_cp8.npz'))
wall_audit['inferred_main_water_area_m2']=wmain['area_m2']
wall_audit['prior_source_narrow_side_grade_triangles']=len(FALL['faces'])
# Other mapped basins outside measured main head remain inferred; skip old
# overlays entirely within actual crop so measured apron does not duplicate.
for pool in BASINS:
 if pool['source']=='way/79738429':continue
 p=pool['ring_m'];z=pool['level_rel_m']
 if all(in_crop(q)for q in p):continue
 poly('basin',p,[z]*len(p));poly('basin_bottom',p,[z-.24]*len(p))
 for a,b in zip(p,p[1:]+p[:1]):
  if overlaps_crop(a,b):continue
  d=Vector((b[0]-a[0],b[1]-a[1]));L=d.length
  if L<.12:continue
  d.normalize();q=(Vector(a)+Vector(b))/2
  box('limestone',(*q,z+.1),(L+.025,.37,.36),(*d,0))
# 20 inactive cannon / nozzle visual pieces; observed bank and central head
# assembly shapes approximate. No jet operation or reconstructed hydraulics.
for i in range(4):
 for j in range(5):
  s0=80.7+i*.63;t0=-3+(j-2)*.54;x,y=TC.xy(s0,t0);z=TC.BASIN_PLANES[0]['level_rel_m']+.18;dx,dy=TC.U;beam('nozzles',(x,y,z),(x+.51*dx,y+.51*dy,z+.45),.075,9,.075)
# Bridge deck from the two mapped service bridge lanes, 35m nominal width per Ville de Paris.
bridges=[r for r in G['roads'] if r['bridge'] and r['name']=="Pont d'Iéna" and r['kind']=='service'];assert len(bridges)>=2
lanes=sorted(bridges,key=lambda r:length2(r['path_m']),reverse=True)[:2];starts=[];ends=[]
for l in lanes:
 p=sorted([l['path_m'][0],l['path_m'][-1]],key=lambda a:a[1]);starts.append(p[0]);ends.append(p[1])
a=Vector(tuple(sum(p[i] for p in starts)/2 for i in range(2)));b=Vector(tuple(sum(p[i] for p in ends)/2 for i in range(2)));L=(b-a).length;u=(b-a).normalized();side=Vector((-u.y,u.x));za=T['anchors']['south_bridge']['elevation_m']-datum+.1;zb=T['anchors']['north_bridge']['elevation_m']-datum+.1
# DTM is bare ground; the deck is an inferred linear grade above sampled approaches.
bridge_a,bridge_b,bridge_u,bridge_side=a.copy(),b.copy(),u.copy(),side.copy()
def bridge_z(x,y,_a=bridge_a,_u=bridge_u,_L=L,_za=za,_zb=zb):
 t=max(0,min(1,(Vector((x,y))-_a).dot(_u)/_L));return _za*(1-t)+_zb*t

def on_bridge(x,y,_a=bridge_a,_u=bridge_u,_side=bridge_side,_L=L):
 d=Vector((x,y))-_a;t=d.dot(_u);return -.35<=t<=_L+.35 and abs(d.dot(_side))<=17.9
ribbon('paving',a,b,35,za,zb)
for q in (-16.9,16.9):
 A1=a+side*q;B1=b+side*q;beam('limestone',(*A1,za-.42),(*B1,zb-.42),.6,4);beam('limestone',(*A1,za+.70),(*B1,zb+.70),.68,4)
# Visible five stone arches approximate from historical imagery, no structural reconstruction.
for i in range(5):
 x0=L*i/5; x1=L*(i+1)/5; span=x1-x0
 for q in (-17.1,17.1):
  for j in range(20):
   t0=j/20;t1=(j+1)/20;pa=a+u*(x0+t0*span)+side*q;pb=a+u*(x0+t1*span)+side*q
   lower0=river_z+.10+max(0,math.sin(math.pi*t0))*max(1,bridge_z(*pa)-river_z-1.0);lower1=river_z+.10+max(0,math.sin(math.pi*t1))*max(1,bridge_z(*pb)-river_z-1.0)
   batches['limestone'].add([(*pa,lower0),(*pb,lower1),(*pb,bridge_z(*pb)),(*pa,bridge_z(*pa))],[(0,1,2,3)])
 for j in (0,):
  c=a+u*x0;h=max(1,bridge_z(*c)-river_z+.6);box('limestone',(*c,river_z-.3+h/2),(2.8,35,h),(*u,0))

# Limited near-route roads as surface detail; actual widths where tagged, defaults otherwise.
route=G['route']['points_m'];connector=TC.DATA['connector']['points_m'];connector_pairs=list(zip(connector,connector[1:]));route_pairs=connector_pairs+list(zip(route,route[1:]));near_route=lambda c,dist:min(segdist(c,a,b)for a,b in route_pairs)<dist
for r in G['roads']:
 if r['bridge'] or (r['kind']=='steps' and any(r['source']==q['source']for q in STAIRS)):continue
 if r['kind'] not in ('steps','footway','path','pedestrian') and not near_route(r['path_m'][len(r['path_m'])//2],65):continue
 for a,b in zip(r['path_m'],r['path_m'][1:]):
  if not all(B[0]<=x<=B[2] and B[1]<=y<=B[3] for x,y in (a,b)) or on_bridge(*a) or on_bridge(*b):continue
  mid=((a[0]+b[0])/2,(a[1]+b[1])/2)
  if in_crop(mid) or inpoly(mid,river) or terrace_terrain_kind(mid)=='paving' or TC.stair_surface(mid) is not None or water_under(mid) is not None:continue
  k='paving' if r['kind'] in ('footway','steps','path','pedestrian') else 'road';ribbon(k,a,b,r['width_m'],ground(*a)+.055,ground(*b)+.055)

# Source-informed generalized classical-modern stone architecture. The mapped
# palace footprint already contains a repeated 1.2 m projecting pilaster rhythm
# at the inner wings; preserve these real map breaks and replace selected plain
# wall strips with actual shadowed, recessed glazed openings. No copied sculpture,
# artwork, relief, proprietary design drawings, inscription or photograph pixels.
facade_audit={'palace_mapped_wings':0,'actual_recessed_bay_count':0,'generic_context_buildings':0,'inner_edge_derived':0}
def face_strip(k,a,b,lo,hi):
 if hi-lo>.001 and (b-a).length>.001:batches[k].add([(*a,lo),(*b,lo),(*b,hi),(*a,hi)],[(0,1,2,3)])
# CP42 measured separate curved central facade openings. Existing
# sub-4m source plan edges were blank walls in the prior generic renderer.
GLZ=json.load(open(D/'palace_glazing_fit_cp42.json'));GLBY={q['source_piece_id']:q for q in GLZ['facades']}
GLASS_NAMES=[]
for side42 in ('right','left'):
 for kind42,mat42 in [('glass','window'),('frame','window_frame'),('reveal','palace_shadow')]:
  key42='cp42_'+side42+'_'+kind42;batches[key42]=Batch(key42,mats[mat42]);GLASS_NAMES.append(key42)
glazing_actual=[]
def palace_wing(f,p,z,h,roof_heights=None):
 facade_audit['palace_mapped_wings']+=1;roof=z+h;poly('roof',p,roof_heights if roof_heights is not None else [roof]*len(p))
 for edge_ix,(a0,b0) in enumerate(zip(p,p[1:]+p[:1])):
  a,b=Vector(a0),Vector(b0);d=b-a;L=d.length
  if L<.01:continue
  d.normalize();n=Vector((d.y,-d.x));mid=(a+b)/2
  if inpoly(tuple(mid+n*.4),p):n=-n
  station,cross=TC.station(mid);toward_axis=(-TC.V[0],-TC.V[1]) if cross>0 else TC.V
  inner=abs(cross)<40 and abs(d.dot(Vector(TC.U)))>.85 and L>=3.1
  garden=n.dot(Vector(TC.U))>.15 and L>=4 and not (abs(cross)<35 and station>28)
  # No invented exact bay counts: OSM breaks constrain inner wings; generic
  # proportions approximate the visible vertical glazing/pilaster relationship.
  bayn=(1 if inner else max(1,round(L/5.3))) if inner or garden else 0
  foot=max(z+.6,max(ground(*a),ground(*b))+.75);top=roof-3.7
  if top-foot<5:bayn=0
  source_opening=GLBY.get(f.get('source_id'))
  if source_opening and edge_ix in source_opening['source_selected_segments']:
   # Replace actual outer wall faces, not paint glass over opaque wall.
   side=source_opening['side'];gl='cp42_'+side+'_glass';fr='cp42_'+side+'_frame';rv='cp42_'+side+'_reveal'
   foot=source_opening['modeled_sill_rel_m'];top=source_opening['modeled_lintel_rel_m']
   assert z<foot<top<roof
   r1=a-Vector(TC.U)*source_opening['modeled_recess_depth_m'];r2=b-Vector(TC.U)*source_opening['modeled_recess_depth_m']
   face_strip('palace_stone',a,b,z,foot);face_strip('palace_stone',a,b,top,roof)
   face_strip(gl,r1,r2,foot,top)
   ids=source_opening['source_selected_segments']
   if edge_ix==ids[0]:face_strip(rv,a,r1,foot,top)
   if edge_ix==ids[-1]:face_strip(rv,r2,b,foot,top)
   for zz in (foot,top):
    batches[rv].add([(*a,zz),(*b,zz),(*r2,zz),(*r1,zz)],[(0,1,2,3)])
   # Continuous pane edges and original approximate 8-row framed glazing;
   # source photos confirm tall dark mullions, not exact subdivision count.
   vertical=[r1]
   if edge_ix==ids[-1]:vertical.append(r2)
   for q0 in vertical:
    q0=q0+Vector(TC.U)*.035;box(fr,(*q0,(foot+top)*.5),(.085,.105,top-foot),(*d,0))
   for row42 in range(9):
    zz=foot+(top-foot)*row42/8.;cc=(r1+r2)/2+Vector(TC.U)*.035
    box(fr,(*cc,zz),(L,.085,.085),(*d,0))
   glazing_actual.append({'side':side,'source_piece':f['source_id'],'source_segment':edge_ix,'arc_m':L,'sill_rel_m':foot,'lintel_rel_m':top,'outer_wall_cut':True})
  elif not bayn:face_strip('palace_stone',a,b,z,roof)
  else:
   span=L/bayn;glasswidth=min(2.60,span*.63);face_strip('palace_stone',a,b,z,foot);face_strip('palace_stone',a,b,top,roof)
   for j in range(bayn):
    p0=a+d*(j*span);p1=p0+d*(span-glasswidth)*.5;p2=p1+d*glasswidth;p3=p0+d*span
    face_strip('palace_stone',p0,p1,foot,top);face_strip('palace_stone',p2,p3,foot,top)
    r1=p1-n*.46;r2=p2-n*.46
    face_strip('palace_shadow',p1,r1,foot,top);face_strip('palace_shadow',r2,p2,foot,top)
    # Recessed surface behind actual hole, frame divided into real 3D panes.
    face_strip('window',r1,r2,foot,top)
    box('palace_stone',(*(p1-n*.14+d*glasswidth*.5),foot-.10),(glasswidth+.26,.46,.22),(*d,0))
    box('palace_stone',(*(p1-n*.14+d*glasswidth*.5),top+.11),(glasswidth+.22,.46,.22),(*d,0))
    for q in (0,.5,1):
     c=r1+d*glasswidth*q+n*.028
     box('window_frame',(*c,(foot+top)*.5),(.087,.085,top-foot),(*d,0))
    for row in range(1,8):
     zz=foot+(top-foot)*row/8;c=(r1+r2)/2+n*.028;box('window_frame',(*c,zz),(glasswidth,.075,.093),(*d,0))
    facade_audit['actual_recessed_bay_count']+=1
    if inner:facade_audit['inner_edge_derived']+=1
  # Continuous restrained stone cornice, base and top ledge; slight relief.
  for zz,hh,depth in ((roof-.54,.55,.33),(roof-1.35,.24,.25),(z+1.15,.28,.24)):
   c=mid+n*depth*.27;box('palace_stone',(*c,zz),(L+.04,depth,hh),(*d,0))
for f in G['buildings']:
 p=f['ring_m'];c=(sum(q[0]for q in p)/len(p),sum(q[1]for q in p)/len(p));z=min(ground(x,y) for x,y in p)-.15;h=f['height_m'];palace=f['name']=='Palais de Chaillot'
 if palace:continue # old guessed single-roof wing replaced by actual four qualified source pieces
 record=REG.get(f['source'])
 if record:
  eave=record['source_eave_rel_m']
  if 2.5<=eave-z<=60:
   CF.build_context(record,p,z,eave,VISIBLE.get(f['source'],[]),CAMPOS,batches,poly,face_strip,inpoly,box,beam,context_audit)
   continue
  context_audit['invalid_eave_candidates']+=1
 extrude(p,h,z,'wall','roof')
 if not near_route(c,65):continue
 facade_audit['generic_context_buildings']+=1
 for a,b in zip(p,p[1:]+p[:1]):
  d=Vector((b[0]-a[0],b[1]-a[1]));l=d.length
  if l<4:continue
  d.normalize();normal=Vector((d.y,-d.x));mid=Vector(a)+d*l/2
  if inpoly(tuple(mid+normal*.4),p):normal=-normal
  n=max(1,int(l/3.2));floor=max(1,min(8,int((h-1)/3.35)))
  for j in range(n):
   xy=Vector(a)+d*(j+.5)*l/n+normal*.07
   for m in range(floor):
    zz=z+2.1+3.2*m
    if zz+1.2>=z+h:continue
    box('window',(*xy,zz),(1.45,.15,2.15),(*d,0))
  pa=Vector(a)+normal*.06;pb=Vector(b)+normal*.06;beam('stone_light',(*pa,z+h-.48),(*pb,z+h-.48),.26,4)

# Actual source eave polygons and Z for the two palace wings. Walls between
# measured eaves and their recorded minimum ground are inferred visual envelopes.
for r in ROOFS['measured_roof_pieces']:
 for ring in r['roof_rings_xyz_m']:
  p=[q[:2]for q in ring];zz=[q[2]for q in ring];z=r['source_ground_min_rel_m'];h=statistics.median(zz)-z
  palace_wing(r,p,z,h,roof_heights=zz)
facade_audit['actual_source_roof_pieces']=len(ROOFS['measured_roof_pieces'])

# CP40: localized right pavilion roof tier mass above the existing surveyed
# source envelope. Three source-supported edges and conservative far width
# inferred from independent open aerial; no left mirror, no sculpture.
PALR=json.load(open(D/'right_palace_roof_fit_cp40.json'))
ROOF_NAMES=[]
for name0 in ('base_side','base_front','upper_deck','upper_rim'):
 key='cp40_right_roof_'+name0;wallkey='cp40_right_wall_'+name0
 batches[key]=Batch(key,mats['palace_stone'] if name0=='upper_rim'else mats['roof'])
 batches[wallkey]=Batch(wallkey,mats['palace_stone'])
 ROOF_NAMES.extend([key,wallkey])
def tier_z(co,xy):
 a,c=TC.station(xy);return co[0]+co[1]*(a+42)+co[2]*(c-40)
def tier_mass(name0,p,top,base):
 k='cp40_right_roof_'+name0;w='cp40_right_wall_'+name0
 topz=[tier_z(top,q)for q in p]
 low=[base(q)if callable(base)else base for q in p]
 assert all(a>b for a,b in zip(topz,low)),name0
 n=len(p);batches[w].add([(*q,z)for q,z in zip(p,low)]+[(*q,z)for q,z in zip(p,topz)],[(i,(i+1)%n,(i+1)%n+n,i+n)for i in range(n)])
 poly(k,p,topz)
oldz=PALR['old_flat_roof_rel_m']-.015
sideco=PALR['base_side_grade']['coeff_z_at_s_minus42_c40'];frontco=PALR['base_front_grade']['coeff_z_at_s_minus42_c40'];deckco=PALR['upper_deck']['coeff_z_at_s_minus42_c40'];rimco=PALR['upper_rim']['coeff_z_at_s_minus42_c40']
tier_mass('base_side',PALR['base_side_ring_xy_m'],sideco,oldz)
tier_mass('base_front',PALR['base_main_ring_xy_m'],frontco,oldz)
# Cap mass starts below both inferred lower terrace planes, hidden inside
# them; exact observed high cap silhouette is separate from lower deck.
tier_mass('upper_deck',PALR['upper_cap_ring_xy_m'],deckco,lambda q:min(tier_z(sideco,q),tier_z(frontco,q))-.025)
# Only three directly observed perimeter sides. Far cross-max side omitted
# from the raised rim; no precise unobserved parapet or roof machinery.
sa,ca,sb,cb=PALR['upper_cap_bounds_sc_m'];w=PALR['modeled_parapet_width_m']
rr=[(sa,ca),(sb,ca),(sb,cb),(sb-w,cb),(sb-w,ca+w),(sa+w,ca+w),(sa+w,cb),(sa,cb)]
tier_mass('upper_rim',[TC.xy(*q)for q in rr],rimco,lambda q:tier_z(deckco,q)-.015)
# Eiffel Tower silhouette. Four lower leg trusses and connected upper shaft.
# 125 m square / 57,115,276,330 m source facts; interpolated profiles, trusses and
# antenna detail are visual estimates from public-domain 1887 elevation, not an engineering CAD model.
SQ=math.sqrt(.5);TANGLE=math.pi/4
def tower(x,y,z):return (x*SQ-y*SQ,x*SQ+y*SQ,z)
def twbeam(k,a,b,r,sides=4,r2=None):beam(k,tower(*a),tower(*b),r,sides,r2)
profile=[(0,54.5,8.),(12,49.2,7.),(24,44.0,6.2),(36,39.3,5.7),(48,33.9,5),(57,29.4,4.6),(68,27.0,4.2),(80,23.7,3.9),(94,20.0,3.6),(107,16.8,3.4),(115,15.2,3.2)]
for sx in (-1,1):
 for sy in (-1,1):
  # Ground foot block and four tapered strut posts per leg.
  c=tower(sx*54.5,sy*54.5,-.52);box('limestone',c,(16.6,16.6,1.35),(.7071,.7071,0))
  def leg(z,c,r):return [(sx*c+dx*r,sy*c+dy*r,z) for dx,dy in ((-1,-1),(1,-1),(1,1),(-1,1))]
  for (z,c,r),(zz,cc,rr) in zip(profile,profile[1:]):
   low,up=leg(z,c,r),leg(zz,cc,rr);th=1.04-(z/115)*.43
   for i in range(4):
    j=(i+1)%4;twbeam('iron',low[i],up[i],th,4);twbeam('iron',low[i],low[j],th*.62,4);twbeam('iron_dark',low[i],up[j],th*.54,4);twbeam('iron',low[j],up[i],th*.54,4)
    a=tuple((lo+hi)/2 for lo,hi in zip(low[i],up[i]));b=tuple((lo+hi)/2 for lo,hi in zip(low[j],up[j]));twbeam('iron',a,b,th*.30,4)
upper=[(115,18.4),(125,16.6),(137,14.8),(152,13.1),(167,11.8),(182,10.5),(197,9.5),(212,8.5),(227,7.7),(242,6.9),(257,6.5),(270,6.2),(276,6.2),(287,5.8),(300,2.2)]
for (z,r),(zz,rr) in zip(upper,upper[1:]):
 low=[(dx*r,dy*r,z)for dx,dy in ((-1,-1),(1,-1),(1,1),(-1,1))];up=[(dx*rr,dy*rr,zz)for dx,dy in ((-1,-1),(1,-1),(1,1),(-1,1))];th=max(.27,.80-(z-115)/400)
 for i in range(4):
  j=(i+1)%4;twbeam('iron',low[i],up[i],th,4);twbeam('iron',low[i],low[j],th*.64,4);twbeam('iron_dark',low[i],up[j],th*.54,4);twbeam('iron',low[j],up[i],th*.54,4)
  a=tuple((lo+hi)/2 for lo,hi in zip(low[i],up[i]));b=tuple((lo+hi)/2 for lo,hi in zip(low[j],up[j]));twbeam('iron',a,b,th*.29,4)
# Four inward decorative arch profiles beneath first platform, visibly separate from truss legs.
for angle in range(4):
 def arch(x,y,z):
  ang=angle*math.pi/2;return (x*math.cos(ang)-y*math.sin(ang),x*math.sin(ang)+y*math.cos(ang),z)
 prev=None
 for j in range(31):
  q=-1+2*j/30;x=42*q;z=7+35*math.sqrt(max(0,1-q*q));y=45-9*(z/42);p=arch(x,y,z)
  p2=arch(x*.97,y,z+3.1)
  if prev:twbeam('iron',prev,p,.93,4);twbeam('iron',prev2,p2,.78,4);twbeam('iron_dark',prev,p2,.35,4)
  twbeam('iron',p,p2,.3,4)
  if j%3==0:twbeam('iron_dark',p2,arch(x*.94,y, min(57,z+6.8)),.40,4)
  prev=p;prev2=p2
for z,w,hh in ((57,68.93,3.2),(115,40.17,3.),(276,16.59,2.4),(287,12,2.0)):
 u=Vector((.7071,.7071,0));c=(0,0,z-hh/2);box('iron',c,(w,w,hh),u);box('iron_dark',(0,0,z+.16),(w+1,w+1,.35),u)
 for k in range(4):
  aa=k*math.pi/2
  def rotate(x,y,z):return tower(x*math.cos(aa)-y*math.sin(aa),x*math.sin(aa)+y*math.cos(aa),z)
  for j in range(max(4,int(w/2.1))):
   x=-w/2+j*w/max(4,int(w/2.1));twbeam('iron',rotate(x,w/2,z),rotate(x,w/2,z+1.25),.085,6)
  twbeam('iron',rotate(-w/2,w/2,z+1.25),rotate(w/2,w/2,z+1.25),.12,6)
  if z==57:
   # Visible modern first-floor band: glass panes, pillars, iron lower decoration.
   pa=rotate(-w/2+2,w/2-1.7,z+.7);pb=rotate(w/2-2,w/2-1.7,z+.7);q1=rotate(w/2-2,w/2-1.7,z+3.2);q2=rotate(-w/2+2,w/2-1.7,z+3.2);batches['glass'].add([pa,pb,q1,q2],[(0,1,2,3)])
   for j in range(24):
    x=-w/2+2+j*(w-4)/23;twbeam('iron',rotate(x,w/2-1.64,z+.6),rotate(x,w/2-1.64,z+3.3),.16,4)
   twbeam('iron',q1,q2,.22,4)
# Antenna visual approximation: current 330m overall height.
twbeam('iron',(0,0,298),(0,0,326),.65,8,.25);twbeam('iron_dark',(0,0,326),(0,0,330),.22,8,.08)

# Plausible trees at actual OSM point positions; no claims of exact species/canopies.
# Mesh aggregation keeps resource use bounded. Near-route trees receive multiple irregular canopy ellipsoids.
def blob(k,c,r,segments=7,rings=4):
 x,y,z=c;rx,ry,rz=r;vs=[(x,y,z-rz)];
 for j in range(1,rings):
  a=-math.pi/2+math.pi*j/rings
  for i in range(segments):
   b=i*2*math.pi/segments;rr=1+random.uniform(-.13,.13);vs.append((x+rx*math.cos(a)*math.cos(b)*rr,y+ry*math.cos(a)*math.sin(b)*rr,z+rz*math.sin(a)))
 vs.append((x,y,z+rz));fs=[(0,1+i,1+(i+1)%segments)for i in range(segments)]
 for j in range(rings-2):
  for i in range(segments):a=1+j*segments+i;b=1+j*segments+(i+1)%segments;fs.append((a,b,b+segments,a+segments))
 end=len(vs)-1;idx=1+(rings-2)*segments;fs += [(idx+i,end,idx+(i+1)%segments)for i in range(segments)];batches[k].add(vs,fs)
# Near-garden trees use real mapped positions, taller source-tagged heights, paired
# branch hierarchy and irregular leaf clusters. Individual vegetation shapes are
# original visual interpretation, not exact surveyed trees. Distant crowns remain LOD.
foliage_audit={'detailed_mapped_trees':0,'leaf_meshes':0,'secondary_branches':0}
def leaf(k,c,r,rng):
 c=Vector(c);q=Vector((rng.uniform(-1,1),rng.uniform(-1,1),rng.uniform(-.8,.8)))
 if q.length<.001:q=Vector((0,1,0))
 q.normalize();w=q.cross(Vector((rng.uniform(-.4,.4),rng.uniform(-.4,.4),1)))
 if w.length<.01:w=q.cross(Vector((1,0,0)))
 w.normalize();n=q.cross(w).normalized();a=r*rng.uniform(.72,1.1);b=a*rng.uniform(.48,.72)
 vs=[c-q*a,c-q*a*.30+w*b,c+q*a*.46+w*b*.75,c+q*a,c+q*a*.46-w*b*.75,c-q*a*.30-w*b,c+n*a*.15]
 batches[k].add(vs,[(j,(j+1)%6,6)for j in range(6)])
 foliage_audit['leaf_meshes']+=1
def detailed_tree(t,x,y,z,h,k):
 rng=random.Random(int(float(t['source'].split('/')[-1])));r=h*.235;root=Vector((x,y,z+h*.30))
 tip=Vector((x+rng.uniform(-.16,.16)*r,y+rng.uniform(-.16,.16)*r,z+h*.86))
 beam('trunk',root,tip,max(.12,h*.021),8,max(.024,h*.004))
 for j in range(11):
  a=j*2.39996+rng.uniform(-.2,.2);frac=.31+.045*j;c=Vector((x+math.cos(a)*r*.10,y+math.sin(a)*r*.10,z+h*frac));reach=r*rng.uniform(.56,.91)*(1-.035*j)
  p=c+Vector((math.cos(a)*reach,math.sin(a)*reach,h*rng.uniform(.16,.28)))
  beam('trunk',c,p,max(.035,h*.011*(1-.035*j)),6,max(.012,h*.0029))
  for j2 in range(4):
   aa=a+(j2-1.5)*.54;pp=p+Vector((math.cos(aa)*r*.25,math.sin(aa)*r*.25,rng.uniform(-.03,.18)*h));beam('trunk',p,pp,max(.012,h*.0037),5,.008);foliage_audit['secondary_branches']+=1
   rad=max(.25,r*.32);k0='leaf'+str(rng.randrange(4));blob(k0,pp,(rad*.58,rad*.63,rad*.66),8,5)
   for j3 in range(48):
    zz=rng.uniform(-1,1);ang=rng.uniform(0,math.tau);rho=rng.uniform(.38,1.05);x0=math.sqrt(max(0,1-zz*zz))*math.cos(ang);y0=math.sqrt(max(0,1-zz*zz))*math.sin(ang)
    cc=pp+Vector((x0*rad*rho,y0*rad*rho,zz*rad*.88*rho));leaf('detail_leaf'+str(rng.randrange(4)),cc,min(.20,max(.08,h*.011)),rng)
 foliage_audit['detailed_mapped_trees']+=1
# Only the closest 26 mapped centers to the 206 m connector receive this expensive LOD.
# Bounded branch foliage makes the pilot comparable and leaves future scenes streamable.
detail_ids={q['source']for q in sorted(G['trees'],key=lambda t:min(segdist(t['xy_m'],a,b)for a,b in connector_pairs))[:26]}
YRECS=json.load(open(D/'mapped_fountain_yews_cp15.json'))['trees']
YSOURCES={r['source'] for r in YRECS}
def existing_mapped_tree(t):
  if in_original_crop(t['xy_m']):return
  x,y=t['xy_m'];h=t['height_m']*(random.uniform(.72,1.28) if t['height_basis'].startswith('provisional') else 1);z=ground(x,y)
  if inpoly((x,y),river):return
  beam('trunk',(x,y,z),(x,y,z+h*.68),max(.12,h*.026),5,max(.045,h*.009))
  near=near_route((x,y),32);k='leaf'+str(random.randrange(4));r=h*.24
  if t['source']in detail_ids:
   detailed_tree(t,x,y,z,h,k);return
  if near:
   for j in range(5):
    ang=j*2*math.pi/5+random.random()*.3;cx=x+math.cos(ang)*r*.43;cy=y+math.sin(ang)*r*.43;cz=z+h*.65+random.uniform(-.3,.3)*r;blob(k,(cx,cy,cz),(r*.8,r*.8,r*.93),8,4)
   blob(k,(x,y,z+h*.81),(r*.8,r*.77,r*.82),8,4)
  else:blob(k,(x,y,z+h*.71),(r,r*.86,r*1.17),6,3)

PREG=json.load(open(F/'plane_context_selection_cp31.json'));PSEL={q['osm_id']:q for q in PREG['records']};plane_audit={'qualified_source_count':len(PSEL),'actual_replacements':[],'unsupported_ground_preserved':[],'source_quantity_basis':'Municipal height m and circumference cm; assumed conventional 1.3m radius section, original form and foliage only inferred. Exact current terrain support ray used, no floating trunks or scaled ellipsoids.'}
PA=json.load(open(F/'measured_paulownia_anchors_cp34.json'));PASEL={q['osm_id']:q for q in PA['records']};PAX=np.load(D/'measured_paulownia_anchors_cp34.npz')['anchors_xyz_m']
pa_audit={'actual_replacements':[],'unsupported_ground_preserved':[],'limits':'Only actual CP33 uniquely matched synthetic trees; prior CP31 tree replacements and all other RNG/geometry remain unchanged.'}
assert not(set(PASEL)&set(PSEL))
for t in G['trees']:
 if t['source'] in PASEL:
  q=PASEL[t['source']];x,y=q['osm_xy_m'];hit,loc,_,_=terrain.ray_cast(Vector((x,y,140)),Vector((0,0,-1)),distance=300)
  if hit and abs(loc.z-q['source_ground_z_m'])<.45:
   before={k:(len(v.v),len(v.f))for k,v in batches.items()};existing_mapped_tree(t)
   for k,(v,f)in before.items():del batches[k].v[v:];del batches[k].f[f:]
   a=q['source_anchor_start'];pa_audit['actual_replacements'].append(PAUL.draw_tree(q,PAX[a:a+q['source_anchor_count']],float(loc.z),batches,beam))
  else:pa_audit['unsupported_ground_preserved'].append(t['source']);existing_mapped_tree(t)
 elif t['source'] in PSEL:
  q=PSEL[t['source']];x,y=q['osm_xy_m']
  hit,loc,_,_=terrain.ray_cast(Vector((x,y,140)),Vector((0,0,-1)),distance=300)
  if hit:
   # Consume prior RNG without retaining old tree geometry. Preserve all other
   # random appearance, including every unselected tree.
   before={k:(len(v.v),len(v.f))for k,v in batches.items()};existing_mapped_tree(t)
   for k,(v,f)in before.items():del batches[k].v[v:];del batches[k].f[f:]
   plane_audit['actual_replacements'].append(PLANE.draw_tree(q,float(loc.z),batches,beam))
  else:
   plane_audit['unsupported_ground_preserved'].append(t['source']);existing_mapped_tree(t)
 elif t['source'] in YSOURCES:
  # Consume unchanged baseline RNG while rolling back only this tree's vertices.
  before={k:(len(v.v),len(v.f)) for k,v in batches.items()}
  existing_mapped_tree(t)
  for k,(v,f) in before.items():
   del batches[k].v[v:];del batches[k].f[f:]
 else:
  existing_mapped_tree(t)

# Municipal trees in measured crop: actual recorded species, trunk circumference
# and approximate canopy envelope supported by 2023 classified returns.
def fan_palm(r,x,y,z,h,k):
 rng=random.Random(int(r['idbase']));rr=max(.035,min(.28,r['inventory_trunk_circumference_cm']/(200*math.pi)));cx=x;cy=y;top=z+h*.84
 beam('trunk',(x,y,z),(cx,cy,top),rr,10,rr*.78)
 R=max(.6,min(2.6,max(r.get('measured_horizontal_radii_m',[h*.26,h*.26]))));count=12
 for j in range(count):
  a=j*math.tau/count+rng.uniform(-.16,.16);u=Vector((math.cos(a),math.sin(a),0));v=Vector((-u.y,u.x,0));p=Vector((cx,cy,top));q=p+u*R*.56+Vector((0,0,R*.14-rng.uniform(0,.15)))
  beam('leaf1',p,q,.019,4,.009);center=q
  for w in range(9):
   angle=(w-4)*.125;d=(u*math.cos(angle)+v*math.sin(angle));tip=center+d*(R*.75)+Vector((0,0,-R*(.12+.03*abs(w-4))));mid=(center+tip)/2+Vector((0,0,R*.14));offset=v*(.055+R*.035)
   batches['detail_leaf'+str(j%4)].add([center,mid-offset,tip,mid+offset],[(0,1,2),(0,2,3)])
foliage_audit['municipal_source_trees']=0;foliage_audit['qualified_measured_canopies']=VEG['qualified_measured_canopies'];foliage_audit['unassigned_observed_voxels']=VEG['unassigned_source_voxel_count']
for r in VEG['trees']:
 x,y=r['xy_m'];z=measured_surface(x,y)
 if z is None:z=r['ground_z_from_nearest_classified_points_m']
 h=r['inventory_height_m'];genus=r['genus'];rng=random.Random(int(r['idbase']));rad=max(.04,r['inventory_trunk_circumference_cm']/(200*math.pi));k='leaf'+str(rng.randrange(4));foliage_audit['municipal_source_trees']+=1
 if genus=='Trachycarpus':fan_palm(r,x,y,z,h,k);continue
 if r['canopy_qualified']:
  lo,hi=map(Vector,r['canopy_measured_05_95_bbox_m']);center=(lo+hi)/2;radius=(hi-lo)/2
 else:
  center=Vector((x,y,z+h*.78));radius=Vector((h*.22,h*.22,h*.30))
 beam('trunk',(x,y,z),tuple(center),rad,9,max(.02,rad*.22))
 if genus=='Sequoia':
  for j in range(9):
   t=j/8;cz=center.z-radius.z*.88+t*radius.z*1.80;w=max(.12,1-t*.84);blob(k,(center.x,center.y,cz),(radius.x*w,radius.y*w,radius.z*.22),10,6)
 else:
  for j in range(8):
   a=j*math.tau/8;pos=center+Vector((math.cos(a)*radius.x*.45,math.sin(a)*radius.y*.45,rng.uniform(-.18,.20)*radius.z));branchbase=Vector((x,y,z+h*.35));beam('trunk',branchbase,pos,max(.02,rad*.20),6,.012);blob('leaf'+str(rng.randrange(4)),pos,(radius.x*.52,radius.y*.52,radius.z*.76),10,6)
  blob(k,center,(radius.x*.63,radius.y*.63,radius.z*.85),12,6)
# Unassigned high-vegetation occupied voxel envelopes: no synthetic crown position,
# no extrapolated unseen complete trees. Mesh ellipsoids remain visual analogues.
# Actual class5 source occupancy retained. Independent ortho, municipal
# near-level survey and mapped basin show no corresponding tall vegetation.
# Only this disputed visual representation is omitted by default; original
# source leaves can be inspected with --show-unassigned-source-cluster.
CLUSTER=json.load(open(F/'central_cluster_semantic_cp22.json'));omit=set(CLUSTER['retained_source_voxel_indices'])
foliage_audit['uncertain_source_cluster_visual_omitted']=0
for ix,q in enumerate(VEG['unassigned_source_voxels']):
 c=Vector(q['center']);r=.26 if q['support']<=3 else .34;k='leaf'+str(int(abs(c.x*31+c.y*29))%4)
 if ix in omit and not A.show_unassigned_source_cluster:
  # Preserve exact baseline RNG sequence and unaffected vegetation.
  before=(len(batches[k].v),len(batches[k].f));blob(k,c,(r,r,r*.85),7,4)
  del batches[k].v[before[0]:];del batches[k].f[before[1]:]
  foliage_audit['uncertain_source_cluster_visual_omitted']+=1
 else:blob(k,c,(r,r,r*.85),7,4)
foliage_audit['uncertain_cluster_source_voxel_count']=len(omit)
foliage_audit['uncertain_cluster_semantic_limits']=CLUSTER['scope']
# Exact mapped 2m yew points; foliage shape only inferred from city source
# and documentary photo, no measured canopy. Keep separate source floor status.
yew_audit={'mapped_yew_count':0,'mapped_yew_modeled_needles':0,'source_supported_ground_bases':sum('actual' in q['ground_basis'] and 'unmeasured' not in q['ground_basis'] for q in YRECS),'ground_basis':[q['ground_basis'] for q in YRECS]}
for q in YRECS:YEW.draw_mapped_yew(q,batches,beam,yew_audit)
objects=[]
for k,batch in batches.items():
 o=batch.obj()
 if o:
  if k.startswith(('plane_spray_cp31_','paulownia_spray_cp34_')):
   uv=o.data.uv_layers.new(name='Spray UV');corners=[(0,0),(1,0),(1,1),(0,1)]
   for f in o.data.polygons:
    assert len(f.loop_indices)==4
    for j,li in enumerate(f.loop_indices):uv.data[li].uv=corners[j]
  objects.append(o)
assert len(plane_audit['actual_replacements'])+len(plane_audit['unsupported_ground_preserved'])==len(PSEL)
plane_audit['actual_cards']=sum(q['cards']for q in plane_audit['actual_replacements']);plane_audit['actual_woody_segments']=sum(q['woody_segments']for q in plane_audit['actual_replacements'])
# Isolated daylight test: same geometry, material bindings, cameras and
# coherent CP10 crowns. Let native physical sky disc supply direct illumination,
# eliminating the CP11 under-powered artificial sun and avoiding double suns.
DL=json.load(open(F/'daylight_reference_cp11.json'));SOL=DL['sources']['forward_train']['solar']
s.view_settings.exposure=-.70
s.world.use_nodes=True;nodes=s.world.node_tree.nodes
sky=nodes.new('ShaderNodeTexSky');sky.sky_type='NISHITA';sky.sun_disc=True;sky.sun_intensity=1.;sky.sun_size=math.radians(.53)
sky.sun_elevation=math.radians(SOL['elevation_deg']);sky.sun_rotation=SOL['blender_nishita_sun_rotation_rad']
sky.altitude=.05;sky.air_density=1.;sky.dust_density=.65;sky.ozone_density=1.2
s.world.node_tree.links.new(sky.outputs['Color'],nodes.get('Background').inputs['Color']);nodes.get('Background').inputs['Strength'].default_value=.35
# Camera anchors: fixed prior CP1/2 eye-height comparison plus lower physical
# connector views derived from mapped edges (not post-hoc chosen from attractive renders).
bpy.context.view_layer.update()
stepobj=bpy.data.objects['terrace_treads']
def support(x,y):
 # Actual static downward raycasts across inferred terrain and tread geometry;
 # support excludes building roofs/canopies and decorative road overlay.
 origins=Vector((x,y,140));hitlist=[]
 for o in (terrain,stepobj):
  h,p,n,f=o.ray_cast(origins,Vector((0,0,-1)),distance=300)
  if h:hitlist.append((float(p.z),o.name))
 return max(hitlist,default=(None,None))
def probe(x,y,z):
 deps=bpy.context.evaluated_depsgraph_get();hits=[]
 for elev in (.25,.95,1.65):
  orig=Vector((x,y,z+elev))
  for a in range(8):
   angle=a*math.tau/8;direction=Vector((math.cos(angle),math.sin(angle),0))
   h,p,n,idx,o,matrix=s.ray_cast(deps,orig,direction,distance=.24)
   if h:hits.append({'height_m':elev,'heading_deg':a*45,'object':o.name,'distance_m':float((p-orig).length)})
 return hits
anc=T['anchors'];campos=tuple(anc['trocadero']['xy_m'])
cameras={'trocadero':(campos,anc['trocadero']['elevation_m']-datum,(0,0,125),30), 'trocadero_actual':(campos,ground(*campos),(0,0,125),30), 'bridge':(tuple((bridge_a+bridge_b)/2),bridge_z(*((bridge_a+bridge_b)/2)),(0,0,116),22), 'tower_approach':((-62,58),ground(-62,58),(0,0,135),17)}
def interpolate(a,b,t):return tuple(x+(y-x)*t for x,y in zip(a,b))
for name,edge,t,target_lens in [('stair_mid',5,.43,27),('lower_a',9,.28,27),('lower_b',9,.72,27)]:
 xy=interpolate(connector[edge],connector[edge+1],t);z,kind=support(*xy)
 if z is None:z=ground(*xy)
 # Tower azimuth primarily horizontal for pedestrian viewpoint; uppermost tip may
 # leave frame, reflecting normal walking gaze rather than forced postcard.
 target=(0,0,53) if name!='stair_mid' else (connector[6][0],connector[6][1],z-1.2)
 cameras[name]=(xy,z,target,target_lens)
# New normal walking eye on existing mapped 114m fountain-side route edge.
# Position declared before rendering; both matched lower views unchanged.
fq=interpolate(route[6],route[7],.50);fz,fkind=support(*fq)
assert fz is not None,'new fountain-side camera requires actual support'
ft=TC.xy(183,-3);cameras['fountain_side']=(fq,fz,(*ft,7.8),27)
# Reverse view of the palace from the second, translated lower camera position.
xy,z,_,lens=cameras['lower_b'];cameras['palace_reverse']=(xy,z,(-431,447,25),24)
# Combined quality verification: lower_a translated +2.0m on the same mapped connector.
la,lb=connector[9],connector[10];dd=math.dist(la,lb);t2=.28+2./dd
assert 0<t2<1
xy2=interpolate(la,lb,t2);z2,k2=support(*xy2)
assert z2 is not None and abs(math.dist(xy2,cameras['lower_a'][0])-2.)<1e-6
cameras['lower_a_translate2m']=(xy2,z2,cameras['lower_a'][2],cameras['lower_a'][3])
# Two predeclared normal-eye source-route views of the right pavilion.
# Baseline uses exactly CP41 geometry by hiding only CP40 objects at render.
cp40a,cp40b=route[6],route[7];d40=math.dist(cp40a,cp40b)
target40=(*TC.xy(-42.,43.),42.)
for name40,tt40 in [('right_palace_roof',.13),('right_palace_roof_translate2m',.13+2./d40)]:
 xy40=interpolate(cp40a,cp40b,tt40);zz40,kind40=support(*xy40);assert zz40 is not None
 cameras[name40]=(xy40,zz40,target40,32)
assert abs(math.dist(cameras['right_palace_roof'][0],cameras['right_palace_roof_translate2m'][0])-2)<1e-6
# New wider normal-eye source route view of both independently defined
# pavilion front openings. Right-specific camera remains exact CP40 pair.
xy42=interpolate(route[6],route[7],.50);z42,k42=support(*xy42);assert z42 is not None
t42=(*TC.xy(-35.,-2.5),35.)
cameras['palace_glazing_center']=(xy42,z42,t42,24)
checks=[]
for name,(xy,z,target,lens)in cameras.items():
 c=bpy.data.cameras.new(name);c.lens=lens;c.clip_end=3200;o=bpy.data.objects.new('AUDIT '+name,c);bpy.context.collection.objects.link(o);o.location=(*xy,z+1.65);o.rotation_euler=(Vector(target)-o.location).to_track_quat('-Z','Y').to_euler();checks.append({'name':name,'position_m':list(o.location),'target_m':target,'eye_height_m':1.65,'lens_mm':lens,'ground_basis':'fixed prior CP2 camera anchor for matched comparison' if name=='trocadero' else 'inferred bridge grade' if name=='bridge' else 'actual terrain or tread support ray'});
 if name==A.camera:s.camera=o
assert s.camera
bpy.context.view_layer.update()
for check in checks:
 x,y,z=check['position_m'];hit,loc,normal,face=terrain.ray_cast(Vector((x,y,150)),Vector((0,0,-1)),distance=300)
 if hit:check['terrain_ray_ground_m']=loc.z;check['eye_clearance_above_terrain_m']=z-loc.z
 if check['name']=='trocadero_actual':assert hit and abs(z-loc.z-1.65)<.08,check
 if check['name'] in ('stair_mid','lower_a','lower_b','palace_reverse','trocadero','trocadero_actual','fountain_side','lower_a_translate2m','right_palace_roof','right_palace_roof_translate2m','palace_glazing_center'):
  gz,kind=support(x,y);check['actual_support_object']=kind;check['actual_support_m']=gz;check['eye_clearance_above_support_m']=z-gz if gz is not None else None
  check['body_radius_24cm_probe_hits']=probe(x,y,z-1.65)
  if check['name']=='lower_a_translate2m':assert abs(check['eye_clearance_above_support_m']-1.65)<.04 and not check['body_radius_24cm_probe_hits'],check
# Static connector support sampling. It is not avatar navigation: any marked
# obstruction or excessive relative grade is reported separately rather than hidden.
samples=[];path_total=0
for a,b in connector_pairs:
 L=math.dist(a,b);n=max(1,math.ceil(L/.5))
 for i in range(n):
  xy=interpolate(a,b,i/n);z,kind=support(*xy)
  samples.append((path_total+i/n*L,xy,z,kind))
 path_total+=L
xy=connector[-1];z,kind=support(*xy);samples.append((path_total,tuple(xy),z,kind))
steps=[abs(b[2]-a[2])for a,b in zip(samples,samples[1:])if a[2]is not None and b[2]is not None]
connector_support={'samples':len(samples),'supported':sum(q[2]is not None for q in samples),'max_adjacent_change_m':max(steps)if steps else None,'changes_gt_.30m':sum(q>.30 for q in steps),'probe_limit':'Support samples in terrain/tread meshes only, no continuous character collision or certified stair grade.'}
# Actual Blender raycasts against the tread mesh and competing terrain.
# No runtime avatar. Count source-backed connector treads separately.
stepobj=bpy.data.objects['terrace_treads'];passed=0;terrain_overlap=[];failures=[];connector_stair_sources={e['source']for e in TC.DATA['connector']['edges']if e['kind']=='steps'};connected_pass=0;connected_total=0
for source,p,z in tread_audit_targets:
 x,y=p;orig=Vector((x,y,z+3));hit,loc,_,_=stepobj.ray_cast(orig,Vector((0,0,-1)),distance=4);terrain_hit,ter,_,_=terrain.ray_cast(orig,Vector((0,0,-1)),distance=4);is_route=source in connector_stair_sources
 if is_route:connected_total+=1
 if hit and abs(loc.z-z)<.025 and (not terrain_hit or ter.z<=z+.02):
  passed+=1
  if is_route:connected_pass+=1
 else:
  failures.append({'source':source,'xy_m':[x,y],'expected_top_m':z,'actual_step':loc.z if hit else None,'terrain':ter.z if terrain_hit else None})
  if terrain_hit and ter.z>z+.02:terrain_overlap.append(float(ter.z-z))
# Audit structural vertex extents, finite geometry, camera support. DTM sampling and
# bridge grade are validated logically; collision navigation is not claimed yet.
for o in objects:assert len(o.data.vertices)>0 and len(o.data.polygons)>0
height=max(v[2] for k in ('iron','iron_dark') for v in batches[k].v)
assert 329.9<height<330.2
# 125m nominal square (leg strut base); diagonal in EN world approx 176.8 m.
route_zero=[]
for p in route:
 z=bridge_z(*p) if on_bridge(*p) else ground(*p);route_zero.append([*p,z])
report={'quality_combination':{'accepted_components': {'CP10': 'source-supported adaptive ground closure', 'CP12': 'native daylight scoped appearance', 'CP14': 'source eave envelopes, generic modeled context facade', 'CP15': '24 mapped yews with modeled foliage', 'CP17': 'shading-only shallow normals', 'CP21': '43.383m official paired-plan parapet, source held cap/upper grade, inferred faces, no stair overlap', 'CP22': 'source-inconsistent 273 visual leaf blobs omitted, original occupancy retained diagnostic'}, 'optional_components': {'CP19': 'exact mapped path clipping plus normalized generic scan colors; CP20 zero-displacement weld enables smooth topology'}, 'limits': 'Optional tested-subcomponent integration; CP2 main retained. CP18 rejected foliage envelope, CP16 wall, untinted CP13, CP23 small floor note and untested CP24 tree registry excluded. Integrated CP31 quality gate pending.', 'verified_component_commits': {'CP10': '6b24f08c274e340751929c1ef0922c3e3830cc99', 'CP12': 'f9b1d13a3d6c2fbd914582a49aef2a87c5c89672', 'CP14': '96acbfd88a9fac16beff47c79f140b4b4dd5ffc8', 'CP15': '9c5a9f2e0349a31b07c743a87651fa9ed2a15f6a', 'CP17': '9cfe4a0385ab26bff1643cf33bf0bb0db6ad294b', 'CP19': 'fb4cb107b24cb59897daceb9e55cb7871b657604', 'CP20': '9d5c82a73d1df8c6c4ea4bf05cef9c103673310f', 'CP21': '006b2478e9d7a1e4881e6b94356701ea79e486b9', 'CP22': 'ca00cef72d9c4d885c03cf7d19dd6b3a53b4f0e6'}, 'selected_main_cp2': '0050e03ee1d8d55cc0f26aee6928177cdb2a8e83', 'predeclared_views': {'trocadero': 'fixed CP2 position/target/lens for broad matched scene comparison, current terrain clearance may differ', 'fountain_side': 'same CP12/19 fixed normal eye', 'lower_a': 'same CP12/19 fixed normal eye', 'lower_a_translate2m': '2m along mapped edge from lower_a with same target/lens, requires actual support and clearance'}},'context_source_geometry':context_audit,'mapped_yew_geometry':yew_audit,'source_surface_normal_smoothing':normal_audit,'type':'CP0031 accepted-only CP20 baseline plus CP21 real parapet and CP22 source semantic correction; combined actual gate pending','normalized_scans':NORM,'measured_patch':{'source_mesh_vertices':len(MV),'source_mesh_triangles':len(MF),'adaptive_spatially_validated_gap_triangles':len(EXTRA['faces']),'exact_material_boundary_replaced_faces':len(replaced),'exact_material_boundary_subdivided_faces':len(CLIP['new_faces']),'asphalt_source_faces':sum(MF_ASPHALT),'crop_rectangles_scene_xy_m':CROPS,'omitted_inferred_stair_flights':OMITTED_STAIRS,'actual_source_wall_triangles':len(WMEAS['faces']),'unsupported_gaps':'explicit, no old terrain or huge inferred wall fill'},'terrace':{'exact_terrain_cut':cut_audit,'data_grid_samples':len(TC.IGN['z_m']),'data_feature_points':sum(len(v['elevation_m'])for v in TC.IGN['measurements'].values()),'mapped_stair_flights':len(TC.DATA['stairs']),'accepted_flights':len(STAIRS),'rejected_flights':TC.REJECTED,'source_counted_flights':sum(q['source_step_count']is not None for q in STAIRS),'modeled_treads':len(tread_audit_targets),'actual_tread_top_rays_passed':passed,'connector_tread_rays_total':connected_total,'connector_tread_rays_passed':connected_pass,'tread_failure_examples':failures[:8],'terrain_overlap_max_m':max(terrain_overlap) if terrain_overlap else 0,'wall_segment_candidates':len(TC.WALL_SEGMENTS),'wall_actual_geometry':wall_audit,'basin_main_level_abs_m':TC.main_level+datum,'basin_plane_count':len(BASINS),'actual_terrain_material_faces':dict(terrain_kind_counts),'connector_support':connector_support,'connector_length_m':TC.DATA['connector']['length_m'],'connector_join_offset_m':TC.DATA['connector']['join_offset_m'],'combined_route_length_m':TC.DATA['connector']['combined_length_m'],'grade_basis':'Direct endpoint bare-earth elevation + mapped step counts or explicitly inferred count; some incline tags contradict source height; rejected inconsistent fits. Physical steps tested by static downward raycasts only.'},'foliage_actual_geometry':foliage_audit,'facade_actual_geometry':facade_audit,'tower_calibration':{'candidate_widths_m':[68.93,40.17,16.59],'prior_widths_m':[73,42,17],'width_fit_proof':'proof/tower_profile_calibration.json'},'pbr_scan_sources':['Poly Haven pavement_01,1.5m','Poly Haven sandstone_blocks_08,3.0m','Poly Haven leafy_grass,2.0m','Poly Haven asphalt_03,2.0m'],'provider_credit':'Powered by Poly Haven','isolated_native_daylight':{'source_sun':SOL,'sky_native_disc':True,'artificial_sun_count':0,'exposure_stops':-.70,'sky_strength':.35,'dust_density':.65,'ozone_density':1.2,'scene_geometry_materials':'CP20 accepted experimental components plus CP21 source parapet and CP22 visual correction only'},'camera_checks':checks,'route_point_count':len(route),'route_length_m':G['route']['length_m'],'route_bridge_edges':sum(e['bridge'] for e in G['route']['edges']),'route_z_extent_m':[min(p[2]for p in route_zero),max(p[2]for p in route_zero)],'route_direct_bare_earth_samples':len(DETAIL.get('route_direct_ground_elevation_m',[])) if DETAIL else 0,'tower_approx_height_m':height,'tower_nominal_base_m':125,'official_floor_heights_m':[57,115,276],'terrain_sample_count':len(Z),'local_terrain_detail_sample_count':len(DETAIL['z_m']) if DETAIL else 0,'local_detail_step_m':DETAIL['step_m'] if DETAIL else None,'terrain_source_elevation_extent_m':[min(Z),max(Z)],'terrain_grid_step_m':step,'water_level_inferred_rel_m':river_z,'building_count':len(G['buildings']),'tree_points':len(G['trees']),'mesh_objects':len(objects)+1,'tri_or_quad_faces':sum(len(o.data.polygons)for o in objects)+len(terrain.data.polygons),'mesh_vertices':sum(len(o.data.vertices)for o in objects)+len(terrain.data.vertices),'orthophoto_loaded':ortho.exists(),'bridge_length_m_derived':L,'bridge_width_m_source':35,'notes':['All world geometry in metres, x east/y north/z above tower datum.','Tree canopy, exact architectural facades, tower trusses and bridge grade are approximate. No lifelike/actual navigation claim.','Raw previews use generic day lighting, actual generated geometry; no source-photo holdout similarity test yet.']}
# Actual landmark-center horizontal clearance check using final generated
# tree bounds from selected source positions, not invented culling.
landmark=[]
for camera in (checks[0],next(q for q in checks if q['name']=='lower_a_translate2m')):
 pos=np.array(camera['position_m']);axis=np.array(camera['target_m'])[:2]-pos[:2];axis/=np.linalg.norm(axis);right=np.array([-axis[1],axis[0]])
 blocked=[]
 for q in plane_audit['actual_replacements']:
  lo,hi=np.array(q['actual_generated_bounds_m']);v2=np.array([[a,b]for a in (lo[0],hi[0])for b in (lo[1],hi[1])])-pos[:2];off=v2@right;depth=v2@axis
  if depth.max()>0 and off.min()<=0<=off.max():blocked.append(q['municipal_id'])
 landmark.append({'camera':camera['name'],'source_generated_crown_AABB_crosses_landmark_centerline':blocked})
assert not any(q['source_generated_crown_AABB_crosses_landmark_centerline']for q in landmark),landmark
plane_audit['actual_centerline_clearance']=landmark
report['isolated_plane_context_cp31']={'baseline_cp25':'d3e185af2fafc35e822f01372e69046ed9a1889b','selection':PREG,'actual_model_audit':plane_audit,'limits':'Only distant source-qualified plane tree replacement. Crown geometry/opacity inferred, not measured. Source scene otherwise unchanged, no CP26–30 mixing.'}
assert AP_AUDIT['actual_faces_changed']>1650 # Exact CP29 face mapping retained outside CP41 cut; affected source faces documented separately.
assert len(plane_audit['actual_replacements'])==23
report['accepted_combined_cp32']={'baseline_cp25':'d3e185af2fafc35e822f01372e69046ed9a1889b','only_added_verified_components':{'CP29':'0f09e7431f76d127061fa41fa3089f86a6fcf017','CP31':'ac447b07e9474241e44562e1c97ae0aab81dac4a'},'actual_material_assignment':AP_AUDIT,'actual_plane_context':plane_audit,'excluded':'CP26/CP30 physical experiments, CP27 tiny grade, CP23 floor, CP24 unqualified trees, CP18 canopy and CP13 untinted color not selected. CP25 retains its accepted CP19 normalized scan geometry/materials. Main CP2 stays, actual integration gate pending.'}
assert len(pa_audit['actual_replacements'])==3 and not pa_audit['unsupported_ground_preserved']
pa_audit['actual_card_count']=sum(q['cards']for q in pa_audit['actual_replacements'])
pa_audit['actual_wood_segments']=sum(q['wood_segments']for q in pa_audit['actual_replacements'])
landmark2=[]
for camera in (checks[0],next(q for q in checks if q['name']=='lower_a_translate2m')):
 pos=np.array(camera['position_m']);axis=np.array(camera['target_m'])[:2]-pos[:2];axis/=np.linalg.norm(axis);right=np.array([-axis[1],axis[0]])
 blocked=[]
 for q in pa_audit['actual_replacements']:
  lo,hi=np.array(q['modeled_leaf_bounds_m']);v2=np.array([[a,b]for a in (lo[0],hi[0])for b in (lo[1],hi[1])])-pos[:2];off=v2@right;depth=v2@axis
  if depth.max()>0 and off.min()<=0<=off.max():blocked.append(q['source_municipal_id'])
 landmark2.append({'camera':camera['name'],'source_generated_crown_AABB_crosses_landmark_centerline':blocked})
assert not any(q['source_generated_crown_AABB_crosses_landmark_centerline']for q in landmark2)
pa_audit['landmark_centerline_clearance']=landmark2
report['isolated_measured_paulownia_cp34']={'baseline_cp32':'23b1caa36071a35baeb2365b0890a9289ea3c1c9','source_anchor_fit':PA,'actual_model_audit':pa_audit,'limits':'Only three actual matched source-associated measured crown replacements. No exact observed leaves or individual branch survey, source bounds and spatial holdouts are canopy support evidence. No global scene promotion pending actual.'}
# Actual planar support and material checks. Probe 10cm-offset interior
# points in the exact restored footprint, confirm actual terrain face ID,
# level, and CP29-compatible physically scaled paving material.
expected_edge_probe={(round(s,6),round(c,6)):z for s,c,z in EDGEPROOF['strip_probe_expected_sc_z']}
rest_tests=[]
for which0,source,ring,coef,ss,cc in [
 (0,'CP36',REST['polygon_sc_m'],REST['plane_coefficients_z_m_at_60m_s_minus2p5m_c'],np.arange(54.1,68.0,.5),np.arange(-10.7,5.5,.5)),
 (1,'CP37',EAST['footprint_sc_m'],EAST['model_comparison']['quadratic']['coef'],np.arange(49.175,53.4,.5),np.arange(10.725,27.8,.5))]:
 rest_rays=[]
 for s0 in ss:
  for c0 in cc:
   if not inpoly((s0,c0),ring):continue
   xy=TC.xy(s0,c0)
   if which0==0:z=coef[0]+coef[1]*(s0-60)+coef[2]*(c0+2.5)
   else:
    u=s0-51;v0=c0-15;z=coef[0]+coef[1]*u+coef[2]*v0+coef[3]*u*u+coef[4]*u*v0+coef[5]*v0*v0
    z=expected_edge_probe.get((round(s0,6),round(c0,6)),z)
   hit,loc,n,face=terrain.ray_cast(Vector((*xy,z+2)),Vector((0,0,-1)),distance=4)
   assert hit and abs(loc.z-z)<.002 and face>=source_face_start+rest_start,(source,xy,z,loc,face)
   assert terrain.data.polygons[face].material_index==1 and RESTCUT['apron_face_source'][face-source_face_start-rest_start]==which0
   rest_rays.append(abs(loc.z-z))
 assert len(rest_rays)>(800 if which0==0 else 280)
 ar=sum(terrain.data.polygons[source_face_start+rest_start+i].area for i in np.flatnonzero(RESTCUT['apron_face_source']==which0))
 rest_tests.append({'source':source,'actual_area_m2':ar,'actual_support_material_rays':len(rest_rays),'max_support_error_m':max(rest_rays)})
assert connector_support['supported']==417 and connector_support['samples']==418
report['integrated_two_source_terraces_cp41']={'baseline_cp34':'7d9b9c911b29ddab4989cebcbe3eaddb08ed0f63','source_components':['CP36','CP37+39'],'combined_composition':json.load(open(F/'two_terraces_compose_cp41.json')),'actual_component_support_audit':rest_tests,'limits':'Combined only after independent CP36/37 visual acceptance. No CP35 basin or other mixed geometry; original source outside both cut footprints unchanged. Actual combined gate pending.'}
edge_checks=[]
for c,z in EDGEPROOF['exact_source_boundary_knots']:
 xy=TC.xy(49.051,c);hit,loc,n,face=terrain.ray_cast(Vector((*xy,z+1)),Vector((0,0,-1)),distance=2)
 assert hit and abs(loc.z-z)<.002 and face>=source_face_start+rest_start
 assert RESTCUT['apron_face_source'][face-source_face_start-rest_start]==1
 edge_checks.append({'cross_m':c,'source_z_m':z,'actual_near_inside_z_m':float(loc.z),'residual_m':abs(loc.z-z)})
report['integrated_two_source_terraces_cp41']['corrected_edge_actual_checks']=edge_checks
# Actual source-held roof rays against the exact tier surface meshes.
roofprobes=[]
for q in PALR['actual_roof_held_probe_targets']:
 obj=bpy.data.objects['cp40_right_roof_'+q['surface']];z=q['model_z_m'];xy=q['scene_xy_m']
 hit,loc,n,face=obj.ray_cast(Vector((*xy,z+1.0)),Vector((0,0,-1)),distance=2)
 assert hit and abs(loc.z-z)<.002,(q,loc)
 roofprobes.append({'surface':q['surface'],'source_z_m':q['source_z_m'],'model_z_m':z,'actual_z_m':float(loc.z),'actual_source_error_m':abs(loc.z-q['source_z_m']),'model_interpolation_error_m':abs(loc.z-z)})
sourceby=collections.defaultdict(list)
for q in roofprobes:sourceby[q['surface']].append(q['actual_source_error_m'])
roofcameras=[q for q in checks if q['name'].startswith('right_palace_roof')]
assert len(roofcameras)==2 and all(abs(q['eye_clearance_above_support_m']-1.65)<.04 and not q['body_radius_24cm_probe_hits']for q in roofcameras)
roofmesh=[bpy.data.objects[n]for n in ROOF_NAMES]
report['isolated_right_palace_roof_cp40']={'baseline_cp41':'48cc12aec3b77635a8426a5015eee01062a5ef7d','source_fit':PALR,'actual_roof_held_rays':roofprobes,'actual_roof_held_by_band':{k:{'rays':len(v),'source_abs_p90_m':float(np.quantile(v,.9))}for k,v in sourceby.items()},'actual_roof_object_names':ROOF_NAMES,'actual_roof_geometry':{'objects':len(roofmesh),'vertices':sum(len(o.data.vertices)for o in roofmesh),'faces':sum(len(o.data.polygons)for o in roofmesh)},'predeclared_views':roofcameras,'limits':'Right pavilion only, source observed height bands / three plan edges with independently corroborated documentary inferred far width. No precise unobserved rear/far shape or left pavilion symmetry; no ornament or artwork, actual source roof only; no roof access. CP41 prior terrain and materials unchanged.'}
# Actual full-scene aperture rays must pass the formerly opaque source
# facade and terminate inside the newly modeled recessed glazing.
dg42=bpy.context.evaluated_depsgraph_get();ray42=Vector((-TC.U[0],-TC.U[1],0));glazing_rays=[]
for q in GLZ['facades']:
 for p42 in q['predeclared_actual_rays']:
  ori42=Vector((*p42['outside_xy_m'],p42['target_z_m']));want42=Vector((*p42['glazing_target_xy_m'],p42['target_z_m']))
  hit42,loc42,n42,f42,o42,m42=s.ray_cast(dg42,ori42,ray42,distance=1.65)
  assert hit42 and o42.name=='cp42_'+q['side']+'_glass' and (loc42-want42).length<.004,(q['side'],p42,o42.name if o42 else None,list(loc42))
  glazing_rays.append({'side':q['side'],'source_segment':p42['source_edge_index'],'object':o42.name,'actual_hit_m':list(loc42),'expected_hit_m':list(want42),'actual_error_m':(loc42-want42).length})
assert len(glazing_actual)==7 and len(glazing_rays)==28
centre42=next(q for q in checks if q['name']=='palace_glazing_center');assert abs(centre42['eye_clearance_above_support_m']-1.65)<.04 and not centre42['body_radius_24cm_probe_hits']
report['isolated_palace_glazing_cp42']={'baseline_cp40':'04f3d205122098cac604a47ad5feefec55d3b208','source_fit':GLZ,'actual_cut_segments':glazing_actual,'actual_full_scene_recess_rays':glazing_rays,'actual_centre_camera':centre42,'limits':'Only independently visible source map curved central openings added, no left roof mass or sculpture. Same source-derived CP40 experimental roof mass and CP41 selected terrain retained in this isolated candidate. Aperture height/recess/frame profile bounded inferred, not surveyed window. Actual matched right view and new broader source route visual gate pending.'}
(F/'scene_audit_cp42.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2),flush=True)
# Keep scene checkpoint local for reuse; reproducible code and source data in repository.
bpy.ops.wm.save_as_mainfile(filepath=str(F/'paris_pilot_static_cp42.blend'),compress=True)
if A.render:
 for camera_name in [A.camera]+[x for x in A.render_additional.split(',') if x]:
  s.camera=bpy.data.objects['AUDIT '+camera_name];s.render.filepath=str(F/f'{camera_name}_day_raw_cp42.png');bpy.ops.render.render(write_still=True)
