"""CP49 source-qualified mineral appearance only; exact prior CP47 geometry.
World-coordinate mask avoids arbitrary triangle-shaped material boundaries and
does not introduce geometry or replace source pixels outside local masks.
"""
import bpy,sys,runpy,pathlib,json,gzip,hashlib,struct,argparse,math
from mathutils import Vector
import numpy as np
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof';D=R/'data'
P=argparse.ArgumentParser();P.add_argument('--render',action='store_true');P.add_argument('--camera',choices=('palace_glazing_center','right_palace_roof_translate2m'),default='right_palace_roof_translate2m');A=P.parse_args(sys.argv[sys.argv.index('--')+1:]if '--'in sys.argv else [])
sys.argv=[sys.argv[0],'--','--camera','palace_glazing_center'];g=runpy.run_path(str(R/'src/render_upper_flank_walls_cp47.py'));S=bpy.context.scene
Q=json.load(open(D/'low_gap_material_masks_cp49.json'));J=json.load(gzip.open(F/'low_gap_actual_identity_cp48.json.gz','rt'))
terrain=bpy.data.objects['IGN terrain, 25 m grid, ground datum at tower'];old=terrain.data.materials[0];paving=terrain.data.materials[1]
assert old.name=='IGN open BD ORTHO aerial surface texture' and paving.name=='Stone paving approximation'
def digest(m):
 h=hashlib.sha256()
 for v in m.vertices:h.update(struct.pack('<3f',*v.co))
 for p in m.polygons:h.update(struct.pack('<I',len(p.vertices)));h.update(struct.pack('<'+'I'*len(p.vertices),*p.vertices));h.update(struct.pack('<I',p.material_index))
 return h.hexdigest()
before=digest(terrain.data);B={o.name:[m.name for m in o.data.materials]for o in S.objects if o.type=='MESH'}
m=old.copy();m.name='CP49 local mapped hardscape physical surface mask';n=m.node_tree.nodes;l=m.node_tree.links
out=n.get('Material Output');prior=n.get('Principled BSDF');new=n.new('ShaderNodeBsdfPrincipled')
# Reuse exact provider-verified prior paving PBR images and world UV scale,
# normal strength and roughness mapping. No source aerial reused as PBR color.
uv=n.new('ShaderNodeUVMap');uv.uv_map='World UV'
images={};pn=paving.node_tree.nodes
for q in pn:
 if q.bl_idname!='ShaderNodeTexImage':continue
 for role in ('diff','normal','rough'):
  if role+'_1k' in q.image.name or role+'_1k' in q.image.filepath:images[role]=q.image
assert set(images)=={'diff','normal','rough'},list(images)
tex={}
for role,im in images.items():
 t=n.new('ShaderNodeTexImage');t.image=im;t.extension='REPEAT';l.new(uv.outputs['UV'],t.inputs['Vector']);tex[role]=t
l.new(tex['diff'].outputs['Color'],new.inputs['Base Color']);l.new(tex['rough'].outputs['Color'],new.inputs['Roughness']);new.inputs['Metallic'].default_value=0.
norm=n.new('ShaderNodeNormalMap');norm.uv_map='World UV';norm.inputs['Strength'].default_value=.65;l.new(tex['normal'].outputs['Color'],norm.inputs['Color']);l.new(norm.outputs['Normal'],new.inputs['Normal'])
G=n.new('ShaderNodeNewGeometry');pos=G.outputs['Position'];normal=G.outputs['True Normal']
def mathnode(op,x,y):
 q=n.new('ShaderNodeMath');q.operation=op
 for i,z in enumerate((x,y)):
  if isinstance(z,(int,float)):q.inputs[i].default_value=z
  else:l.new(z,q.inputs[i])
 return q.outputs[0]
def dot(vec,axis):
 q=n.new('ShaderNodeVectorMath');q.operation='DOT_PRODUCT';l.new(vec,q.inputs[0]);q.inputs[1].default_value=axis;return q.outputs['Value']
U,V,A0=[Q['coordinate_basis'][k]for k in ('U','V','A')];ss=mathnode('SUBTRACT',dot(pos,(*U,0.)),sum(x*y for x,y in zip(U,A0)));cc=mathnode('SUBTRACT',dot(pos,(*V,0.)),sum(x*y for x,y in zip(V,A0)));zz=dot(pos,(0,0,1));nn=dot(normal,(0,0,1))
def interval(v,a,b):
 return mathnode('MULTIPLY',mathnode('GREATER_THAN',v,a),mathnode('LESS_THAN',v,b))
masks=[]
for q in Q['regions']:
 p=interval(ss,*q['s'])
 for value,bounds in ((cc,q['c']),(zz,q['z'])):p=mathnode('MULTIPLY',p,interval(value,*bounds))
 masks.append(p)
p=masks[0]
for q in masks[1:]:p=mathnode('MAXIMUM',p,q)
mask=mathnode('MULTIPLY',p,mathnode('GREATER_THAN',nn,.85));mix=n.new('ShaderNodeMixShader');l.new(mask,mix.inputs[0]);l.new(prior.outputs['BSDF'],mix.inputs[1]);l.new(new.outputs['BSDF'],mix.inputs[2]);l.new(mix.outputs[0],out.inputs['Surface'])
terrain.data.materials[0]=m;bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get()
assert digest(terrain.data)==before
B2={o.name:[m.name for m in o.data.materials]for o in S.objects if o.type=='MESH'};assert set(k for k in B if B[k]!=B2[k])=={terrain.name} and B[terrain.name][1:]==B2[terrain.name][1:]
# Confirm every old actual ray still intersects exactly the same face/geometry
# before changing illumination or rendering. Mask selection independently
# recomputed from actual world hits and true geometric normal.
res=[];total=0;control=0;maxerr=0.;basis=np.array(A0);u=np.array(U);v=np.array(V)
for k,cam in J['cameras'].items():
 for r in cam['records']:
  h,pt,normal,i,ob,M=S.ray_cast(dg,Vector(r['origin_m']),Vector(r['direction']),distance=3000);a=r['actual_first']
  if not a:assert not h;continue
  assert h and ob.original.name==a['object'] and i==a['face'],(k,r['pixel_xy'],ob.name if h else None,a['object'],i,a['face'])
  err=(pt-Vector(a['hit_m'])).length;assert err<.002;maxerr=max(maxerr,err)
  if ob.original.name!=terrain.name or terrain.data.polygons[i].material_index!=0:continue
  q=np.array(pt[:2])-basis;s,c=float(q@u),float(q@v);z=pt.z
  names=[q['name']for q in Q['regions']if q['s'][0]<s<q['s'][1]and q['c'][0]<c<q['c'][1]and q['z'][0]<z<q['z'][1]and normal.z>.85]
  if names:total+=1;control+=int(r['control']);res.append({'camera':k,'pixel_xy':r['pixel_xy'],'label':r['label'],'regions':names,'actual_face':i,'actual_hit':list(pt)})
assert total==327 and control==0,(total,control)
audit={'actual_exact_cp47_scene':True,'terrain_geometry_and_face_index_binding_sha256':before,'actual_unchanged_other_mesh_material_bindings':len(B)-1,'changed_terrain_slot0':{'old':old.name,'new':m.name,'other_slots':B2[terrain.name][1:]},'actual_unchanged_rays':sum(len(q['records'])for q in J['cameras'].values()),'actual_max_first_hit_delta_m':maxerr,'actual_selected_ortho_dark_rays':total,'actual_control_rays_inside_mask':control,'actual_mask_ray_records':res,'source_material_masks':Q,'limits':'Generic physically scaled mineral scan in source-supported internal mask regions, no exact paving product or measured appearance claim. Outside region existing base shader exactly retained, non-ortho surfaces unchanged. No ray geometry change, no inferred/distant gap closure.'}
(F/f'scene_audit_{A.camera}_cp49.json').write_text(json.dumps(audit,indent=2)+'\n');print(json.dumps({'actual_exact_rays':audit['actual_unchanged_rays'],'selected_dark':total,'selected_control':control,'max_first_hit_change_m':maxerr,'mesh_material_bindings_unchanged':len(B)-1},indent=2),flush=True)
S.camera=bpy.data.objects['AUDIT '+A.camera]
if A.render:S.render.filepath=str(F/f'{A.camera}_day_raw_cp49.png');bpy.ops.render.render(write_still=True)
