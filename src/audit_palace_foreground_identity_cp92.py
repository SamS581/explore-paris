"""CP92 actual fixed and translated Palace foreground defect identity.
Exact CP91 in-memory candidate replay, no beauty render or scene save.
Frozen actual image masks: 499 dark samples and 501 mineral controls.
Dark pixel is not automatically a hole; classify actual geometry, surface
orientation, material, sun and up/down obstruction before proposing source repair.
"""
import sys,pathlib,json,gzip,hashlib,collections,math
import numpy as np
from PIL import Image
from mathutils import Vector,Euler
import bpy
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
H={'fixed':{'raw':'fed1815a00f0fbfcc99ee93962c1949951bfc60f436be5fc98666fa0accd0ff7','audit':'2aafb67cc2861c90afe5772e9f5c2526bb6d92fddc6a38002aeb57168ccccdc8','counts':{'left_dark':99,'left_control':133,'right_dark':147,'right_control':117}},'translated':{'raw':'fd1ab5a07e12f34d073f4d06e632854efee90474fe3481e2feed2dc26dfe7883','audit':'678bb78d02bd64f1a73d1995a770f4d195054cdb5a8dbc6008056d1ca0b30a60','counts':{'left_dark':88,'left_control':143,'right_dark':165,'right_control':108}}}
masks={};poses={}
for name,h in H.items():
 p=F/f'left_palace_{name}_candidate_day_raw_cp91.png';a=F/f'left_palace_{name}_candidate_audit_cp91.json'
 assert sha(p)==h['raw'] and sha(a)==h['audit']
 poses[name]=json.load(open(a))['camera']
 im=np.array(Image.open(p).convert('RGB'),dtype=float);assert im.shape==(360,640,3)
 y,x=np.indices(im.shape[:2]);L=im.mean(2);rs=[]
 for k,(x0,x1,y0,y1) in {'left':(0,330,198,240),'right':(450,640,195,266)}.items():
  roi=(x>=x0)&(x<x1)&(y>=y0)&(y<y1)
  sel={'dark':roi&(x%3==0)&(y%3==0)&(L<85),'control':roi&(x%9==0)&(y%9==0)&(L>180)&(abs(im[:,:,0]-im[:,:,1])<35)&(abs(im[:,:,1]-im[:,:,2])<45)}
  for label,mask in sel.items():
   yy,xx=np.where(mask);assert len(xx)==h['counts'][k+'_'+label]
   rs.extend({'region':k,'label':label,'pixel_xy':[int(i),int(j)],'rgb':im[j,i].astype(int).tolist()}for i,j in zip(xx,yy))
 masks[name]=rs
assert sum(len(v)for v in masks.values())==1000
# Exactly the already verified native candidate recipe, but execute only
# its recorded prefix before any audit file write or render. This leaves
# all archived CP91 raw/audits unchanged and does not save a changed scene.
rp=R/'src/render_left_palace_source_solids_cp91_corrected.py'
assert sha(rp)=='e07eb7e7e0b44baa44ded0b73e5d028682d7e0044670b0d13e9c6b9c8e74e0e4'
s=rp.read_text();marker="(F/f'left_palace_{A.camera}_{A.mode}_audit_cp91.json').write_text"
assert s.count(marker)==1
sys.argv=[sys.argv[0],'--','--solids-sha','d71d2945e798218ad7f6ae684c0b42caeb48aa1f650c0cec3e16e4ac19e566ee','--mode','candidate','--camera','fixed']
G={'__file__':str(rp),'__name__':'__main__'};exec(compile(s[:s.index(marker)],str(rp),'exec'),G)
S=bpy.context.scene;bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get()
assert G['camera']==poses['fixed']
assert G['O']['actual_route_head_controls']==417 and len(G['held'])==160
sun=Vector(json.load(open(F/'scene_audit_cp42.json'))['isolated_native_daylight']['source_sun']['scene_vector_toward_sun_east_north_up']).normalized()
frame=S.camera.data.view_frame(scene=S);xmin=min(q.x/-q.z for q in frame);xmax=max(q.x/-q.z for q in frame);ymin=min(q.y/-q.z for q in frame);ymax=max(q.y/-q.z for q in frame)
def cast(o,d,dist=3000,geom=False):
 h,p,n,i,ob,M=S.ray_cast(dg,Vector(o),Vector(d),distance=dist)
 if not h:return None
 ob=ob.original;q={'object':ob.name,'face':int(i),'xyz_m':list(p),'normal':list(n),'distance_m':float((p-Vector(o)).length)}
 if geom:
  assert ob.type=='MESH'and 0<=i<len(ob.data.polygons)
  face=ob.data.polygons[i];q['material']=ob.data.materials[face.material_index].name if len(ob.data.materials)else None
  q['vertices_xyz_m']=[list(ob.matrix_world@ob.data.vertices[j].co)for j in face.vertices]
  q['front_facing']=float(n.dot(Vector(d)))<0
  q['sun_incidence_cosine']=float(n.dot(sun))
 return q
rows=[]
for name,rs in masks.items():
 pose=poses[name];origin=Vector(pose['position_m']);rot=Euler(pose['rotation']).to_quaternion()
 assert pose['lens_mm']==24 and pose['resolution']==[640,360]and pose['samples']==10
 for r in rs:
  x,y=r['pixel_xy'];d=(rot@Vector((xmin+(x+.5)/640*(xmax-xmin),ymax-(y+.5)/360*(ymax-ymin),-1))).normalized()
  a=cast(origin,d,geom=True);sunhit=uphit=top=None
  if a:
   p=Vector(a['xyz_m'])
   sunhit=cast(p+sun*.025,sun)
   uphit=cast(p+Vector((0,0,.025)),(0,0,1))
   top=cast((p.x,p.y,150),(0,0,-1),200)
  rows.append({**r,'camera':name,'origin_m':list(origin),'direction':list(d),'actual_first':a,'sun_obstruction':sunhit,'up_obstruction':uphit,'top_down_first':top})
assert len(rows)==1000
def key(r):
 a=r['actual_first'];return (r['camera'],r['region'],r['label'],a['object']if a else'miss',a['material']if a else'-')
C=collections.Counter(key(r)for r in rows)
summary=[{'camera':k[0],'region':k[1],'label':k[2],'object':k[3],'material':k[4],'count':n}for k,n in C.most_common()]
O={'source_CP91_selected':'9701451d1a22cf85ab7c7287b0787461e8c52724','source_hashes':H,'number_dark':499,'number_controls':501,'scene_replay_prior_controls_passed':True,'source_sun_toward_xyz':list(sun),'summary':summary,'rows':rows,'limits':'Actual ray geometry, not Cycles radiometry or transparency sampling. Sun/up offsets 25mm along ray avoid self-hits; transparent alpha cards can block geometric rays. Dark pixel is not necessarily a physical hole, low material or shadow; source-specific independent grade/plan needed before edits.'}
with gzip.open(F/'palace_foreground_identity_cp92.json.gz','wt')as f:json.dump(O,f,separators=(',',':'))
print('PASS CP92 exact 1000 actual CP91 first-hit rays',flush=True)
for k in ('dark','control'):
 print(k,collections.Counter((r['actual_first']['object']if r['actual_first']else'miss',r['actual_first']['material']if r['actual_first']else'-')for r in rows if r['label']==k).most_common(15),flush=True)
