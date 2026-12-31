"""CP95 read-only broad central path material/UV qualification.
Replays exact selected CP91 in-memory, no render/save or archived audit rewrite.
Frozen target masks cover actual broad apparent path, not presumed class.
Source photo ratios are same-image chroma evidence only, not reflectance.
"""
import sys,pathlib,json,gzip,hashlib,collections,numpy as np
from PIL import Image,ImageDraw
from mathutils import Vector,Euler
import bpy
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof';D=R/'data'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
H={'fixed':{'raw':'fed1815a00f0fbfcc99ee93962c1949951bfc60f436be5fc98666fa0accd0ff7','audit':'2aafb67cc2861c90afe5772e9f5c2526bb6d92fddc6a38002aeb57168ccccdc8','polygon':[(395,253),(442,253),(594,340),(307,340)],'n':399},'translated':{'raw':'fd1ab5a07e12f34d073f4d06e632854efee90474fe3481e2feed2dc26dfe7883','audit':'678bb78d02bd64f1a73d1995a770f4d195054cdb5a8dbc6008056d1ca0b30a60','polygon':[(348,250),(402,250),(370,340),(103,340)],'n':397}}
# Documentary source already rights-cleared; no pixels embedded or absolute
# exposure/reflectance fit, no precise road composition or current condition.
ref=R/'references/distal_palais_discoa340_2022_cp68.jpg';assert sha(ref)=='3bead98b107828bbcac77be3e5cdb6e253c8d33e7d3c151510c5dc3553639e5e'
im=np.array(Image.open(ref).convert('RGB'),dtype=float)/255.;assert im.shape==(705,960,3)
def lin(x):return np.where(x<=.04045,x/12.92,((x+.055)/1.055)**2.4)
roi={'road_train1':(70,260,570,630),'road_train2':(300,490,500,540),'road_train3':(300,420,630,680),'road_held':(410,560,555,580),'walk_train1':(650,730,610,650),'walk_train2':(700,755,520,550),'walk_held':(700,770,650,690),'curb_ref':(483,497,640,650)}
stats={}
for k,(x0,x1,y0,y1)in roi.items():
 p=im[y0:y1,x0:x1];q=lin(p);m=np.median(q.reshape(-1,3),0)
 stats[k]={'roi_xyxy':[x0,y0,x1,y1],'srgb_median_255':(np.median(p.reshape(-1,3),0)*255).tolist(),'linear_median':m.tolist(),'R_G':float(m[0]/m[1]),'B_G':float(m[2]/m[1]),'relative_luma_p10_50_90':np.quantile(q.mean(2),[.1,.5,.9]).tolist()}
assert all(1.10<stats[k]['R_G']<1.17 and .98<stats[k]['B_G']<1.05 for k in ('road_train1','road_train2','road_train3','road_held'))
mask={};pose={}
for k,h in H.items():
 p=F/f'left_palace_{k}_candidate_day_raw_cp91.png';a=F/f'left_palace_{k}_candidate_audit_cp91.json';assert sha(p)==h['raw'] and sha(a)==h['audit'];pose[k]=json.load(open(a))['camera']
 im0=np.array(Image.open(p).convert('RGB'));m=Image.new('1',(640,360));ImageDraw.Draw(m).polygon(h['polygon'],fill=1);y,x=np.indices((360,640));yy,xx=np.where(np.array(m)&(x%6==0)&(y%6==0));assert len(xx)==h['n']
 mask[k]=[{'pixel_xy':[int(i),int(j)],'rgb':im0[j,i].tolist()}for i,j in zip(xx,yy)]
rp=R/'src/render_left_palace_source_solids_cp91_corrected.py';assert sha(rp)=='e07eb7e7e0b44baa44ded0b73e5d028682d7e0044670b0d13e9c6b9c8e74e0e4'
s=rp.read_text();marker="(F/f'left_palace_{A.camera}_{A.mode}_audit_cp91.json').write_text";assert s.count(marker)==1
sys.argv=[sys.argv[0],'--','--solids-sha','d71d2945e798218ad7f6ae684c0b42caeb48aa1f650c0cec3e16e4ac19e566ee','--mode','candidate','--camera','fixed']
G={'__file__':str(rp),'__name__':'__main__'};exec(compile(s[:s.index(marker)],str(rp),'exec'),G)
S=bpy.context.scene;bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get();assert G['camera']==pose['fixed'] and len(G['held'])==160
cam=S.camera;frame=cam.data.view_frame(scene=S);xmin=min(q.x/-q.z for q in frame);xmax=max(q.x/-q.z for q in frame);ymin=min(q.y/-q.z for q in frame);ymax=max(q.y/-q.z for q in frame)
target='Mapped garden asphalt, scanned generic analogue'
mat=bpy.data.materials.get(target);assert mat and mat['pbr_scale_m']==2. and mat['pbr_uv_name']=='World UV 2m'
tex=[{'node':n.name,'image':n.image.name,'packed':bool(n.image.packed_file),'size':list(n.image.size),'color_space':n.image.colorspace_settings.name}for n in mat.node_tree.nodes if n.bl_idname=='ShaderNodeTexImage' and n.image]
assert len(tex)==3 and all(q['packed']for q in tex)
records=[];counts={}
for k,rr in mask.items():
 p=pose[k];origin=Vector(p['position_m']);rot=Euler(p['rotation']).to_quaternion()
 assert p['lens_mm']==24
 nqual=0;seen=collections.Counter()
 for r in rr:
  x,y=r['pixel_xy'];v=(rot@Vector((xmin+(x+.5)/640*(xmax-xmin),ymax-(y+.5)/360*(ymax-ymin),-1))).normalized()
  h,xyz,n,i,ob,M=S.ray_cast(dg,origin,v,distance=3000);a=None;ok=False
  if h:
   o=ob.original;m=o.data;f=m.polygons[i];material=m.materials[f.material_index].name if len(m.materials)else None
   a={'object':o.name,'face':int(i),'material':material,'surface_normal':list(n),'xyz_m':list(xyz),'front_facing':float(n.dot(v))<0,'uv_metric_max_abs':None}
   if o.name.startswith('IGN terrain')and material==target and a['front_facing'] and n.z>.7:
    uv=m.uv_layers.get('World UV 2m');assert uv
    err=[]
    for li in f.loop_indices:
     q=m.vertices[m.loops[li].vertex_index].co;u=uv.data[li].uv
     err.append(max(abs(u[0]-q.x/2),abs(u[1]-q.y/2)))
    a['uv_metric_max_abs']=float(max(err));ok=a['uv_metric_max_abs']<.0001
   seen[(o.name,material)]+=1
  else:seen[('miss',None)]+=1
  nqual+=int(ok);records.append({'camera':k,**r,'actual':a,'qualifies_mapped_scan':ok})
 counts[k]={'target':len(rr),'qualified':nqual,'fraction':nqual/len(rr),'identity_counts':[{'object':a,'material':b,'count':n}for (a,b),n in seen.most_common()]}
gate=all(q['fraction']>=.7 for q in counts.values())
bindings=[{'object':o.name,'slot':i,'polygon_count':sum(p.material_index==i for p in o.data.polygons)}for o in S.objects if o.type=='MESH'for i,m in enumerate(o.data.materials)if m==mat]
O={'source_CP91_selected':'9701451d1a22cf85ab7c7287b0787461e8c52724','source_photo':{'file':ref.name,'sha256':sha(ref),'author':'DiscoA340','date':'2022-07-19','license':'CC BY-SA 4.0','source_page':'https://commons.wikimedia.org/wiki/File:Palais_de_Chaillot_in_July_2022.jpg','usage':'documentary only; not embedded or calibrated reflectance','source_same_image_roi_stats':stats},'source_raw_camera_hashes':H,'existing_material':target,'actual_existing_packed_scan':tex,'actual_material_bindings':bindings,'camera_mask_actual_counts':counts,'source_mapped_scan_relevance_gate':bool(gate),'rows':records,'limits':'Actual geometric per-face identity and metric UV; no actual new material, no claim source image exposure/calibrated reflectance or current road condition. Must meet frozen >=70% per view before any material-only candidate; another source class is not substituted automatically.'}
with gzip.open(F/'palace_path_material_preflight_cp95.json.gz','wt')as f:json.dump(O,f,separators=(',',':'))
print('CP95 actual',counts,'gate',gate,'bindings',bindings,'assets',tex,flush=True)
