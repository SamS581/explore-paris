"""CP102 read-only actual CP100 selected west-pavilion screen and source plan grid.
Replays exact already accepted candidate in memory; no mutation beyond replay,
no new source geometry, no beauty render/save. Source body partition and
current actual first-hit identity/face topology for later carefully scoped model.
"""
import sys,pathlib,json,gzip,hashlib,math,collections,numpy as np
from mathutils import Vector,Euler
import bpy
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
src=F/'west_pavilion_source_pier_occlusion_cp102.json';assert sha(src)=='28d32ab31bb7e826cb643142910781f61a05a42b3cc76cbbc53c32b53b8567c6';Q=json.load(open(src));assert Q['source_depth_crossvalidation_gate']
assert Q['fit_additional_inferred_inner_depth_m']==.13 and abs(Q['held_zero_depth_p90_error']-Q['held_p90_abs_width_ratio_residual'])<.01
# Not uniquely identified depth: source plan outer geometry and visible broad bays
# used for this audit only, no added recess depth selected.
P=F/'visible_palace_physical_leaf_fixed_candidate_audit_cp100.json.gz';T=F/'visible_palace_physical_leaf_translated_candidate_audit_cp100.json.gz'
assert sha(P)=='829a07d843d176e22c306ed9d30d2442b212998bb83ef021ed130478e353a421' and sha(T)=='e45663f5aac9ca4a645b13f3e1fb9c085b90503ba0254c0001ce376115e208c3'
A=json.load(gzip.open(P));B=json.load(gzip.open(T))
assert {k:v for k,v in A.items()if k not in ('camera','source_CP97_exact_baseline_raw_sha256')}=={k:v for k,v in B.items()if k not in ('camera','source_CP97_exact_baseline_raw_sha256')}
rp=R/'src/render_physical_leaf_area_cp100.py';s=rp.read_text();marker="with gzip.open(F/f'visible_palace_physical_leaf_{A.camera}_candidate_audit_cp100.json.gz','wt')";assert s.count(marker)==1
# Exact Git blob source, original native selected candidate.
z=rp.read_bytes();assert hashlib.sha1(b'blob '+str(len(z)).encode()+b'\0'+z).hexdigest()=='3257feb17a4bf7e311abf75a0c618844c89d1904'
sys.argv=[sys.argv[0],'--','--camera','fixed'];G={'__file__':str(rp),'__name__':'__main__'};exec(compile(s[:s.index(marker)],str(rp),'exec'),G);assert G['O']==A
S=bpy.context.scene;bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get()
def cast(o,d,dist=3000):
 h,p,n,i,ob,M=S.ray_cast(dg,Vector(o),Vector(d),distance=dist)
 if not h:return None
 x=ob.original;face=x.data.polygons[int(i)];return {'object':x.name,'mesh':x.data.name,'face':int(i),'xyz_m':list(p),'normal':list(n),'material':x.data.materials[face.material_index].name if x.data.materials else None,'face_vertices':list(face.vertices)}
def distseg(p,a,b):
 d=b-a;t=float(np.clip(np.dot(p-a,d)/np.dot(d,d),0,1));return float(np.linalg.norm(p-(a+t*d))),t
source=[]
for r in Q['source_bay_geometry']:
 source.append({'kind':'bay','id':r['index_1based'],'segment':r['source_wall_segment'],'edge':r['plan_wall_edge_xy_m'],'normal_xy':r['source_outward_unit_xy'],'source_aperture_width_m':r['source_direct_aperture_width_m'],'pitch_m':r['pitch_m']})
for i,r in enumerate(Q['actual_source_pier_segments']):
 a,b=np.array(r['source_front_edge_xy_m']);d=(b-a)/np.linalg.norm(b-a);n=np.array([d[1],-d[0]])
 if np.dot(n,Q['source_bay_geometry'][0]['source_outward_unit_xy'])<0:n=-n
 source.append({'kind':'pier','id':i+1,'segment':r['source_segment'],'edge':r['source_front_edge_xy_m'],'normal_xy':n.tolist(),'width_m':r['source_front_width_m']})
assert len(source)==15
def match(h):
 if not h:return None
 p=np.array(h['xyz_m'][:2]);dd=[distseg(p,*np.array(r['edge']))for r in source];i=min(range(len(dd)),key=lambda k:dd[k][0]);d,t=dd[i];r=source[i]
 # Actual hit within1m of exact mapped wall/pier is spatial association only.
 # Source glazing may lie inside/recessed. Do not equate visual pixel with exact plane.
 if d>1.0:return None
 return {'kind':r['kind'],'id':r['id'],'segment':r['segment'],'distance_to_plan_edge_m':d,'segment_fraction':t}
# Direct physical source wall and pier probes. All target station heights
# frozen above source ground and below source eaves, not exact actual apertures.
rows=[];faces={}
def record_face(h):
 if not h:return
 key=(h['object'],h['face'])
 if key in faces:return
 o=bpy.data.objects[h['object']];f=o.data.polygons[h['face']];faces[key]={'object':o.name,'mesh':o.data.name,'face':f.index,'material':h['material'],'vertex_indices':list(f.vertices),'world_vertices_m':[list(o.matrix_world@o.data.vertices[k].co)for k in f.vertices],'use_smooth':bool(f.use_smooth)}
for r in source:
 a,b=np.array(r['edge']);n=np.array(r['normal_xy']);c=(a+b)/2
 g=G['H']['support'](*(c+n*3.0))
 for t in ((.10,.25,.50,.75,.90)if r['kind']=='bay'else(.20,.50,.80)):
  p=a+(b-a)*t
  for z in (27.,32.,37.,42.,46.,48.):
   o=(* (p+n*4.0),z);h=cast(o,(-n[0],-n[1],0),8.0)
   record_face(h);rows.append({'kind':r['kind'],'id':r['id'],'segment':r['segment'],'t':t,'z_m':z,'origin_m':list(o),'direction':[-n[0],-n[1],0.],'source_plan_xy_m':p.tolist(),'actual_hit':h,'plan_hit_association':match(h),'outward3m_ground_support':list(g)if g else None})
assert len(rows)==7*5*6+8*3*6==354
# Frozen screen grids with actual CP100 fixed and translated supported eye.
# Foreground sample is only measured after actual object/XY identity, no
# texture/brightness-based assumptions about terrain or actual esplanade.
cam=S.camera;frame=cam.data.view_frame(scene=S);xmin=min(q.x/-q.z for q in frame);xmax=max(q.x/-q.z for q in frame);ymin=min(q.y/-q.z for q in frame);ymax=max(q.y/-q.z for q in frame)
screen=[];counts=collections.Counter()
for name,p in [('fixed',A['camera']),('translated',B['camera'])]:
 eye=Vector(p['position_m']);rot=Euler(p['rotation']).to_quaternion()
 for region,pixels in [('facade',[(x,y)for y in range(40,261,10)for x in range(230,631,10)]),('ground',[(x,y)for y in range(280,351,10)for x in range(20,621,10)])]:
  for x,y in pixels:
   d=(rot@Vector((xmin+(x+.5)/640*(xmax-xmin),ymax-(y+.5)/360*(ymax-ymin),-1))).normalized();h=cast(eye,d)
   m=match(h)if region=='facade'else None
   if m and h['object'] not in ('palace_stone','window','window_frame','palace_shadow','wall','limestone','cp97_left_palace_cornice'):m=None
   record_face(h)
   counts[(name,region,h['object']if h else 'miss')]+=1
   screen.append({'camera':name,'region':region,'pixel_xy':[x,y],'origin_m':list(eye),'direction':list(d),'actual':h,'plan_association':m})
assert len(screen)==2*(41*23+61*8)==2862
relevance={n:sum(r['camera']==n and r['region']=='facade' and r['plan_association']is not None for r in screen)for n in ('fixed','translated')}
# Report, not native mutation gate. Distinct later source-covered relevance gate.
O={'source_CP102_plan_sha256':sha(src),'source_CP100_fixed_audit_sha256':sha(P),'source_CP100_translated_audit_sha256':sha(T),'source_depth_not_selected':True,'actual_direct_source_plan_probe_count':len(rows),'actual_direct_probes':rows,'actual_screen_grid_count':len(screen),'actual_screen_rows':screen,'actual_face_exact_records':list(faces.values()),'actual_screen_counts':[{'camera':k[0],'region':k[1],'object':k[2],'count':v}for k,v in counts.most_common()],'actual_source_plan_screen_relevance_by_view':relevance,'source_plan_screen_relevance_gate':all(v>=150 for v in relevance.values()),'actual_prior_CP100_exact_controls':True,'limits':'Current CP100 selected scene replay only. Plan association threshold1m is geometric identity diagnostic, not measured surface accuracy. Source direct probes 27..48m are frozen geometry query locations, not surveyed aperture dimensions. Exact actual object/face/material and source XY available; no candidate placement, new depth or texture. Foreground actual hit geometry and material identity needed before source paving qualification.'}
with gzip.open(F/'west_pavilion_native_identity_cp102.json.gz','wt')as f:json.dump(O,f,separators=(',',':'))
print('CP102 actual read-only grid',len(rows),len(screen),'faces',len(faces),'source screen relevance',relevance,O['source_plan_screen_relevance_gate'], 'screen objects',counts.most_common(20),flush=True)
