"""CP97 read-only native left cornice old-box/contact and supported camera gate.
Exact selected CP91 replays with no new geometry, no render/save, no proof
overwrite. Only source-qualified left generic ledge box identities are
eligible; all prior glazing/roof/route controls before any candidate.
"""
import sys,pathlib,json,gzip,hashlib,collections,math,numpy as np
from mathutils import Vector
import bpy
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def gitblob(p):
 q=p.read_bytes();return hashlib.sha1(b'blob '+str(len(q)).encode()+b'\0'+q).hexdigest()
q=D/'left_palace_cornice_geometry_cp97.json.gz';assert sha(q)=='8fa8074e50e4561494bf2d0abd8029201bb292b4c7c71f2e1d82fd96faba9a97'
Q=json.load(gzip.open(q));assert len(Q['vertices'])==902 and len(Q['faces'])==1800 and len(Q['actual_held_top_probes_inside_width'])==31
rp=R/'src/render_left_palace_source_solids_cp91_corrected.py';assert sha(rp)=='e07eb7e7e0b44baa44ded0b73e5d028682d7e0044670b0d13e9c6b9c8e74e0e4'
s=rp.read_text();marker="(F/f'left_palace_{A.camera}_{A.mode}_audit_cp91.json').write_text";assert s.count(marker)==1
sys.argv=[sys.argv[0],'--','--solids-sha','d71d2945e798218ad7f6ae684c0b42caeb48aa1f650c0cec3e16e4ac19e566ee','--mode','candidate','--camera','fixed']
G={'__file__':str(rp),'__name__':'__main__'};exec(compile(s[:s.index(marker)],str(rp),'exec'),G)
S=bpy.context.scene;bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get();assert len(G['bindings']())==241 and len(G['held'])==160
cast=G['cast'];support=G['support']
# Preserve both actual CP42 central glazing sets and existing right
# CP56 flank recesses/CP40 roof source targets. Exact source records.
g=D/'palace_glazing_fit_cp42.json';assert sha(g)=='4c0e7deac388252536d440fabaa67402a71c4e6ca646d824e41d5577a93f5c7f'
a=D/'palace_flanking_recess_cp56.json';assert gitblob(a)=='bf5735d0fc449407940de2889e9d6ba338eb73d5'
b=D/'right_palace_roof_fit_cp40.json';assert gitblob(b)=='81fd635c6c1040b3adf6b9cbd3122fa2defe6f02'
cent=[];flank=[];roof=[]
for r in json.load(open(g))['facades']:
 for p in r['predeclared_actual_rays']:
  z=p['target_z_m'];o=Vector((*p['outside_xy_m'],z));t=Vector((*p['glazing_target_xy_m'],z));h=cast(o,(t-o).normalized(),3)
  assert h and h['object']=='cp42_'+r['side']+'_glass'and (Vector(h['xyz_m'])-t).length<.001
  cent.append({'origin_m':list(o),'target_m':list(t),'actual':h})
for r in json.load(open(a))['slots']:
 for p in r['actual_predeclared_slot_rays']:
  o=Vector(p['origin_m']);t=Vector(p['target_m']);h=cast(o,(t-o).normalized(),2.5);assert h and h['object']=='cp56_right_flanking_'+r['side']and (Vector(h['xyz_m'])-t).length<.001
  flank.append({'origin_m':list(o),'target_m':list(t),'actual':h})
for r in json.load(open(b))['actual_roof_held_probe_targets']:
 ob=bpy.data.objects['cp40_right_roof_'+r['surface']];z=r['model_z_m'];x,y=r['scene_xy_m'];h,p,n,i=ob.ray_cast(Vector((x,y,z+1)),Vector((0,0,-1)),distance=2);assert h and abs(p.z-z)<.002
 roof.append({'object':ob.name,'xy_m':[x,y],'actual_z_m':float(p.z)})
assert len(cent)==28 and len(flank)==12 and len(roof)==135
# Exact old generic left facade ledge box recipe, same original builder as
# independently validated CP57 right. No selector based only on spatial bbox.
o=bpy.data.objects['palace_stone'];me=o.data;V=[tuple(v.co)for v in me.vertices];P0=[Vector(p)for p in Q['source_wall_ring_xy_m']]
def inpoly(p,ring):
 x,y=p;inside=False
 for a,b in zip(ring,ring[1:]+ring[:1]):
  if (a[1]>y)!=(b[1]>y)and x<(b[0]-a[0])*(y-a[1])/(b[1]-a[1])+a[0]:inside=not inside
 return inside
oldz=Q['source_left_eave_rel_m']-1.35;remove=set();boxes=[]
for i in Q['source_left_front_segment_indices']:
 a,b=P0[i],P0[i+1];d=b-a;L=d.length;d.normalize();n=Vector((d.y,-d.x));mid=(a+b)/2
 if inpoly(mid+n*.4,P0):n=-n
 center=mid+n*.25*.27;ux=Vector((*d,0));uy=Vector((-ux.y,ux.x,0));c=Vector((*center,oldz))
 vs=[c+ux*x*(L+.04)/2+uy*y*.25/2+Vector((0,0,z*.24/2))for z in(-1,1)for y in(-1,1)for x in(-1,1)]
 matches=[]
 for p in me.polygons:
  if p.index in remove or len(p.vertices)!=4:continue
  pp=[Vector(V[j])for j in p.vertices]
  if all(min((v-q).length for q in vs)<.001 for v in pp):matches.append(p.index)
 remove.update(matches)
 # Diagnostic nearest actual geometry only, never alternative removal.
 near=[v for v in V if abs(v[2]-oldz)<.5 and (Vector(v[:2])-center).length<1.2]
 boxes.append({'source_segment':i,'expected_z_m':oldz,'exact_matching_faces':matches,'exact_expected_vertices_m':[list(x)for x in vs],'near_existing_vertex_z_values_m':sorted(set(round(v[2],5)for v in near))})
oldgate=all(len(r['exact_matching_faces'])==6 for r in boxes)and len(remove)==102
# Source wall contact along actual concave facade above central lintel,
# below the candidate old thin box, every mapped source segment.
U=Vector((.713898831883992,-.7002488542187496));contact=[]
for i in Q['source_left_front_segment_indices']:
 a=(P0[i]+P0[i+1])*.5;z=47.8;o=Vector((*(a+U*.8),z));h=cast(o,Vector((-U.x,-U.y,0)),2.0);err=(Vector(h['xyz_m'])-Vector((*a,z))).length if h else None
 contact.append({'source_segment':i,'target_m':[*a,z],'actual':h,'source_contact_residual_m':err,'pass':bool(h and h['object']=='palace_stone'and err<.004)})
contactgate=all(r['pass']for r in contact)
tops=[]
for p in Q['actual_held_top_probes_inside_width']:
 x,y,z=p['source_xyz_m'];h=cast((x,y,100),(0,0,-1),100);top=p['plane_predicted_z_rel_m'];tops.append({'source_probe':p,'actual_old_topdown_hit':h,'old_above_source_top_10cm':bool(h and h['xyz_m'][2]>top+.10)})
topgate=not any(r['old_above_source_top_10cm']for r in tops)
# Fixed source-supported eye priority: prior trocadero_actual, then prior
# palace_reverse. Re-target same actual eye to source left facade center,
# 35mm lens. Candidate visibility/clearance only; never choose by render.
T=Vector((*(np.array(Q['source_wall_ring_xy_m'])[52:54].mean(0)),36.5))
Vnew=np.array(Q['vertices']);nprofile=len(Q['profile_fraction_dz']);samples=[Vector((Vnew[i*nprofile+1]+Vnew[i*nprofile+2])/2)for i in range(0,len(Vnew)//nprofile,4)]
def body(pos):
 rows=[];g=support(pos.x,pos.y)
 if not g or abs(pos.z-g[0]-1.65)>.002:return False,rows
 for i in range(9):
  dx=0 if i==0 else .24*math.cos((i-1)*math.pi/4);dy=0 if i==0 else .24*math.sin((i-1)*math.pi/4);a=support(pos.x+dx,pos.y+dy)
  h=cast((pos.x+dx,pos.y+dy,max(g[0],a[0])+.04),(0,0,1),2.16)if a else None
  rows.append({'dx':dx,'dy':dy,'ground':a,'clearance':h,'pass':bool(a and abs(a[0]-g[0])<.15 and not h)})
 return all(r['pass']for r in rows),rows
def check(pos,rot):
 ok,rows=body(pos);inside=0;open0=0
 for t in samples:
  v=rot.inverted()@(t-pos)
  if v.z>=0:continue
  x=v.x/-v.z/(36/70);y=v.y/-v.z/((36/70)*9/16)
  if abs(x)<=1 and abs(y)<=1:
   inside+=1;d=t-pos;h=cast(pos,d.normalized(),float(d.length)-.1)
   if h is None:open0+=1
 return {'position_m':list(pos),'rotation':list(rot.to_euler()),'lens_mm':35.,'body_gate':ok,'actual_body_probes':rows,'source_outer_samples_total':len(samples),'inframe':inside,'old_scene_open_to_source_outer':open0,'gate':bool(ok and inside>=.70*len(samples) and open0>=.70*len(samples))}
views={}
for name in ('trocadero_actual','palace_reverse'):
 cam=bpy.data.objects['AUDIT '+name];pos=cam.matrix_world.translation.copy();rot=(T-pos).to_track_quat('-Z','Y')
 fixed=check(pos,rot);d=rot@Vector((1,0,0));d.z=0;d.normalize();p2=pos+d*2.;g=support(p2.x,p2.y)
 if g:p2.z=g[0]+1.65
 trans=check(p2,rot)if g else {'gate':False,'reason':'no supported translated eye'}
 views[name]={'fixed':fixed,'translated':trans}
chosen=next((k for k,v in views.items()if v['fixed']['gate']and v['translated']['gate']),None)
O={'source_CP97_geometry_sha256':sha(q),'source_CP91_selected':'9701451d1a22cf85ab7c7287b0787461e8c52724','source_old_exact_ledge_faces':boxes,'exact_old_ledge_faces_count':len(remove),'old_ledge_gate':oldgate,'source_wall_contact_checks':contact,'source_wall_contact_gate':contactgate,'source_held_top_old_hits':tops,'source_held_top_nonocclusion_gate':topgate,'actual_prior_central_glaze':cent,'actual_prior_right_flank':flank,'actual_prior_right_roof':roof,'actual_prior_CP91_controls':[417,912,692,154,74,2,160,876],'source_view_target_world_m':list(T),'prior_camera_candidates':views,'predeclared_selected_camera_name':chosen,'native_preflight_gate':bool(oldgate and contactgate and topgate and chosen),'limits':'Read-only actual CP91 replay and source-contact/supported-view qualification. No candidate placement, no render or new walkway access. Existing old box exact identity required; no arbitrary face removal. Source ledge top measured, lower fascia modeled/documentary inference, no ornament.'}
with gzip.open(F/'left_palace_cornice_native_preflight_cp97.json.gz','wt')as f:json.dump(O,f,separators=(',',':'))
print('CP97 native gates',oldgate,len(remove),contactgate,topgate,'chosen',chosen,flush=True)
print('camera results',{k:{v:(a.get('body_gate'),a.get('inframe'),a.get('old_scene_open_to_source_outer'),a.get('gate'))for v,a in q.items()}for k,q in views.items()},flush=True)
print('old box counts',[len(x['exact_matching_faces'])for x in boxes],'contacts',[r['source_contact_residual_m']for r in contact],'top occluded',sum(x['old_above_source_top_10cm']for x in tops),flush=True)
