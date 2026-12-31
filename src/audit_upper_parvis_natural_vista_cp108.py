"""CP108 source-defined natural turn toward central upper Parvis.
Exact CP100 two validated walking-eye positions + opposite mapped tower axis.
Read-only first-hit relevance on full screen grid, no camera optimization,
no render/mutation, and no new paving qualification or placement."""
import sys,pathlib,json,gzip,hashlib,math,collections,numpy as np
from mathutils import Vector,Euler
import bpy
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def gitblob(p):
 q=p.read_bytes();return hashlib.sha1(b'blob '+str(len(q)).encode()+b'\0'+q).hexdigest()
m=D/'terrace_osm_odbl.json';assert gitblob(m)=='5c996531a0620958976ed17a94554ccbef624d0c';M=json.load(open(m))
axis=-np.array(M['axis']['toward_tower_unit_xy']);assert np.linalg.norm(axis)-1<1e-8
P=np.array(next(r['points_m']for r in M['paving_areas']if r['source']=='way/79749382'))
Q=F/'west_pavilion_native_identity_cp102.json.gz';assert sha(Q)=='a4086ac6e780db7dc442d01157cc05207d6e33491f0bd71ff4c040b8a44a4c06';J=json.load(gzip.open(Q))
rp=R/'src/audit_west_pavilion_native_identity_cp102.py';z=rp.read_bytes();assert gitblob(rp)=='9a19a2907d6e9bea71760a50751276f6a3e83c6b'
s=z.decode();marker="with gzip.open(F/'west_pavilion_native_identity_cp102.json.gz','wt')";assert s.count(marker)==1
E={'__file__':str(rp),'__name__':'__main__'};exec(compile(s[:s.index(marker)],str(rp),'exec'),E);assert E['O']==J
C=E['G'];G=C['G'];H=C['H'];S=bpy.context.scene
# Turn opposite source tower axis, level horizon, 35mm lens unchanged.
# Fixed initial point is mapped connector start; exact secondary eye already
# physically validated in CP100, 2m displacement independent of new targets.
direction=Vector((float(axis[0]),float(axis[1]),0.))
rot=direction.to_track_quat('-Z','Y')
S.camera.data.lens=35.;frame=S.camera.data.view_frame(scene=S);xmin=min(q.x/-q.z for q in frame);xmax=max(q.x/-q.z for q in frame);ymin=min(q.y/-q.z for q in frame);ymax=max(q.y/-q.z for q in frame)
def inside(poly,X,margin=0):
 b=np.zeros(len(X),bool);d=np.full(len(X),np.inf)
 for a,z in zip(poly,np.roll(poly,-1,axis=0)):
  e=z-a;den=e@e
  if den<1e-12:continue
  if e[1]!=0:b^=((a[1]>X[:,1])!=(z[1]>X[:,1]))&(X[:,0]<a[0]+(X[:,1]-a[1])*e[0]/e[1])
  f=np.clip((X-a)@e/den,0,1);d=np.minimum(d,np.linalg.norm(X-a-f[:,None]*e,axis=1))
 return b&(d>=margin)
# Source-only common broad NW repeated small-square field (approximate
# nominal source pixel boundary in both CP106 825x700 epoch crops), excludes
# source building / other open terrace. This is extent, not qualified motif.
NW=np.array([[121,121],[250,57],[382,179],[266,319]],float)
# Actual four large CP107 source nominal motifs, still rejected for current
# prior viewpoint; report separate source extent rather than mix.
q=F/'visible_palace_paving_nominal_source_cp107.json';assert sha(q)=='fd0418cf491d07fa2aa6710c6c71f8c4f31578b3adab14ac7629116537080398'
L=json.load(open(q));motifs=[]
for j in L['source_independent_nominal_motif_fits']:
 a,b=j['epochs'].values();c=(np.array(a['center_world_m'])+b['center_world_m'])/2;rr=(np.array(a['strongest_edge_radii_px'])+b['strongest_edge_radii_px'])*.1
 th=math.radians(-(a['angle_deg_image']+b['angle_deg_image'])/2);R0=np.array([[math.cos(th),-math.sin(th)],[math.sin(th),math.cos(th)]])
 motifs.append((c,R0,float(rr[-1])))
rows=[];cams=[];counts={}
for name,p in [('fixed',E['A']['camera']),('translated',E['B']['camera'])]:
 pos=np.array(p['position_m']);g=H['support'](*pos[:2]);assert g and abs(pos[2]-g[0]-1.65)<.002 and g[1]==p['ground'][1]
 for r in p['body_probes']:
  xy=pos[:2]+[r['dx'],r['dy']];a=H['support'](*xy);assert a and a[1]==r['ground'][1]and abs(a[0]-r['ground'][0])<.001
  assert E['cast']((*xy,max(g[0],a[0])+.04),(0,0,1),2.16)is None
 cams.append({'name':name,'position_m':pos.tolist(),'rotation':list(rot.to_euler()),'look_direction_xy':axis.tolist(),'eye_height_m':1.65,'lens_mm':35.,'exposure':p['exposure'],'resolution':[640,360],'samples':10,'ground':p['ground'],'body_probes':p['body_probes']})
 c=collections.Counter()
 for y in range(5,360,10):
  for x in range(5,640,10):
   d=(rot@Vector((xmin+(x+.5)/640*(xmax-xmin),ymax-(y+.5)/360*(ymax-ymin),-1))).normalized();h=E['cast'](pos,d)
   flags={'mapped_upper_stone':False,'NW_repeated_field_nominal_extent':False,'large_CP107_motif_nominal_extent':False}
   if h and h['object'].startswith('IGN terrain') and h['material']=='Stone paving approximation' and np.dot(h['normal'],d)<0:
    xy=np.array(h['xyz_m'][:2]);px=(xy-[-520,495])*[5,-5]
    flags['mapped_upper_stone']=bool(inside(P,xy[None,:],1.)[0])
    flags['NW_repeated_field_nominal_extent']=flags['mapped_upper_stone'] and bool(inside(NW,px[None,:],3.)[0])
    flags['large_CP107_motif_nominal_extent']=flags['mapped_upper_stone'] and any(np.max(abs((xy-z)@rr))<=r for z,rr,r in motifs)
   for k,v in flags.items():c[k]+=int(v)
   c['total']+=1;c['miss']+=int(h is None)
   rows.append({'camera':name,'pixel_xy':[x,y],'origin_m':pos.tolist(),'direction':list(d),'actual':h,**flags})
 assert c['total']==2304
 counts[name]=dict(c)
# A substantial naturally visible source field is required before spending
# effort on independent motif trace; no viewpoint search or adaptation.
gate=all(q['NW_repeated_field_nominal_extent']>=200 for q in counts.values())
O={'source_CP102_sha256':sha(Q),'source_CP107_nominal_sha256':sha(q),'source_mapped_parvis_git_blob':gitblob(m),'source_axis_turn_heading_xy':axis.tolist(),'cameras':cams,'source_NW_field_nominal_pixel_extent':NW.tolist(),'view_counts':counts,'predeclared_NW_source_view_relevance_gate':bool(gate),'rows':rows,'limits':'Actual original CP100 selected scene replay read-only. Fixed natural mapped upper-Parvis heading, no camera search, no actual render. NW source extent from visible two epoch aerial overview, no surveyed coordinates or selected individual motifs. Counts are relevance only; separate source geometric cross-epoch qualification and actual fixed comparison needed if gate passes.'}
with gzip.open(F/'upper_parvis_natural_vista_identity_cp108.json.gz','wt')as out:json.dump(O,out,separators=(',',':'))
print('CP108 natural reverse tower axis exact 1.65m eyes',counts,'NW source relevance',gate,flush=True)
