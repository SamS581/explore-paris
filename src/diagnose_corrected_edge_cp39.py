"""Light analytic source/candidate triangle ray diagnosis at changed raw
pixels. Not a full Blender path-traced object audit; other modeled geometry
and material/shadow contributions excluded. No renderer load.
"""
import pathlib,json,collections
import numpy as np
from PIL import Image
import terrace_cp2 as T
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
a=np.load(D/'lidar_joined_ground_cp8.npz');v=a['vertices'];f=np.vstack([a['faces'],np.load(D/'adaptive_ground_gap_faces_cp9.npz')['faces']])
C=np.load(D/'path_material_exact_cp13.npz');W=np.load(D/'path_material_exact_welded_cp20.npz');keep=np.ones(len(f),bool);keep[C['replace_face_indices']]=False
f=np.vstack([f[keep],W['new_faces']]);v=np.vstack([v,W['vertices_new']]).astype(float)
cut=np.load(D/'east_flank_apron_edge_corrected_cp39.npz');rm=set(cut['removed_face_indices'].tolist())
# Small source area only; include geometry up to 5m around the seam.
tri=v[f];st=(tri[:,:,:2]-T.A)@np.array([T.U,T.V]).T
sel=np.flatnonzero((st[:,:,0].min(1)<57)&(st[:,:,0].max(1)>45)&(st[:,:,1].min(1)<32)&(st[:,:,1].max(1)>5))
orig=tri[sel];ix=np.array([i for i in sel if int(i)not in rm])
vv=np.vstack([v,cut['new_vertices']]);fr=vv[cut['new_faces']]
rest=cut['apron_vertices'][cut['apron_faces']]
sv=cut['transition_vertices'];sf=cut['transition_faces'];seam=sv[np.vstack([sf[:,[0,1,2]],sf[:,[0,2,3]]])]
candidate=np.vstack([tri[ix],fr,rest,seam]);names=np.r_[np.repeat('unaffected',len(ix)),np.repeat('outside_fragment',len(fr)),np.repeat('restored_quadratic',len(rest)),np.repeat('height_join',len(seam))]
cam=next(q for q in json.load(open(F/'scene_audit_cp37.json'))['camera_checks']if q['name']=='lower_a_translate2m');o=np.array(cam['position_m']);front=np.array(cam['target_m'])-o;front/=np.linalg.norm(front);right=np.cross(front,[0,0,1]);right/=np.linalg.norm(right);up=np.cross(right,front)
def ray(x,y):
 r=front+right*((x+.5)/640-.5)*36/27+up*(.5-(y+.5)/360)*36/27*360/640
 return r/np.linalg.norm(r)
def hit(tri,r):
 e1=tri[:,1]-tri[:,0];e2=tri[:,2]-tri[:,0];p=np.cross(r,e2);det=np.sum(e1*p,axis=1);safe=np.abs(det)>1e-10;inv=np.zeros(len(det));inv[safe]=1/det[safe];tv=o-tri[:,0];u=np.sum(tv*p,axis=1)*inv;q=np.cross(tv,e1);w=(q@r)*inv;dist=np.sum(e2*q,axis=1)*inv
 ok=safe&(u>=-1e-7)&(w>=-1e-7)&(u+w<=1+1e-7)&(dist>1e-4)
 if not np.any(ok):return None
 i=int(np.argmin(np.where(ok,dist,np.inf)));p=o+r*dist[i];return i,p,float(dist[i])
im0=np.array(Image.open(F/'lower_a_translate2m_day_raw_cp34.png').convert('RGB')).astype(float)
im=np.array(Image.open(F/'lower_a_translate2m_day_raw_cp37.png').convert('RGB')).astype(float)
px=[]
for y in range(299,306):
 for x in range(103,174):
  if im[y,x].mean()-im0[y,x].mean()<-20:px.append((x,y))
assert len(px)>5
rows=[]
for x,y in px:
 r=ray(x,y);h0=hit(orig,r);h1=hit(candidate,r)
 def pack(h,old):
  if h is None:return None
  i,p,d=h;return {'type':'original_source' if old else names[i],'local_hit_m':p.tolist(),'station_cross_m':list(T.station(p[:2])),'distance_m':d,'triangle':int(sel[i]) if old else int(i)}
 rows.append({'pixel':[x,y],'old_luma':float(im0[y,x].mean()),'new_luma':float(im[y,x].mean()),'before':pack(h0,True),'after':pack(h1,False)})
counts=collections.Counter(q['after']['type']if q['after']else 'source_miss'for q in rows)
out={'diagnostic':'Analytic frozen CP37 camera ray against corrected CP39 local source/cut/restored/seam triangles. No Blender scene load. Not actual full-scene object/path-trace identity; source miss may be background object.', 'selection':'All pixels in predeclared x103..173,y299..305 seam box with darker >20 RGB8 mean vs CP34.','pixel_count':len(rows),'first_source_categories':dict(counts),'rows':rows,'local_triangle_counts':[len(orig),len(candidate)]}
(F/'cp39_seam_predicted_cp39.json').write_text(json.dumps(out,indent=2)+'\n');print(out['pixel_count'],counts)
