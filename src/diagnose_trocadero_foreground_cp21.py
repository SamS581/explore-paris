"""Source-only ray diagnosis of obvious CP20 foreground image regions.
No Blender or render: intersect actual source terrain/observed wall meshes.
Does not account for all modeled materials and synthetic objects, so report
closest measured geometry only, not exact framebuffer object identity.
"""
import json,pathlib,numpy as np
ROOT=pathlib.Path(__file__).resolve().parents[1];D=ROOT/'data';F=ROOT/'proof'
cam=json.load(open(F/'scene_audit_cp20.json'))['camera_checks'][0]
o=np.array(cam['position_m']);target=np.array(cam['target_m']);d=target-o;d=d/np.linalg.norm(d);right=np.cross(d,[0,0,1]);right/=np.linalg.norm(right);up=np.cross(right,d)
def triangles(v,f):
 out=[]
 for q in f:
  for i in range(1,len(q)-1):out.append([q[0],q[i],q[i+1]])
 return v[np.array(out,int)]
data=[]
A=np.load(D/'lidar_joined_ground_cp8.npz');V=A['vertices'];Fa=np.concatenate([A['faces'],np.load(D/'adaptive_ground_gap_faces_cp9.npz')['faces']])
T=V[Fa]
# Near source region <=85m XY.
mask=np.all(T[:,:,:2].min(axis=1)<o[:2]+85,axis=1)&np.all(T[:,:,:2].max(axis=1)>o[:2]-85,axis=1)
data.append(('source_terrain',T[mask]))
for n in ('measured_piers_cp6','measured_wall_secondary_cp6','measured_lateral_walls_cp7','measured_cap_connection_cp7'):
 a=np.load(D/(n+'.npz'))
 if 'vertices'in a:data.append((n,triangles(a['vertices'],a['faces'])))
 else:
  for p in ('cap','ledge'):
   data.append((n+'_'+p,triangles(a[p+'_vertices'],a[p+'_faces'])))
def ray(p):
 x,y=p;r=d+right*((x+.5-320)*36/640/30)+up*((180-y-.5)*36/640/30);r/=np.linalg.norm(r)
 return r
def intersect(T,r):
 a=T[:,0];e1=T[:,1]-a;e2=T[:,2]-a;h=np.cross(r,e2);aa=(e1*h).sum(1);good=abs(aa)>1e-9;rec=np.zeros(len(T));rec[good]=1/aa[good]
 ss=o-a;u=(ss*h).sum(1)*rec;q=np.cross(ss,e1);v=(r*q).sum(1)*rec;t=(e2*q).sum(1)*rec;ok=good&(u>=-1e-6)&(v>=-1e-6)&(u+v<=1+1e-6)&(t>0)
 if not ok.any():return None
 t=np.min(t[ok]);return float(t), (o+r*t).tolist()
out=[]
for y in (330,340,350,358):
 for x in (12,45,75,130,225,282,315,350,400,510,620):
  r=ray((x,y));hits=[]
  for name,T in data:
   q=intersect(T,r)
   if q:hits.append({'source':name,'depth_m':q[0],'xyz_m':q[1]})
  hits.sort(key=lambda z:z['depth_m']);out.append({'pixel_xy':[x,y],'closest_source':hits[:1],'behind_source':hits[1:2]})
j={'camera':'CP20 fixed Trocadero exact camera (not current walking eye)','pixel_regions':'44 predeclared diagnostic rays in bottom and near-bottom image, including visually dark foreground blocks and neighboring surfaces','records':out,'limits':'Source-only intersection, does not include all actual renderer meshes/materials. Nearest known source is not guaranteed visible framebuffer object. No invented ground closure.'}
(F/'trocadero_source_ray_diagnosis_cp21.json').write_text(json.dumps(j,indent=2)+'\n')
for r in out:
 print(r['pixel_xy'],r['closest_source'][0]['source'] if r['closest_source'] else 'NONE',np.round(r['closest_source'][0]['xyz_m'],2) if r['closest_source'] else '')
