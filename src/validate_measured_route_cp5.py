"""Check the exact measured-only source TIN at route centers before rendering.
No interpolation outside accepted triangles. Actual Blender clearance is separate.
"""
import pathlib,json,math
import numpy as np
from scipy.spatial import cKDTree
import terrace_cp2 as t
ROOT=pathlib.Path(__file__).resolve().parents[1];M=np.load(ROOT/'data/lidar_ground_mesh_cp5_05m.npz');V=M['vertices'].astype(float);F=M['faces'];P=V[F]
tree=cKDTree(P[:,:,:2].mean(1));B=(*V[:,:2].min(0),*V[:,:2].max(0))
def query(xy):
 dd,ix=tree.query(xy,k=48);q=P[ix];a=q[:,0,:2];b=q[:,1,:2]-a;c=q[:,2,:2]-a;w=np.asarray(xy)-a;det=b[:,0]*c[:,1]-b[:,1]*c[:,0];u=(w[:,0]*c[:,1]-w[:,1]*c[:,0])/det;v=(b[:,0]*w[:,1]-b[:,1]*w[:,0])/det
 good=np.where((u>=-1e-7)&(v>=-1e-7)&(u+v<=1+1e-7))[0]
 if not len(good):return None
 j=good[0];return float(q[j,0,2]+u[j]*(q[j,1,2]-q[j,0,2])+v[j]*(q[j,2,2]-q[j,0,2]))
route=t.DATA['connector']['points_m'];points=[];dist=0
for a,b in zip(route,route[1:]):
 L=math.dist(a,b);n=max(1,math.ceil(L/.5))
 for i in range(n):
  p=tuple(x+(y-x)*i/n for x,y in zip(a,b));points.append((dist+i/n*L,p))
 dist+=L
points.append((dist,tuple(route[-1])))
inside=[(d,p,query(p))for d,p in points if B[0]<=p[0]<=B[2]and B[1]<=p[1]<=B[3]]
adjacent=[(a,b,abs(a[2]-b[2]))for a,b in zip(inside,inside[1:])if a[2]is not None and b[2]is not None and b[0]-a[0]<.6]
cams={'fixed_trocadero':tuple(t.A),'lower_a':tuple(np.array(route[9])*.72+np.array(route[10])*.28),'lower_b':tuple(np.array(route[9])*.28+np.array(route[10])*.72)}
cam={k:{'xy_m':p,'measured_support_rel_m':query(p)}for k,p in cams.items()}
res={'basis':'Actual accepted measured ground TIN triangles only (no source fallback or guessed treads), sample spacing 0.5m on mapped connector plane','full_connector_samples':len(points),'within_crop_samples':len(inside),'measured_supported_centers':sum(q[2]is not None for q in inside),'unsupported_centers':sum(q[2]is None for q in inside),'adjacent_support_jumps_gt_.30m':sum(a[2]>.30 for a in adjacent),'maximum_adjacent_support_change_m':max((a[2]for a in adjacent),default=None),'camera_measurements':cam,'unsupported_examples':[(d,p)for d,p,z in inside if z is None][:12],'large_adjacent_change_examples':[{'a':a,'b':b,'difference_m':dz}for a,b,dz in adjacent if dz>.30][:15],'limits':'Actual terrain surface support only; no avatar or path navigation validation. Measured ground includes slopes and stair approximations, not guaranteed individual physical tread centers. No unsupported mesh regions filled.'}
(ROOT/'proof'/'lidar_measured_route_cp5.json').write_text(json.dumps(res,indent=2)+'\n')
print('measured crop center support',res['measured_supported_centers'],'/',len(inside),'adjacent jumps>.30',res['adjacent_support_jumps_gt_.30m'],'max',res['maximum_adjacent_support_change_m']);print(cam)
