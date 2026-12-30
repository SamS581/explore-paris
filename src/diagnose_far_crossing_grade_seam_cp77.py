"""CP77 diagnostic only: source grade taper to exact prior CP74 physical top. No mesh or selection. Three widths are diagnostic, not tuned visual outputs."""
import numpy as np,json,gzip,terrace_cp2 as T
from shapely.geometry import Polygon,Point,shape
from shapely.strtree import STRtree
from shapely.ops import unary_union
J=json.load(open('data/far_crossing_curb_source_cp77.json'));U=shape(J['source_union_geojson']);A=np.load('data/actual_distal_grade_cell_mesh_cp71_cp72.npz');H=json.load(open('data/distal_root_grade_candidate_cp73.json'));V=A['root_face_xyz'].astype(float);z={int(i):z for i,z in H['old_root_changes_z'].items()}
for j,f in enumerate(A['root_face_vertex_ids']):
 for k,i in enumerate(f):
  if int(i)in z:V[j,k,2]=z[int(i)]
V[:,:,:2]=np.array([[T.station(q)for q in f[:,:2]]for f in V]);P=[Polygon(f[:,:2])for f in V];t=STRtree(P)
Q=json.load(gzip.open('data/actual_distal_grade_cell_geometry_cp71_cp72.json.gz','rt'))['objects'];C=json.load(gzip.open('data/outer_crosswalk_candidate_cp74.json.gz','rt'));clips={(r['object'],r['face_id']):r for r in C['exact_proxy_face_clips']};PV=[];PI=[]
for n in ['road','paving']:
 for r in Q[n]['local_faces']:
  i=r['face_id'];f=np.array(r['xyz']);k=(n,i)
  fs=[np.array(a)for a in clips[k]['outside_residual_triangles_xyz']]if k in clips else [f[[0,j,j+1]]for j in range(1,len(f)-1)]
  for a in fs:
   a[:,:2]=np.array([T.station(q)for q in a[:,:2]]);g=Polygon(a[:,:2])
   if g.area>1e-10:PV.append(a);PI.append(k)
PV=np.array(PV);pt=STRtree([Polygon(f[:,:2])for f in PV])
F=np.array(J['road']['triangles_xyz_sc_m']+J['sidewalk']['triangles_xyz_sc_m']+J['curb_triangles_xyz_sc_m']);ft=STRtree([Polygon(f[:,:2])for f in F])
def hit(p,tree,v):
 a=[]
 for i in tree.query(p,predicate='intersects'):
  f=v[int(i)];a.append((float(np.r_[p.x,p.y,1]@np.linalg.solve(np.c_[f[:,:2],np.ones(3)],f[:,2])),int(i)))
 return max(a)if a else(None,None)
def rec(x):
 p=Point(x);g,_=hit(p,t,V);pro,i=hit(p,pt,PV);src,_=hit(p,ft,F);old=max(a for a in [g,pro]if a is not None);d=U.boundary.distance(p)
 return g,pro,src,old,d, None if i is None else PI[i]
# seam candidate at widths .6,1,1.6. No selection post hoc: diagnostics only.
for w0 in [.6,1.,1.6]:
 for n in ['road','sidewalk']:
  rows=[]
  for r in J[n]['source_held_rows']:
   g,p,s,o,d,i=rec(r[1:3]);w=np.clip(d/max(w0,abs(s-o)/.15),0,1);w=w*w*(3-2*w);new=o+w*(s-o);rows.append([r[3],o,new,s,w])
  q=np.array(rows);print(w0,n,'n',len(q),'old',np.quantile(abs(q[:,0]-q[:,1]),[.5,.9]).round(3),'new',np.quantile(abs(q[:,0]-q[:,2]),[.5,.9]).round(3),'maxworsening',max(abs(q[:,0]-q[:,2])-abs(q[:,0]-q[:,1])).round(3))
 D=[]
 for r in J['raw_dark_source_support_rows']:
  g,p,s,o,d,i=rec(r['source_sc_m']);w=np.clip(d/max(w0,abs(s-o)/.15),0,1);w=w*w*(3-2*w);new=o+w*(s-o);D.append([g,p or g,s,o,d,new,w])
 d=np.array(D);print('dark',w0,'raise above proxy min p50 max',np.quantile(d[:,5]-d[:,1],[0,.5,1]).round(3),'source error',np.quantile(abs(d[:,5]-d[:,2]),[.5,.9]).round(3),'low',sum(d[:,5]<d[:,1]+.015))
