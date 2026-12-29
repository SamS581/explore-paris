"""Optional integrated CP13/17 topology compatibility. Merge only new
subdivision vertices coincident within 50 micrometres with existing or
new vertices. Never alter base coordinates or merge base vertices. Exact
source geometry preserved to source float precision, not mathematically
identical after micrometre rounding; test before integration.
"""
import numpy as np
from scipy.spatial import cKDTree
def weld(base,new,faces,tol=5e-5):
 base=np.asarray(base,float);new=np.asarray(new,float);faces=np.asarray(faces,int)
 dist,idx=cKDTree(base).query(new,workers=1)
 par=np.arange(len(new),dtype=int)
 def root(i):
  while par[i]!=i:
   par[i]=par[par[i]];i=par[i]
  return i
 for a,b in cKDTree(new).query_pairs(tol,output_type='ndarray'):
  i,j=root(a),root(b)
  if i!=j:par[max(i,j)]=min(i,j)
 groups={}
 for i in range(len(new)):groups.setdefault(root(i),[]).append(i)
 out=[];remap=np.empty(len(new),int)
 for members in groups.values():
  orig={int(idx[i])for i in members if dist[i]<=tol}
  if len(orig)>1:raise ValueError('Ambiguous nearby base vertices; do not weld')
  if orig:k=orig.pop()
  else:k=len(base)+len(out);out.append(new[members[0]])
  remap[members]=k
 vertices=np.vstack([base,np.asarray(out).reshape(-1,3)])
 f=remap[faces]
 if np.any(np.sort(f,axis=1)[:,1:]==np.sort(f,axis=1)[:,:-1]):raise ValueError('Subdivision triangle degenerated')
 displacement=np.linalg.norm(vertices[remap]-new,axis=1)
 if displacement.max()>tol:raise ValueError('Nontransitive tolerance overrun')
 def area(x):return abs(np.cross(x[:,1,:]-x[:,0,:],x[:,2,:]-x[:,0,:])[:,2])/2
 a0=area(new[faces]);a1=area(vertices[f])
 assert abs(a0.sum()-a1.sum())<.01
 return vertices,f,{'original_base_vertices':len(base),'new_vertices_pre_weld':len(new),'new_vertices_post_weld':len(out),'faces':len(f),'maximum_vertex_displacement_m':float(displacement.max()),'sum_projected_area_abs_change_m2':float(abs(a0.sum()-a1.sum())),'sum_perface_projected_area_delta_m2':float(abs(a0-a1).sum()),'limits':'Optional source float-rounding topology weld to permit physically continuous shading across material subdivision. No base coordinate alterations, no demonstrated appearance until actual tests.'}
if __name__=='__main__':
 import pathlib,json
 R=pathlib.Path(__file__).resolve().parents[1];base=np.load(R/'data/lidar_joined_ground_cp8.npz');C=np.load(R/'data/path_material_exact_cp13.npz')
 v,f,p=weld(base['vertices'],C['new_vertices'],C['new_faces'])
 (R/'proof/path_split_weld_cp20.json').write_text(json.dumps(p,indent=2)+'\n');print(json.dumps(p,indent=2))
