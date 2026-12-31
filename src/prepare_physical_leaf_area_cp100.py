"""CP100 source-occupancy physical leaf area and no-alpha geometry.
No image-derived density tuning. Source training XYZ determines occupied
0.5m cells within .8m; held returns only test support after construction.
Reference temperate urban LAI analogues, not measured Paris individual LAI.
CP99 source geometry, exact branches and actual grounding retained.
"""
import pathlib,json,gzip,hashlib,numpy as np,math
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
g=D/'visible_palace_crown_geometry_cp99.json.gz';j=F/'visible_palace_crown_native_preflight_cp99.json.gz'
assert sha(g)=='d60e5b64dce52eaada78b0106dbd9de8fd9a1850b6923eab8d4fee934f052f1b' and sha(j)=='1ac5a07f5efdff11d10c8f3cd5e2e5d36e1aa0c76b7141a5da7b067aa01d0467'
G=json.load(gzip.open(g));J=json.load(gzip.open(j));assert J['source_native_contact_gate']
M={m['osm_id']:m for m in G['models']}
def hull(a):
 p=sorted(set(map(tuple,a)))
 def cross(o,a,b):return (a[0]-o[0])*(b[1]-o[1])-(a[1]-o[1])*(b[0]-o[0])
 def part(seq):
  out=[]
  for v in seq:
   while len(out)>1 and cross(out[-2],out[-1],v)<=0:out.pop()
   out.append(v)
  return out
 h=np.array(part(p)[:-1]+part(reversed(p))[:-1]);return float(abs(np.sum(h[:,0]*np.roll(h[:,1],-1)-h[:,1]*np.roll(h[:,0],-1)))/2)
def unit(a):return a/np.maximum(1e-12,np.linalg.norm(a,axis=-1,keepdims=True))
def nearest(a,b,step=128):
 return np.concatenate([np.sqrt(np.min(np.sum((a[k:k+step,None,:]-b[None,:,:])**2,axis=2),axis=1))for k in range(0,len(a),step)])
# 4-triangle folded individual leaf, no alpha card.
# Spherical/varied leaf normals, broadleaf generic or palmately compound Aesculus.
def make_batch(center,n,u,v,rng,generic):
 N=len(center)
 if generic:
  o=center[:,None,:];axis=u[:,None,:];w=v[:,None,:];norm=n[:,None,:]
  L=rng.uniform(.09,.13,(N,1));W=L*rng.uniform(.56,.69,(N,1))
 else:
  angles=np.array([-1.13,-.57,0,.57,1.13])[None,:]+rng.uniform(-.12,.12,(N,5))
  axis=np.cos(angles)[:,:,None]*u[:,None,:]+np.sin(angles)[:,:,None]*v[:,None,:]
  w=np.cross(n[:,None,:],axis);norm=np.broadcast_to(n[:,None,:],axis.shape)
  o=center[:,None,:]+axis*.012
  L=rng.uniform(.13,.19,(N,5));L*=np.array([.88,.96,1,.96,.88])[None,:];L=np.maximum(L,.13)
  W=L*rng.uniform(.46,.59,(N,5))
 l=L[:,:,None];w0=W[:,:,None]
 a=o;b=o+axis*l*.48+w*w0*.5;c=o+axis*l;d=o+axis*l*.48-w*w0*.5;mid=o+axis*l*.51+norm*w0*.075
 V=np.stack([a,b,c,d,mid],axis=2)
 return V,L,W
def area(V):
 a=V[:,:,4];out=np.zeros(V.shape[:2])
 for i,k in ((0,1),(1,2),(2,3),(3,0)):out+=.5*np.linalg.norm(np.cross(V[:,:,i]-a,V[:,:,k]-a),axis=-1)
 return out.sum(1)
all_arrays={};proof=[]
for q in J['actual_selected']:
 oid=q['osm_id'];m=M[oid];source=q['source_qualified'];train=np.array(source['source_train_canopy_xyz_m']);held=np.array(source['source_held_canopy_xyz_m']);lo,hi=np.array(m['source_envelope_min_max_xyz_m']);generic=q['mutual_municipal_source'] is None
 assert generic==(oid=='node/3098031345')
 # Fixed 0.5m lattice of centers, only cells with a training return within .8m.
 # No inpainting disconnected areas. Cell is an inferred occupied volume, not
 # a measured closed shell or exact biological canopy segmentation.
 axes=[np.arange(math.ceil(lo[k]*2)/2+.25,hi[k],.5)for k in range(3)]
 cells=np.array(np.meshgrid(*axes,indexing='ij')).reshape(3,-1).T
 ct=nearest(cells,train);cells=cells[ct<=.8];assert len(cells)>100
 footprint=hull(train[:,:2]);target_lai=4.0 if generic else 4.5
 goal=footprint*target_lai;goal_tol=.02
 rng=np.random.default_rng(int(oid.split('/')[-1])+100);parts=[];cellids=[];variants=[];lvals=[];wvals=[];cum=0.;leaf_count=0
 for it in range(300):
  idx=rng.integers(0,len(cells),size=1200);center=cells[idx]+rng.uniform(-.235,.235,(len(idx),3))
  n=unit(rng.normal(size=(len(idx),3))+np.array([0,0,.65]));u=unit(np.cross(n,unit(rng.normal(size=n.shape))));v=unit(np.cross(n,u))
  V,L,W=make_batch(center,n,u,v,rng,generic);keep=np.all((V>=lo)&(V<=hi),axis=(1,2,3));V=V[keep];L=L[keep];W=W[keep];idx=idx[keep]
  ar=area(V);cums=np.cumsum(ar)+cum;take=min(len(ar),int(np.searchsorted(cums,goal,side='left'))+1)
  if take:
   V=V[:take];L=L[:take];W=W[:take];ar=ar[:take];idx=idx[:take]
   parts.append(V.reshape(-1,5,3).astype(np.float32));cellids.extend(idx.tolist());variants.append(rng.integers(0,4,size=V.shape[0]*V.shape[1],dtype=np.uint8));lvals.extend(L.ravel().tolist());wvals.extend(W.ravel().tolist());cum+=float(ar.sum());leaf_count+=V.shape[0]*V.shape[1]
  if cum>=goal:break
 assert abs(cum-goal)<=goal*goal_tol and leaf_count<160000,(oid,goal,cum,leaf_count)
 V=np.concatenate(parts);mat=np.concatenate(variants);assert len(V)==len(mat)==leaf_count and V.shape==(leaf_count,5,3)
 assert np.all(V>=lo-.0001)and np.all(V<=hi+.0001)
 # Native held data never determines selection/density. Check occupied cell
 # coverage after construction, not individual leaf surface survey error.
 occupied=cells[np.unique(cellids)];hd=nearest(held,occupied);p90=float(np.quantile(hd,.9));pct=float(np.mean(hd<=1.5));assert p90<=1. and pct>=.95
 # Recompute area from final float32 explicit geometry, no opacity proxy.
 va=V.astype(float);a=va[:,4];actual_area=float(sum(.5*np.linalg.norm(np.cross(va[:,i]-a,va[:,k]-a),axis=-1).sum()for i,k in ((0,1),(1,2),(2,3),(3,0))))
 assert abs(actual_area-goal)<=goal*goal_tol
 k=oid.split('/')[-1];all_arrays['leaf_xyz_'+k]=V;all_arrays['variant_'+k]=mat
 proof.append({'osm_id':oid,'source_qualified_species':q['mutual_municipal_source'],'inferred_source_training_convex_hull_footprint_m2':footprint,'reference_representative_LAI':target_lai,'actual_leaf_area_m2':actual_area,'actual_LAI_geometry_over_source_hull':actual_area/footprint,'leaf_count':leaf_count,'triangle_count':4*leaf_count,'source_occupied_candidate_cells':len(cells),'source_occupied_selected_cells':len(occupied),'held_nearest_occupied_cell_p90_m':p90,'held_within1p5m_fraction':pct,'leaf_length_min_max_m':[min(lvals),max(lvals)],'leaf_width_min_max_m':[min(wvals),max(wvals)],'actual_branch_sections_unchanged':len(m['branch_segments']),'source_footprint_limit':'Convex hull of associated training canopy points, not exact crown ground area.'})
p=D/'visible_palace_physical_leaf_geometry_cp100.npz';np.savez_compressed(p,**all_arrays)
O={'CP99_exact_source_geometry_sha256':sha(g),'CP99_native_preflight_sha256':sha(j),'source_geometry_npz_sha256':sha(p),'source_geometry_npz_bytes':p.stat().st_size,'source_density_reference':'Fini et al. 2023, Science of the Total Environment 903,166198, Fig1 https://air.unimi.it/retrieve/65fb8401-a7b2-4e5b-a20c-a0036f505c09/STOTEN%20CO2assimilation%20and%20storage%202023.pdf#page=7 ; Aesculus park/street approx5/3.9, other depicted urban broadleaf approximately3.2–4.9. Generic LAI4 and Aesculus4.5 fixed before geometry.','source_leaf_optics_reference':'Hagemeier and Leuschner 2019 Forests10:925 https://www.mdpi.com/1999-4907/10/10/925 Table6, measured temperate sun-leaf broadleaf spectrum integrated PAR transmitted ~3–7% and specular-inclusive reflectance ~19–21%; energy-inspired RGB material approximation, not exact measured leaf reflectance.','source_leaf_shape_ref':'Original CP88/CP80 physical leaf shape manifests, RHS Aesculus https://www.rhs.org.uk/plants/585/aesculus-hippocastanum/details ; generic not precise species.','models':proof,'limits':'Physical geometry leaf area divided by source training hull, representative density analogue; not measured Paris individual LAI or true biological leaf geometry. Source held occupancy proximity is independent same-flight block validation, not individual leaf error. Inferred branch interior remains CP99 unchanged. No source photograph pixels or alpha cards. Native actual render/physical validation separate.'}
(F/'physical_leaf_area_source_gate_cp100.json').write_text(json.dumps(O,indent=2)+'\n')
print('PASS CP100 physical leaf geometry',[(m['osm_id'],m['leaf_count'],m['triangle_count'],m['actual_LAI_geometry_over_source_hull'],m['held_nearest_occupied_cell_p90_m'],m['held_within1p5m_fraction'])for m in proof],sha(p),p.stat().st_size)
