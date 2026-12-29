"""Create bounded CP30 independently fitted mineral cap/retaining geometry
and exact exclusion cuts, based on CP26 staircase. CP29 materials excluded.
The vertical wall profiles are modeled inferences from source top and base."""
import json,pathlib,numpy as np
from shapely.geometry import Polygon
from terrace_cut_cp3 import clip,area
import terrace_cp2 as T
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';P=R/'proof'
FIT=json.load(open(P/'stair_flank_cap_fit_cp30.json'));SF=np.load(D/'mapped_lower_stair_cp26.npz');SC=np.load(D/'mapped_lower_stair_cut_cp26.npz');STAIR=json.load(open(P/'mapped_lower_stair_fit_cp26.json'))
a=np.load(D/'lidar_joined_ground_cp8.npz');v=a['vertices'];f=np.vstack([a['faces'],np.load(D/'adaptive_ground_gap_faces_cp9.npz')['faces']]);C=np.load(D/'path_material_exact_cp13.npz');W=np.load(D/'path_material_exact_welded_cp20.npz');keep=np.ones(len(f),bool);keep[C['replace_face_indices']]=False;flags=np.zeros(len(f),bool);flags[C['whole_inside_indices']]=True
f=np.vstack([f[keep],W['new_faces']]);flags=np.r_[flags[keep],C['new_inside_flags']];v=np.vstack([v,W['vertices_new']]).astype(float)
keep=np.ones(len(f),bool);keep[SC['removed_face_indices']]=False;f=np.vstack([f[keep],SC['new_faces']]);flags=np.r_[flags[keep],SC['new_inside_flags']];v=np.vstack([v,SC['new_vertices']])
stair_poly=Polygon(SF['outline_xy_m'])
newv=[];newf=[];newflags=[];rm=[];capv=[];capf=[];audit=[]
e=v[f,:2]
def pred(q,s,c,role):
 p=q[role+'_plane_coefficients'];o=q[role+'_plane_origin_s_cross_m'];return p[0]+p[1]*(s-o[0])+p[2]*(c-o[1])
def addface(points):
 i=len(capv);capv.extend(points);capf.append([i,i+1,i+2,i+3])
def xyz(s,c,z):return [*T.xy(s,c),z]
for q in FIT['records']:
 name=q['side'];lo,hi=q['station_extent_m'];a,b=q['front_plan_line_station_cross_m'];outer=q['inferred_outer_cap_edge_cross_m']
 front=lambda s:a[1]+(s-a[0])/(b[0]-a[0])*(b[1]-a[1])
 a0,a1,b0,b1=(lo,front(lo)),(hi,front(hi)),(lo,outer),(hi,outer)
 ring=[T.xy(*x)for x in [a0,a1,b1,b0]];poly=Polygon(ring)
 assert poly.is_valid and poly.intersection(stair_poly).area<1e-5
 if not poly.exterior.is_ccw:ring=ring[::-1]
 low=np.min(ring,0);high=np.max(ring,0);sel=np.flatnonzero(np.all(e.max(1)>=low,1)&np.all(e.min(1)<=high,1))
 removed=affected=preserved=0;count=0
 for i in sel:
  pts=v[f[i]].tolist();inside=pts;out=[]
  for x,y in zip(ring,ring[1:]+ring[:1]):
   fn=lambda p:(y[0]-x[0])*(p[1]-x[1])-(y[1]-x[1])*(p[0]-x[0]);o=clip(inside,fn,False);inside=clip(inside,fn,True)
   if len(o)>=3 and area(o)>1e-10:out.append(o)
   if not inside:break
  if len(inside)<3 or area(inside)<1e-9:continue
  assert int(i)not in rm
  rm.append(int(i));count+=1;removed+=area(inside);affected+=area(pts)
  for p in out:
   for j in range(1,len(p)-1):
    tri=[p[0],p[j],p[j+1]];ar=area(tri)
    if ar<1e-10:continue
    k=len(v)+len(newv);newv+=tri;newf.append([k,k+1,k+2]);newflags.append(bool(flags[i]));preserved+=ar
 assert abs(removed+preserved-affected)<1e-6
 # Make one physically sloped cap surface, then attach individual vertical
 # modeled front panels at each actual stair tread's z. End faces intentionally
 # excluded due unexplained source transition and ornamental pedestal.
 cappts=[xyz(*z,pred(q,*z,'cap'))for z in [a0,a1,b1,b0]]
 # fix upward cap normal
 aa=np.array(cappts);n=np.cross(aa[1]-aa[0],aa[2]-aa[0])
 if n[2]<0:cappts=cappts[::-1]
 addface(cappts)
 sideidx=1 if name=='positive' else 0
 E=np.array([[T.station(x)for x in r]for r in SF['edge_xy_m']])
 for j,r in enumerate(STAIR['fits']):
  a,b=E[j,sideidx],E[j+1,sideidx];s0=max(lo,a[0]);s1=min(hi,b[0])
  if s1<=s0:continue
  c0,c1=front(s0),front(s1);zt0=r['z_intercept_m']+r['cross_slope']*c0;zt1=r['z_intercept_m']+r['cross_slope']*c1
  addface([xyz(s0,c0,zt0),xyz(s1,c1,zt1),xyz(s1,c1,pred(q,s1,c1,'cap')),xyz(s0,c0,pred(q,s0,c0,'cap'))])
 # Outer side's measured neighboring ground plane anchors lower edge.
 addface([xyz(lo,outer,pred(q,lo,outer,'outer')),xyz(hi,outer,pred(q,hi,outer,'outer')),xyz(hi,outer,pred(q,hi,outer,'cap')),xyz(lo,outer,pred(q,lo,outer,'cap'))])
 audit.append({'side':name,'cap_planar_area_m2':poly.area,'source_area_removed_m2':removed,'source_fragments_preserved_m2':preserved,'clipped_original_faces':count,'area_conservation_m2':abs(removed+preserved-affected),'stair_planar_overlap_m2':poly.intersection(stair_poly).area,'modeled_cap_front_outer_panels':len(capf),'unmodeled_end_faces':2})
np.savez_compressed(D/'stair_flank_caps_cp30.npz',vertices=np.array(capv),faces=np.array(capf,int),removed_face_indices=np.array(rm,int),new_vertices=np.array(newv),new_faces=np.array(newf,int),new_inside_flags=np.array(newflags,bool),source_face_count=len(f),source_vertex_count=len(v))
j={'sides':audit,'cap_mesh_vertices':len(capv),'cap_mesh_faces':len(capf),'removed_original_faces':len(rm),'new_preserved_fragments':len(newf),'untouched_original_faces':len(f)-len(rm),'limits':'Physical geometry inferred from source top/adjacent planes and direct PVP stair boundary. Source only cut within cap footprint, no extension to uncertain end transitions and no ornamental detail. CP26 proof separately stored, no CP29 material override mixed.'}
(P/'stair_flank_caps_build_cp30.json').write_text(json.dumps(j,indent=2)+'\n');print(json.dumps(j,indent=2))
