"""Exact physically supported CP73 crossing material polygons and proxy clips.
Seven held-source stripes flush on terrain; no added coplanar paint meshes.
No blanket road65 removal: elsewhere old proxy source accuracy superior.
"""
import pathlib,json,gzip,hashlib,numpy as np,shapely,collections
from shapely.geometry import Polygon,Point,box
from shapely.ops import transform,unary_union
from shapely.strtree import STRtree
from scipy.ndimage import map_coordinates
from PIL import Image
import terrace_cp2 as T
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
A=np.load(D/'actual_distal_grade_cell_mesh_cp71_cp72.npz');J=json.load(open(D/'distal_root_grade_candidate_cp73.json'));S=json.load(open(D/'outer_crosswalk_stripe_source_cp74.json'))
P=Polygon(S['source_municipal_polygon_sc_m']);bands=[Polygon(r['candidate_source_clipped_band_polygon_sc_m'])for r in S['training_2016_2020_peaks']if r['held_center_qualified']];assert len(bands)==7;stripe=unary_union(bands);assert P.covers(stripe) and abs(stripe.area-sum(p.area for p in bands))<1e-7
world=lambda g:transform(lambda s,c,z=None:(T.A[0]+np.asarray(s)*T.U[0]+np.asarray(c)*T.V[0],T.A[1]+np.asarray(s)*T.U[1]+np.asarray(c)*T.V[1]),g)
zone=world(P);paint=world(stripe);base=zone.difference(paint);V=A['final_face_xyz'].astype(float);ids=A['final_face_ids'];FF=A['final_face_vertex_ids'];Z={int(i):h for i,h in J['candidate_final_vertex_changes_z'].items()}
for j,r in enumerate(FF):
 for k,i in enumerate(r):
  if int(i)in Z:V[j,k,2]=np.float32(Z[int(i)])
def tris(g):return [np.array(t.exterior.coords)[:3,:2]for t in shapely.get_parts(shapely.constrained_delaunay_triangles(g))if t.geom_type=='Polygon'and t.area>1e-8 and shapely.covers(g,t)]if not g.is_empty else []
foot=[];whole=[];cut=[];out=[];areas=collections.Counter();resids=[]
for j,v in enumerate(V):
 p=Polygon(v[:,:2]);h=p.intersection(zone)
 if h.area<1e-8:continue
 foot.append(h);mat=int(A['final_face_material_index'][j]);areas[f'original_mat{mat}']+=h.area
 if mat!=0:
  # Source sidewalk numerical sliver retained; no old CP71 material removal.
  assert mat==5 and h.area<.001;continue
 f=int(ids[j]);root=int(A['final_face_root_parent_ids'][j]);P0={'actual_cp73_face_id':f,'root_parent_id':root,'actual_xyz':v.tolist(),'source_crossing_overlap_m2':h.area,'original_material_index':mat}
 w=p.intersection(paint);b=p.intersection(base);remain=p.difference(zone)
 if (abs(w.area-p.area)<1e-8 or abs(b.area-p.area)<1e-8):
  role='paint'if w.area>b.area else'fine_aggregate';whole.append({**P0,'role':role});areas[role]+=p.area;continue
 cut.append(P0);A0=np.c_[v[:,:2],np.ones(3)];coef=np.linalg.solve(A0,v[:,2]);area=0
 for role,g in [('paint',w),('fine_aggregate',b),('retained',remain)]:
  for x in tris(g):
   z=np.c_[x,np.ones(3)]@coef
   if np.linalg.det(np.c_[x,np.ones(3)])*np.linalg.det(A0)<0:x=x[[0,2,1]];z=z[[0,2,1]]
   q=np.c_[x,z];ar=Polygon(x).area;area+=ar;areas[role]+=ar
   bary=np.linalg.solve(A0.T,np.c_[x,np.ones(3)].T).T;assert min(bary.ravel())>-.0001 and max(bary.ravel())<1.0001 and max(abs(bary@v-q).ravel())<.00004
   out.append({'actual_cp73_face_id':f,'root_parent_id':root,'role':role,'xyz':q.tolist()})
 resids.append(abs(area-p.area))
assert abs(unary_union(foot).area-zone.area)<.001 and abs(sum(x.area for x in foot)-zone.area)<.001 and max(resids)<.0002
# Existing proxy exact planar face residuals; only clip actual crossing.
# Source old road65 elsewhere is better than corrected terrain, preserve it.
Q=json.load(gzip.open(D/'actual_distal_grade_cell_geometry_cp71_cp72.json.gz','rt'))['objects'];proxy=[]
for n,id in [('paving',7061),('paving',7062),('road',65)]:
 r=next(f for f in Q[n]['local_faces']if f['face_id']==id);v=np.array(r['xyz']);p=Polygon(v[:,:2]);h=p.intersection(zone);remain=p.difference(zone);assert h.area>8
 coef=np.linalg.lstsq(np.c_[v[:,:2],np.ones(len(v))],v[:,2],rcond=None)[0];assert np.max(abs(np.c_[v[:,:2],np.ones(len(v))]@coef-v[:,2]))<.00005
 normal=np.cross(v[1]-v[0],v[2]-v[0]);rs=[]
 for x in tris(remain):
  z=np.c_[x,np.ones(3)]@coef
  if np.linalg.det(np.c_[x,np.ones(3)])*normal[2]<0:x=x[[0,2,1]];z=z[[0,2,1]]
  rs.append(np.c_[x,z].tolist())
 assert abs(sum(Polygon(np.array(x)[:,:2]).area for x in rs)+h.area-p.area)<.0002
 proxy.append({'object':n,'face_id':id,'old_exact_xyz':v.tolist(),'old_vertex_ids':r['vertex_ids'],'old_material_index':r['material_index'],'old_face_area_m2':p.area,'exact_crossing_area_removed_m2':h.area,'outside_proxy_residual_area_m2':remain.area,'outside_residual_triangles_xyz':rs})
# Independent source held grade records and true existing terrain vs old proxy
# within exact crossing (not assume entire road proxy is worse).
B=np.load(D/'distal_adjacent_base_grade_cp73.npz');held=B['xyz'][B['held_cell_ids']];p=[Polygon(v[:,:2])for v in V];t=STRtree(p);records=[]
for q in held:
 if not zone.covers(Point(q[:2])):continue
 h=[]
 for i in t.query(Point(q[:2]),predicate='intersects'):
  i=int(i);v=V[i];w=np.linalg.solve(np.c_[v[:,:2],np.ones(3)],v[:,2]);h.append(float(np.r_[q[:2],1]@w))
 if not h:continue
 z=max(h);old=[z];prox=[]
 for r in proxy:
  v=np.array(r['old_exact_xyz']);p0=Polygon(v[:,:2])
  if p0.covers(Point(q[:2])):
   w=np.linalg.lstsq(np.c_[v[:,:2],np.ones(4)],v[:,2],rcond=None)[0];ph=float(np.r_[q[:2],1]@w);old.append(ph);prox.append({'object':r['object'],'face':r['face_id'],'old_z_m':ph})
 records.append({'held_source_xyz':q.tolist(),'old_actual_combined_top_grade_m':max(old),'candidate_terrain_only_grade_m':z,'old_proxy_hits':prox})
e0=np.array([abs(r['old_actual_combined_top_grade_m']-r['held_source_xyz'][2])for r in records]);e1=np.array([abs(r['candidate_terrain_only_grade_m']-r['held_source_xyz'][2])for r in records]);assert len(e0)>8 and np.median(e1)<np.median(e0)+.02 and np.quantile(e1,.9)<np.quantile(e0,.9)+.02 and max(e1-e0)<.15
# Near-constant color across source north/south crossing in both epochs.
# OSM asphalt/sett transition exact position unknown; avoid fabricating hard
# material seam inside actual crossing. Generic fine aggregate microtexture.
epochs=json.load(open(F/'distal_exterior_ortho_epochs_cp63.json'));cs=np.arange(31.5,38.8,.08);ss=np.arange(190.8,193.9,.08);cc,st=np.meshgrid(cs,ss);xy=T.A+st[:,:,None]*T.U+cc[:,:,None]*T.V;centers=[r['training_center_cross_m']for r in S['training_2016_2020_peaks']if r['held_center_qualified']];white=np.min(abs(cc[:,:,None]-centers),axis=2)<.15;black=np.min(abs(cc[:,:,None]-centers),axis=2)>.35
def linear(x):
 x=np.array(x)/255.;return np.where(x<=.04045,x/12.92,((x+.055)/1.055)**2.4)
color={}
for e in epochs:
 if e['epoch_layer']=='2017':continue
 a=np.asarray(Image.open(R/'references'/e['file']).convert('RGB'),float);x,y,u,v=e['bounds_xy_m'];ix=(xy[:,:,0]-x)/(u-x)*a.shape[1]-.5;iy=(v-xy[:,:,1])/(v-y)*a.shape[0]-.5;q=np.stack([map_coordinates(a[:,:,j],[iy,ix],order=1,mode='nearest')for j in range(3)],axis=2)
 color[e['epoch_layer']]={}
 for n,b in [('north',st<192.),('south',st>192.5),('whole',np.ones(st.shape,bool))]:
  w=np.median(q[white&b],axis=0);d=np.median(q[black&b],axis=0);color[e['epoch_layer']][n]={'source_paint_rgb8':w.tolist(),'source_substrate_rgb8':d.tolist(),'linear_source_contrast_ratio':(linear(w)/linear(d)).tolist()}
train=color['2016-2020']['whole'];rgb=linear(train['source_substrate_rgb8']);basecolor=.108*rgb/rgb[1];paintcolor=basecolor*np.array(train['linear_source_contrast_ratio']);scan=json.load(open(F/'normalized_scan_material_cp19.json'))['materials']['garden_asphalt']['median_source_linear']
O={'source_polygon_sha256':hashlib.sha256((D/'outer_crosswalk_stripe_source_cp74.json').read_bytes()).hexdigest(),'prior_cp73_candidate_sha256':hashlib.sha256((D/'distal_root_grade_candidate_cp73.json').read_bytes()).hexdigest(),'crossing_source_area_m2':zone.area,'actual_terrain_footprint_covered_m2':unary_union(foot).area,'actual_original_material_overlap_areas_m2':dict(areas),'terrain_whole_actual_faces':whole,'terrain_split_actual_faces':cut,'terrain_split_triangles':out,'max_parent_area_reconstruction_residual_m2':max(resids),'exact_proxy_face_clips':proxy,'independent_held_source_grade_records':records,'independent_held_count':len(e0),'old_actual_combined_grade_median_p90_error_m':np.quantile(e0,[.5,.9]).tolist(),'candidate_terrain_grade_median_p90_error_m':np.quantile(e1,[.5,.9]).tolist(),'max_held_grade_error_increase_m':float(max(e1-e0)),'source_color_epochs':color,'candidate_material_nominal_base_linear':basecolor.tolist(),'candidate_material_nominal_paint_linear':paintcolor.tolist(),'candidate_base_scan_tint':(basecolor/scan).tolist(),'candidate_paint_scan_tint':(paintcolor/scan).tolist(),'limits':'Exact actual source crossing footprint fully covered by CP73 terrain; seven source-qualified bands are material partitions on same plane, no raised decal or overlapping Z. Entire footprint modeled with generic fine aggregate scan because native orthos show similar north/south crossing tone; exact material composition/OSM asphalt-sett transition location unverified, adjacent sett deserves separate source candidate. Eighth older-only stripe omitted, source shadow uncertainty explicit. Only source crossing intersection of provisional proxy faces removed; road65 outside preserved because source supports old road plane better. This does not solve entire road proxy mixed intersection, curb or full grade.'}
(D/'outer_crosswalk_candidate_cp74.json.gz').write_bytes(gzip.compress(json.dumps(O,separators=(',',':')).encode(),mtime=0));print('candidate crossing',len(whole),len(cut),len(out),'areas',areas,'proxy',[(r['object'],r['face_id'],r['exact_crossing_area_removed_m2'],r['outside_proxy_residual_area_m2'])for r in proxy],'held',len(e0),O['old_actual_combined_grade_median_p90_error_m'],O['candidate_terrain_grade_median_p90_error_m'])
