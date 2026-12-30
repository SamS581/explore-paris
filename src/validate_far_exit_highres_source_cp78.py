"""CP78 high-resolution source-only separated road/curb/sidewalk geometry.
A source-anchored bounded TIN, not a renderable overlay. Original CP73 spatial held blocks remain frozen. Municipal curb
pair levels, same-side CP73 source training and original independent held ids.
"""
import numpy as np,json,gzip,terrace_cp2 as T,pathlib
from shapely.geometry import Polygon,Point,box,LineString,mapping
from shapely.ops import unary_union,linemerge
from shapely.strtree import STRtree
from scipy.spatial import Delaunay
from acquire_terrain import to_xy
R=pathlib.Path(__file__).resolve().parents[1] if '__file__' in globals() and __file__!='<stdin>' else pathlib.Path('.');D=R/'data';F=R/'proof'
def p(r):return Polygon([T.station(to_xy(*v))for v in r['geo_shape']['geometry']['coordinates'][0]])
A=np.load(D/'distal_adjacent_base_grade_cp73.npz');v=A['xyz'];sc=np.array([T.station(q[:2])for q in v]);held=set(A['held_cell_ids']);rawfile=D/'lidar_far_exit_cp78_025m_open.npz';import hashlib
meta=json.load(open(D/'lidar_far_exit_cp78_025m_meta.json'));assert hashlib.sha256(rawfile.read_bytes()).hexdigest()==meta['archive_sha256'];raw=np.load(rawfile);rawv=raw['local_xyz_m'][raw['classification']==2].astype(float);oldraw=np.load(D/'lidar_distal_exterior_cp65_05m_open.npz');oldv=oldraw['local_xyz_m'][oldraw['classification']==2];oldset={tuple(x)for x in np.round(oldv.astype(float),4)};new_actual=np.array([tuple(x)not in oldset for x in np.round(rawv,4)]);rawsc=np.array([T.station(q[:2])for q in rawv]);rawblock=np.floor(np.floor(rawsc/.35)/3).astype(int);rawheld=(rawblock[:,0]*37+rawblock[:,1]*17)%5==0;rawuse=(~rawheld)&(rawsc[:,0]>=187)&(rawsc[:,0]<=198)&(rawsc[:,1]>=37)&(rawsc[:,1]<=45)&(rawv[:,2]>=3.3)&(rawv[:,2]<=4.8);P={n:unary_union([p(r)for r in json.load(gzip.open(D/('crosswalk_far_edge_'+n+'_cp76.json.gz')))['records']]).intersection(box(187,37,198,45))for n in ['road','sidewalk']};line=linemerge(P['road'].boundary.intersection(P['sidewalk'].boundary).intersection(box(188,38,200,45)));r={x['id']:x for x in json.load(gzip.open(D/'crosswalk_far_edge_levels_cp76.json.gz'))['records']};pairs=[];pair_records=[]
for a,b in [(1245691,1250790),(1246987,1250642),(1245690,1250643),(1245682,1250644)]:
 x,y=[np.array(T.station(to_xy(*r[i]['geo_shape']['geometry']['coordinates']))) for i in [a,b]];pairs.append([line.project(Point(x)),r[a]['altitude_en_metre']-33.88,r[b]['altitude_en_metre']-33.88]);pair_records.append({'lower_id':a,'upper_id':b,'lower_xyz_sc_m':[*x,pairs[-1][1]],'upper_xyz_sc_m':[*y,pairs[-1][2]],'projected_arc_m':pairs[-1][0],'lower_xy_boundary_residual_m':line.distance(Point(x)),'horizontal_separation_m':np.linalg.norm(y-x)})
pairs=np.array(pairs);a0,a1=pairs[[0,-1],0];vertex_arcs=[line.project(Point(x))for x in line.coords];arcs=np.unique(np.r_[np.arange(a0,a1,.18),pairs[:,0],[u for u in vertex_arcs if a0<u<a1],a1]);L=[];U=[]
for u in arcs:
 point=np.array(line.interpolate(u).coords[0]);d=np.array(line.interpolate(min(u+.003,line.length)).coords[0])-np.array(line.interpolate(max(0,u-.003)).coords[0]);d/=np.linalg.norm(d);norm=np.array([-d[1],d[0]]);w=point+norm*.0906
 assert P['sidewalk'].covers(Point(w))
 L.append([*point,np.interp(u,pairs[:,0],pairs[:,1])]);U.append([*w,np.interp(u,pairs[:,0],pairs[:,2])])
L=np.array(L);U=np.array(U);curb=Polygon(np.r_[L[:,:2],U[::-1,:2]]);assert curb.is_valid and .5<curb.area<.6;allp=[curb];O={'municipal_pairs':pair_records,'exact_municipal_edge_sc_m':[list(x)for x in line.coords],'source_supported_arc_interval_m':[a0,a1],'curb_lower_anchor_xyz_sc_m':L.tolist(),'curb_upper_anchor_xyz_sc_m':U.tolist(),'curb_modeled_width_m':.0906,'curb_model_area_m2':curb.area,'curb_triangles_xyz_sc_m':[]}
for i in range(len(L)-1):O['curb_triangles_xyz_sc_m']+=[[L[i].tolist(),L[i+1].tolist(),U[i+1].tolist()],[L[i].tolist(),U[i+1].tolist(),U[i].tolist()]]
trees={}
for n,anchor in [('road',L),('sidewalk',U)]:
 p=P[n] if n=='road' else P[n].difference(curb);idx=[i for i,q in enumerate(rawsc)if rawuse[i] and p.covers(Point(q)) and Point(q).distance(LineString(anchor[:,:2]))>.045];rawQ=np.c_[rawsc[idx],rawv[idx,2]];cells=np.floor(rawQ[:,:2]/.18).astype(int);uv,ii=np.unique(cells,axis=0,return_inverse=True);med=[];srcids=[]
 for i in range(len(uv)):
  aa=rawQ[ii==i];z=aa[:,2];
  if np.ptp(z)>.12:continue
  m=np.median(aa,axis=0)
  if not p.covers(Point(m[:2])):continue
  med.append(m);srcids.append(np.array(idx)[ii==i].tolist())
 Q=np.r_[np.array(med),anchor];f=[]
 for t in Delaunay(Q[:,:2]).simplices:
  X=Q[t];g=Polygon(X[:,:2]);e=np.linalg.norm(X[:,:2]-np.roll(X[:,:2],1,axis=0),axis=1)
  dz=abs(X[:,2]-np.roll(X[:,2],1));
  if max(e)<=1.75 and p.buffer(1e-7).covers(g)and g.area>.000001 and max(dz/np.maximum(e,.001))<=.35:f.append(X)
 f=np.array(f);ps=[Polygon(x[:,:2])for x in f];tree=STRtree(ps);trees[n]=tree;H=[];allp.extend(ps)
 for i in A['held_supported_ids']:
  j=tree.query(Point(sc[i]),predicate='intersects')
  if len(j):z=np.r_[sc[i],1]@np.linalg.solve(np.c_[f[j[0],:,:2],np.ones(3)],f[j[0],:,2]);H.append([int(i),*sc[i],v[i,2],z])
 h=np.array(H);assert len(h)>=10
 news=[]
 for i in np.flatnonzero(rawheld&new_actual):
  if not p.covers(Point(rawsc[i])):continue
  j=tree.query(Point(rawsc[i]),predicate='intersects')
  if len(j):pred=np.r_[rawsc[i],1]@np.linalg.solve(np.c_[f[j[0],:,:2],np.ones(3)],f[j[0],:,2]);news.append([int(i),*rawsc[i],rawv[i,2],pred])
 nh=np.array(news);O[n]={'new_distinct_held_rows':news,'new_distinct_held_abs_error_median_p90':np.quantile(abs(nh[:,3]-nh[:,4]),[.5,.9]).tolist()if len(nh)else None,'source_train_raw_point_ids':srcids,'triangles_xyz_sc_m':f.tolist(),'source_area_m2':unary_union(ps).area,'source_held_rows':H,'source_held_abs_error_median_p90':np.quantile(abs(h[:,3]-h[:,4]),[.5,.9]).tolist()}
union=unary_union(allp);
target=[r for r in json.load(gzip.open(F/'crosswalk_exit_actual_identity_cp76.json.gz'))['actual_records']if r['label']=='new_dark'];rows=[]
for r in target:
 p=Point(r['actual_first']['station_cross_m']);hits=[n for n,t in trees.items()if len(t.query(p,predicate='intersects'))];hits+=['curb']if curb.covers(p)else []
 rows.append({'pixel_xy':r['pixel_xy'],'source_sc_m':list(p.coords[0]),'source_supported_surfaces':hits,'source_union_boundary_distance_m':union.boundary.distance(p)})
assert len(rows)==63
O.update({'source_raw_CP78_ground_count':len(rawv),'source_raw_new_distinct_CP78_ground_count':int(new_actual.sum()),'source_raw_new_distinct_training_ground_count':int((new_actual&rawuse).sum()),'source_raw_new_distinct_held_ground_count':int((new_actual&rawheld).sum()),'source_union_geojson':mapping(union),'source_union_area_m2':union.area,'source_union_hole_count':sum(len(g.interiors)for g in (list(union.geoms)if union.geom_type=='MultiPolygon'else [union])),'raw_dark_source_support_rows':rows,'raw_dark_source_union_boundary_distances_m':np.quantile([r['source_union_boundary_distance_m']for r in rows],[0,.25,.5,.75,1]).tolist(),'limits':'Source-only. Municipal paired values constrain modeled 0.091m width curb strip, no exact ornamental profile or modern accessibility ramp claim. All 63 actual formerly dark XY supported across road, curb, sidewalk, but 9 source gaps and close outer edges remain. Direct source TIN overlay or arbitrary hidden seam is rejected. Need closed coherent outer boundary to existing physical terrain/proxy, independent actual collision and held grade tests, exact crossing material/UV and unaffected controls, unsupported gaps retained. No geometry mutation/render/selection.'})
(D/'far_crossing_highres_curb_source_cp78.json').write_text(json.dumps(O,separators=(',',':'),default=lambda x:x.item()if isinstance(x,np.generic)else None)+'\n');print(json.dumps({k:v for k,v in O.items()if k in ['source_raw_CP78_ground_count','source_raw_new_distinct_CP78_ground_count','source_raw_new_distinct_training_ground_count','source_raw_new_distinct_held_ground_count','source_union_area_m2','source_union_hole_count','raw_dark_source_union_boundary_distances_m']},indent=2));print('independent original held',[(n,len(O[n]['source_held_rows']),O[n]['source_held_abs_error_median_p90'])for n in ['road','sidewalk']]);print('new distinct held',[(n,len(O[n]['new_distinct_held_rows']),O[n]['new_distinct_held_abs_error_median_p90'])for n in ['road','sidewalk']]);print('all raw dark supported',sum(bool(r['source_supported_surfaces'])for r in O['raw_dark_source_support_rows']))
