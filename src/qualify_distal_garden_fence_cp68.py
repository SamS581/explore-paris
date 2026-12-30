"""Source mapped garden enclosure: exact circles/line pieces and observed low bar.
Use physically supported CP66/67 ground, reject unsupported post/span, no wall.
"""
import pathlib,json,gzip,hashlib,numpy as np,collections,math
from scipy.spatial import cKDTree,ConvexHull
from scipy.optimize import least_squares
from shapely.geometry import Polygon,Point,LineString
from shapely.strtree import STRtree
import terrace_cp2 as T
from acquire_terrain import to_xy
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof';P=R/'references';geo=D/'distal_basin_survey_walls_cp62.json.gz';source=json.load(gzip.open(geo,'rt'))['records'];posts=[]
for r in source:
 g=r['geo_shape']['geometry']
 if g['type']!='LineString' or len(g['coordinates'])!=37:continue
 a=np.array([T.station(to_xy(x,y))for x,y in g['coordinates']]);c=a[:-1].mean(0);rad=np.median(np.linalg.norm(a[:-1]-c,axis=1))
 if not(((175<c[0]<192.4 and abs(c[1]-28.43)<.35)or (191.1<c[0]<192.4 and 23.7<c[1]<28.7))and .09<rad<.11):continue
 hold=np.arange(36)%5==2;x=a[:-1][~hold];M=np.c_[2*x,np.ones(len(x))];v=np.linalg.lstsq(M,np.sum(x*x,axis=1),rcond=None)[0];c=v[:2];radius=(v[2]+c@c)**.5;err=abs(np.linalg.norm(a[:-1][hold]-c,axis=1)-radius);assert max(err)<.003
 posts.append({'id':r['objectid'],'source_shape_class':r['lib_level'],'center_sc_m':c.tolist(),'xy_m':list(T.xy(*c)),'mapped_radius_m':float(radius),'source_same_line_held_count':int(hold.sum()),'max_held_radial_residual_m':float(max(err))})
assert len(posts)==12
cs=np.array([p['center_sc_m']for p in posts]);byid={p['id']:p for p in posts}
# Exact mapped line segment associations: endpoints are mapped near the
# source circular post footprints, no connection across missing line.
links=[]
for r in source:
 g=r['geo_shape']['geometry']
 if g['type']!='LineString' or len(g['coordinates'])>=20:continue
 a=np.array([T.station(to_xy(x,y))for x,y in g['coordinates']]);d=np.linalg.norm(a[[0,-1],None,:]-cs[None,:,:],axis=-1);ii=d.argmin(1);dd=d[np.arange(2),ii];length=np.linalg.norm(np.diff(a,axis=0),axis=-1).sum()
 if max(dd)<.23 and ii[0]!=ii[1] and length>.2:
  links.append({'id':r['objectid'],'source_shape_class':r['lib_level'],'post_ids':[posts[ii[0]]['id'],posts[ii[1]]['id']],'source_points_sc_m':a.tolist(),'mapped_line_length_m':float(length),'source_endpoint_to_post_center_m':dd.tolist(),'post_spacing_m':float(np.linalg.norm(cs[ii[0]]-cs[ii[1]]))})
assert len(links)==10
# 2022 documentary low single rail plus independent 2017 source same style.
E=json.load(open(F/'distal_fence_reference_sources_cp68.json'));p2022=next(r for r in E if r['author']=='DiscoA340');assert hashlib.sha256((P/p2022['file']).read_bytes()).hexdigest()==p2022['sha256']
e2017=json.load(open(F/'cascade_reference_sources_cp35.json'));r2017=next(r for r in e2017 if '2017_03' in r['file']);assert hashlib.sha256((P/r2017['file']).read_bytes()).hexdigest()==r2017['sha256']
# Same-line apparent scale proxy only. Manual post center pixel estimates
# and visible top/base heights from 960px source. Near six observations
# train projected spacing, four held; assume focal estimate ~918px from
# 5.9mm EXIF and nominal compact camera sensor width. Unknown crop/pitch,
# exact pose not solved. No claim surveyed height.
px=np.array([73,147,204,256,296,330,358,381,407,425],float);h=np.array([25,22,19,16,16,13,13,11,10,9],float);s=np.arange(len(px))*2.;f=918.;cx=480.
v=least_squares(lambda p:p[0]-p[1]/(s[:6]+p[2])-px[:6],[650,12000,22],bounds=([450,100,1],[2000,200000,200])).x;pred=v[0]-v[1]/(s+v[2]);d_z=1/(1+((v[0]-cx)/f)**2)**.5;hh=h*(s+v[2])*d_z/f;assert max(abs(pred[6:]-px[6:]))<8 and .30<np.median(hh[:6])<.50
# Physical source ground support from CP66 exact existing terrain snapshot;
# CP67 material split did not move grade. Independent class2 local fit.
Q=json.load(gzip.open(D/'actual_distal_exterior_geometry_cp65.json.gz','rt'))['objects']['IGN terrain, 25 m grid, ground datum at tower']['local_faces'];C=json.load(open(D/'distal_vertex_grade_cp66.json'));V=[np.array(C['candidate_face_xyz'].get(str(q['face_id']),q['xyz']))for q in Q];polys=[Polygon(a[:,:2])for a in V];tree=STRtree(polys)
N=np.load(D/'lidar_distal_exterior_cp65_05m_open.npz');xyz=N['local_xyz_m'].astype(float);cl=N['classification'];g=xyz[cl==2];kdt=cKDTree(g[:,:2]);alltree=cKDTree(xyz[:,:2])
# Reuse previously independently qualified CP65 source TIN where available,
# not requiring independent held split inside every tiny 0.75m query. For
# source sparse cells, 1.5m surrounding plane with held source cells.
TIN=np.load(D/'distal_exterior_grade_tin_cp65.npz');tv=TIN['vertices'].astype(float);tf=TIN['faces'];tp=[Polygon(tv[f,:2])for f in tf];tt=STRtree(tp)
def ground(q):
 p=np.array(q);hs=[]
 for i in tree.query(Point(q),predicate='intersects'):
  a=V[int(i)];w=np.linalg.solve(np.c_[a[:,:2],np.ones(3)],a[:,2]);hs.append((float(np.r_[q,1]@w),Q[int(i)]['face_id']))
 zact,face=max(hs)if hs else (None,None)
 hits=[]
 for i in tt.query(Point(q),predicate='intersects'):
  f=tv[tf[int(i)]];w=np.linalg.solve(np.c_[f[:,:2],np.ones(3)],f[:,2]);hits.append((float(np.r_[q,1]@w),int(i)))
 z=None;err=None;hull=False;method='no source';n=0;nh=0;ti=None
 if hits:
  z,ti=hits[0];hull=True;method='CP65 qualified source TIN, independent municipal and reserved spatial cell tests';err=.03532562534671656;n=int(TIN['source_cell_support'][tf[ti]].sum());nh=279
 else:
  # Narrow local fit first when it has sufficient held source points, then
  # larger surrounding fit only if missing/insufficient. Do not tune by
  # agreement with the actual rendered ground value.
  for radius,minimum,minheld,mintrain in ((.75,12,3,6),(1.5,25,5,10)):
   gg=g[kdt.query_ball_point(p,radius)];n=len(gg);sc=(gg[:,:2]-T.A)@np.array([T.U,T.V]).T;block=np.floor(sc/.5).astype(int);held=((block[:,0]*37+block[:,1]*17)%5)==0;nh=int(held.sum())
   if len(gg)<minimum or not(minheld<=nh<=len(gg)-mintrain):continue
   try:hull=Polygon(gg[ConvexHull(gg[:,:2]).vertices,:2]).covers(Point(q))
   except Exception:hull=False
   if not hull:continue
   M=np.c_[gg[:,:2]-p,np.ones(len(gg))];w=np.linalg.lstsq(M[~held],gg[~held,2],rcond=None)[0];z=float(w[2]);err=float(np.quantile(abs(M[held]@w-gg[held,2]),.9));method=f'{radius}m surrounding plane, reserved spatial source cells'
   if err<.16:break
 ok=zact is not None and z is not None and hull and err<.16 and abs(zact-z)<.22
 return {'xy_m':list(q),'actual_CP66_ground_z_m':zact,'actual_parent_terrain_face':face,'source_ground_method':method,'source_TIN_face':ti,'local_class2_count':n,'source_cell_held_count':nh,'source_grade_z_m':z,'source_held_p90_m':err,'source_xy_hull_contains':bool(hull),'actual_minus_source_z_m':float(zact-z)if zact is not None and z is not None else None,'qualified':bool(ok)}
for p in posts:
 a=ground(p['xy_m']);p['ground_test']=a;idx=alltree.query_ball_point(p['xy_m'],.25);low_returns=[]
 if a['source_grade_z_m']is not None:
  for i in idx:
   z=xyz[i,2]-a['source_grade_z_m']
   if .10<z<.8:low_returns.append({'relative_z_m':float(z),'classification':int(cl[i])})
 p['near_post_upper_return_diagnostic']=low_returns
rail_height=.40;accepted=[];rejected=[]
for r in links:
 p,q=[byid[i]for i in r['post_ids']];pts=np.array([p['center_sc_m'],*r['source_points_sc_m'],q['center_sc_m']]);xy=np.array([T.xy(*v)for v in pts]);ds=np.r_[0,np.cumsum(np.linalg.norm(np.diff(xy,axis=0),axis=1))];L=ds[-1];probes=[]
 if not(p['ground_test']['qualified']and q['ground_test']['qualified']):
  rejected.append({**r,'reason':'unqualified actual/source post base'});continue
 z0=p['ground_test']['actual_CP66_ground_z_m']+rail_height;z1=q['ground_test']['actual_CP66_ground_z_m']+rail_height
 for s0 in np.linspace(0,L,max(3,math.ceil(L/.25)+1)):
  j=min(len(xy)-2,np.searchsorted(ds,s0,side='right')-1);a=(s0-ds[j])/(ds[j+1]-ds[j]);pos=(1-a)*xy[j]+a*xy[j+1];test=ground(list(pos));top=(1-s0/L)*z0+s0/L*z1
  test['rail_center_z_m']=float(top);test['rail_center_clearance_m']=float(top-test['actual_CP66_ground_z_m'])if test['actual_CP66_ground_z_m']is not None else None;probes.append(test)
 good=all(t['qualified']and .24<t['rail_center_clearance_m']<.58 for t in probes)
 if not good:rejected.append({**r,'reason':'unsupported or mismatched actual/source segment grade','segment_ground_probes':probes});continue
 accepted.append({**r,'path_xy_m':xy.tolist(),'path_z_center_m':(z0+(z1-z0)*ds/L).tolist(),'segment_ground_probes':probes})
used=sorted({i for r in accepted for i in r['post_ids']});assert len(used)>=5 and len(accepted)>=4
route=LineString(T.DATA['connector']['points_m']);eyes=[json.load(open(F/f'scene_audit_{key}_candidate_cp62.json'))['actual_camera_xyz_m'][:2]for key in('distal_basin','distal_basin_translate2m')];d_route=min(LineString(r['path_xy_m']).distance(route)for r in accepted);d_eye=min(LineString(r['path_xy_m']).distance(Point(p))for r in accepted for p in eyes);assert d_route>.4 and d_eye>.8
O={'municipal_source_file':geo.name,'municipal_source_sha256':hashlib.sha256(geo.read_bytes()).hexdigest(),'municipal_license':'Ville de Paris ODbL PVP MUR-CLOTURE','all_source_post_fits':posts,'all_source_mapped_links':links,'qualified_post_ids':used,'qualified_posts':[byid[i]for i in used],'qualified_mapped_links':accepted,'rejected_mapped_links':rejected,'source_ground_archive':'lidar_distal_exterior_cp65_05m_open.npz','source_ground_license':'IGN Licence Ouverte 2.0','geometry_source_style':[p2022,r2017],'photo_scale_proxy':{'source_near_post_center_u_px':px.tolist(),'source_visible_post_heights_px':h.tolist(),'nominal_focal_px':f,'same_photo_train_count':6,'same_photo_held_count':4,'projective_fit_vanishing_x_px':float(v[0]),'same_photo_held_abs_x_px':abs(pred[6:]-px[6:]).tolist(),'inferred_near_heights_m':hh[:6].tolist(),'inferred_held_height_proxy_m':hh[6:].tolist(),'actual_camera_crop_pitch_unknown':True},'candidate_rail_center_height_m':rail_height,'candidate_post_top_height_m':.42,'candidate_post_diameter_m':.065,'candidate_single_rail_diameter_m':.045,'candidate_footing_radius_m':'source mapped circle radius, near-grade plate/footprint; inferred form','minimum_route_center_distance_m':d_route,'minimum_camera_xy_distance_m':d_eye,'limits':'Actual low dark single-bar in dated 2022/2017 reference, source measured plan circles/lines; 0.4m top bar height and diameters approximate image scale, no exact historic/current height survey. Small post center connectors only within 0.23m mapped endpoint distance, exact source polyline otherwise. Reject unsupported spans rather than bridge. No wall, no copied image/sculpture, no safety-rated fence claim.'}
(D/'distal_garden_fence_cp68.json').write_text(json.dumps(O,indent=2)+'\n');print('qualified posts',used,'accepted links',[(r['id'],r['post_ids'])for r in accepted],'rejected',[(r['id'],r['reason'])for r in rejected],'route clearance',d_route,'eye',d_eye,'max ground error',max(abs(t['actual_minus_source_z_m'])for r in accepted for t in r['segment_ground_probes']),'photo height proxy',hh)
