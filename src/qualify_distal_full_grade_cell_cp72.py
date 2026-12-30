"""Source-only broader measured grade cell separated at true mapped road edge.
No replacement/visual claim: independent same-flight holdout and old municipal
height check, measured class2 cells, exact source polygon boundaries and gaps.
"""
import pathlib,json,gzip,hashlib,numpy as np,shapely
from shapely.geometry import Polygon,Point,box,LineString
from shapely.ops import unary_union
from scipy.spatial import Delaunay
from acquire_terrain import to_xy
import terrace_cp2 as T
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
def gz(n):return json.load(gzip.open(D/n,'rt'))
def poly(r):return Polygon([T.station(to_xy(*v))for v in r['geo_shape']['geometry']['coordinates'][0]])
road=unary_union([poly(r)for r in gz('distal_paving_intersect_chaussees_cp69.json.gz')['records']]);walk=unary_union([poly(r)for r in gz('distal_paving_intersect_trottoirs-emprises_cp69.json.gz')['records']])
park=Polygon([T.station(v)for v in next(r for r in gz('osm_extract_odbl.json.gz')['surfaces']if r['source']=='way/79738436')['ring_m']]);J=json.load(open(D/'distal_basin_fit_cp62.json'));crest=Point(J['center_sc_m']).buffer(J['outer_catch_outer_radius_m']+.40,resolution=128)
# Extend to genuine connected sidewalk corner ending at mapped southern
# sidewalk perimeter station 211.7, source right-sector only. Exclude
# unsupported central fountain and the source-contradictory north arc.
# This is a complete geographic cell rather than a count-tuned increment.
area=box(188,14,212,41);zones={'road':road.intersection(area),'upper':unary_union([walk,park]).intersection(area).difference(road).difference(crest)}
L=np.load(D/'lidar_distal_exterior_cp65_05m_open.npz');g=L['local_xyz_m'][L['classification']==2].astype(float);sc=(g[:,:2]-T.A)@np.array([T.U,T.V]).T;pts=shapely.points(sc);A=json.load(open(D/'distal_curved_curb_source_cp70.json'));edge=LineString(A['exact_boundary_sc_m'])
O={};out={}
for name,zone in zones.items():
 use=shapely.covers(zone,pts)&(g[:,2]>2.2)&(g[:,2]<5.4);v0=g[use];sc0=sc[use];cell=np.floor(sc0/.35).astype(int);unique,ii=np.unique(cell,axis=0,return_inverse=True);V=[];CC=[]
 for i,key in enumerate(unique):
  v=v0[ii==i]
  if len(v)<2 or np.quantile(v[:,2],.9)-np.quantile(v[:,2],.1)>.19:continue
  V.append(np.median(v,axis=0));CC.append(key)
 V=np.array(V);CC=np.array(CC);SC=(V[:,:2]-T.A)@np.array([T.U,T.V]).T;hold=((np.floor(CC/3).astype(int)[:,0]*37+np.floor(CC/3).astype(int)[:,1]*17)%5)==0
 def build(xy,z,index,maxedge):
  tri=Delaunay(xy);a=xy[tri.simplices];h=z[tri.simplices];ed=np.linalg.norm(a-np.roll(a,1,axis=1),axis=2);dz=abs(h-np.roll(h,1,axis=1));good=(ed.max(1)<maxedge)&(np.max(dz/np.maximum(ed,.001),axis=1)<.35)
  # Whole polygon containment; no source material crossing through exact curb.
  ids=np.flatnonzero(good)
  for i in ids:
   p=Polygon(a[i]);good[i]=zone.covers(p)or p.difference(zone).area<1e-8
  return tri,good,index
 tri,ok,ind=build(SC[~hold],V[~hold,2],np.flatnonzero(~hold),2.2);targets=np.flatnonzero(hold);jj=tri.find_simplex(SC[targets]);good=jj>=0;good[good]=ok[jj[good]];targets=targets[good];jj=jj[good]
 v=tri.transform[jj];b=np.einsum('nij,nj->ni',v[:,:2],SC[targets]-v[:,2]);w=np.c_[b,1-b.sum(1)];pred=np.sum(w*V[ind[tri.simplices[jj]],2],axis=1);err=abs(pred-V[targets,2]);print(name,'source',len(v0),'vertices',len(V),'held',int(hold.sum()),'supported',len(err),'held_error',np.quantile(err,[.5,.9,.99]),flush=True);source_qualified=bool(len(err)>70 and np.quantile(err,.9)<.10)
 train_faces=ind[tri.simplices[ok]];out[name+'_training_faces']=train_faces.astype(np.int32);out[name+'_held_cell_vertex_ids']=np.flatnonzero(hold).astype(np.int32)
 full,good,index=build(SC,V[:,2],np.arange(len(V)),1.3);faces=full.simplices[good];world=V[faces];norm=np.cross(world[:,1]-world[:,0],world[:,2]-world[:,0]);faces[norm[:,2]<0]=faces[norm[:,2]<0][:,[0,2,1]]
 # No inferred curb points at this stage. Existing measured TIN hole at true
 # breakline is retained, subsequent anchored strip independently qualified.
 area_sum=float(sum(Polygon(SC[f]).area for f in faces));levels=[]
 for r in gz('distal_basin_survey_altitudes_cp62.json.gz')['records']:
  q=np.array(T.station(to_xy(*r['geo_shape']['geometry']['coordinates'])));i=int(full.find_simplex(q))
  if i<0 or not good[i]:continue
  b=full.transform[i,:2]@(q-full.transform[i,2]);p=float(np.r_[b,1-b.sum()]@V[full.simplices[i],2]);z=r['altitude_en_metre']-T.DATUM;levels.append({'source_id':r['id'],'source_station_cross_m':q.tolist(),'source_older_label_z_m':z,'measured_tin_z_m':p,'abs_delta_m':abs(p-z)})
 eyes=[]
 for k in ('distal_basin','distal_basin_translate2m'):
  old=json.load(open(F/f'scene_audit_{k}_candidate_cp62.json'));eye=np.array(old['actual_camera_xyz_m']);q=np.array(T.station(eye[:2]));i=int(full.find_simplex(q))
  if i<0 or not good[i]:continue
  b=full.transform[i,:2]@(q-full.transform[i,2]);p=float(np.r_[b,1-b.sum()]@V[full.simplices[i],2]);eyes.append({'camera':k,'old_exact_eye_xyz_m':eye.tolist(),'old_support_z_m':eye[2]-1.65,'source_tin_support_z_m':p,'source_support_delta_m':p-(eye[2]-1.65),'requalified_eye_xyz_m':[float(eye[0]),float(eye[1]),p+1.65]})
 out[name+'_xyz']=V.astype(np.float32);out[name+'_faces']=faces.astype(np.int32);assert not(np.intersect1d(train_faces,np.flatnonzero(hold)).size);O[name]={'source_gate_pass':source_qualified,'source_points':len(v0),'source_cell_vertices':len(V),'source_triangles':len(faces),'strict_training_only_triangles':len(train_faces),'source_polygon_area_m2':zone.area,'measured_triangle_area_m2':area_sum,'source_gap_area_m2':zone.area-area_sum,'held_1p05m_block_count':int(hold.sum()),'held_supported_count':len(targets),'held_error_median_p90_p99_m':np.quantile(err,[.5,.9,.99]).tolist(),'older_independent_municipal_label_checks':levels,'old_camera_support_reference_diagnostic':eyes}
all_source_gates_pass=all(r['source_gate_pass']for r in O.values());O['all_source_gates_pass']=all_source_gates_pass
# Keep source-only unselected diagnostics even on a failed gate, explicit.
np.savez_compressed(D/'distal_full_grade_cell_cp72_diagnostic.npz',**out)
O['source_geographic_cell_sc_m']=[188,14,212,41];O['source_sha256']=hashlib.sha256((D/'lidar_distal_exterior_cp65_05m_open.npz').read_bytes()).hexdigest();O['source_license']='IGN HD Licence Ouverte 2.0, Ville de Paris PVP ODbL, © OpenStreetMap contributors ODbL';O['limits']='Source measured per-side TIN, no across-curb interpolation. Upper sidewalk+mapped park excludes actual catch crest, separate road. No invented curb edge, source coverage gaps explicit. Camera position source supports diagnostic only, not actual physical collision; no replacement/render yet. Full cell perimeter, source-supported physical seam and fence reanchors must validate.'
(F/'distal_full_grade_cell_cp72.json').write_text(json.dumps(O,indent=2)+'\n');print({k:{a:b for a,b in v.items()if a!='older_independent_municipal_label_checks'}if isinstance(v,dict)else v for k,v in O.items()});assert all_source_gates_pass, 'source upper held coverage gate not met; no selected geometry'
