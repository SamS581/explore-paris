"""Full source road grade across old road65 footprint and adjacent curb.
Independent training/held source cells. Source-only; no removal of existing
proxy until actual source terrain wins held physical grade.
"""
import pathlib,json,gzip,hashlib,numpy as np,shapely
from shapely.geometry import Polygon,box
from shapely.ops import unary_union
from scipy.spatial import Delaunay
from acquire_terrain import to_xy
import terrace_cp2 as T
R0=pathlib.Path(__file__).resolve().parents[1];D=R0/'data';F=R0/'proof'
L=np.load(D/'lidar_distal_exterior_cp65_05m_open.npz');g=L['local_xyz_m'][L['classification']==2].astype(float);sc=(g[:,:2]-T.A)@np.array([T.U,T.V]).T
R=json.load(gzip.open(D/'distal_paving_intersect_chaussees_cp69.json.gz','rt'));road=unary_union([Polygon([T.station(to_xy(*v))for v in r['geo_shape']['geometry']['coordinates'][0]])for r in R['records']]);zone=road.intersection(box(185,29,225,45));use=shapely.covers(zone,shapely.points(sc))&(g[:,2]>1.7)&(g[:,2]<5.5);q=g[use];s=sc[use];cell=np.floor(s/.35).astype(int);uv,ii=np.unique(cell,axis=0,return_inverse=True);V=[];C=[]
for i,k in enumerate(uv):
 a=q[ii==i]
 if len(a)>=2 and np.quantile(a[:,2],.9)-np.quantile(a[:,2],.1)<.19:V.append(np.median(a,axis=0));C.append(k)
V=np.array(V);C=np.array(C);SC=(V[:,:2]-T.A)@np.array([T.U,T.V]).T;block=np.floor(C/3).astype(int);hold=(block[:,0]*37+block[:,1]*17)%5==0;ind=np.flatnonzero(~hold);tri=Delaunay(SC[~hold]);f=tri.simplices;A=SC[ind[f]];Z=V[ind[f],2];ed=np.linalg.norm(A-np.roll(A,1,axis=1),axis=2);dz=abs(Z-np.roll(Z,1,axis=1));ok=(ed.max(1)<2.2)&(np.max(dz/np.maximum(ed,.001),axis=1)<.35)
for i in np.flatnonzero(ok):
 p=Polygon(A[i]);ok[i]=zone.covers(p)or p.difference(zone).area<1e-8
target=np.flatnonzero(hold);jj=tri.find_simplex(SC[target]);v=jj>=0;v[v]=ok[jj[v]];target=target[v];jj=jj[v];M=tri.transform[jj];b=np.einsum('nij,nj->ni',M[:,:2],SC[target]-M[:,2]);w=np.c_[b,1-b.sum(1)];pred=np.sum(w*V[ind[tri.simplices[jj]],2],axis=1);e=abs(pred-V[target,2]);assert len(target)>200 and np.quantile(e,.9)<.06
faces=ind[f[ok]];assert not np.intersect1d(faces,np.flatnonzero(hold)).size
Q=json.load(gzip.open(D/'actual_distal_grade_cell_geometry_cp71_cp72.json.gz','rt'))['objects'];r=next(r for r in Q['road']['local_faces']if r['face_id']==65);v=np.array(r['xyz']);P=Polygon([T.station(p[:2])for p in v]);union=unary_union([Polygon(SC[f])for f in faces]);cover=P.intersection(union).area/P.area
# Compare fitted training TIN vs old proxy source-plane on entirely withheld
# cell points inside actual old face footprint, not a general source claim.
coef=np.linalg.lstsq(np.c_[v[:,:2],np.ones(len(v))],v[:,2],rcond=None)[0];rows=[]
for i,y in enumerate(target):
 if not P.covers(shapely.Point(SC[y])):continue
 p=V[y];z0=float(np.r_[p[:2],1]@coef);z1=float(pred[i]);rows.append({'source_held_xyz_m':p.tolist(),'old_proxy_z_m':z0,'training_tin_z_m':z1,'proxy_error_m':abs(p[2]-z0),'source_fit_error_m':abs(p[2]-z1)})
e0=np.array([r['proxy_error_m']for r in rows]);e1=np.array([r['source_fit_error_m']for r in rows]);assert len(rows)>40 and np.median(e1)<np.median(e0) and np.quantile(e1,.9)<np.quantile(e0,.9)
src=D/'outer_full_road_grade_cp75.npz';np.savez_compressed(src,xyz=V.astype(np.float32),training_faces=faces.astype(np.int32),held_cell_ids=np.flatnonzero(hold).astype(np.int32),held_supported_ids=target.astype(np.int32))
O={'source_zone_geojson':shapely.geometry.mapping(zone),'source_area_m2':zone.area,'source_points':len(q),'source_cell_vertices':len(V),'source_training_faces':len(faces),'source_held_supported_count':len(target),'source_held_error_median_p90_p99_m':np.quantile(e,[.5,.9,.99]).tolist(),'source_proxy65_training_coverage_fraction':cover,'source_proxy65_independent_held_count':len(rows),'source_proxy65_old_plane_median_p90_error_m':np.quantile(e0,[.5,.9]).tolist(),'source_proxy65_training_tin_median_p90_error_m':np.quantile(e1,[.5,.9]).tolist(),'source_proxy65_held_records':rows,'source_mesh_sha256':hashlib.sha256(src.read_bytes()).hexdigest(),'source_license':'IGN HD Licence Ouverte 2.0; Ville de Paris Plan de Voirie ODbL','limits':'Strict measured road source training field only. New actual terrain must match source fit and coherent perimeter, exact source road boundary, no blanket proxy removal. Current CP73 terrain still worse than old proxy outside crossing; source field demonstrates genuine path to correct road rather than arbitrary clipping.'}
(F/'outer_full_road_grade_cp75.json').write_text(json.dumps(O,indent=2)+'\n');print({k:v for k,v in O.items()if k not in ('source_zone_geojson','source_proxy65_held_records')})
