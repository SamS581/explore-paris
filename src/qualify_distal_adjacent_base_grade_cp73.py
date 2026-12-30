"""Broader independently qualified ground support for original root incidence.
No exact curb geometry: use adjacent ground field only for coherent basal
grade support. Vertex target heights later strictly per-side training source.
"""
import pathlib,json,gzip,hashlib,numpy as np,shapely
from scipy.spatial import Delaunay
from shapely.geometry import Point,Polygon,box
from shapely.ops import unary_union
from acquire_terrain import to_xy
import terrace_cp2 as T
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
L=np.load(D/'lidar_distal_exterior_cp65_05m_open.npz');g=L['local_xyz_m'][L['classification']==2].astype(float);sc=(g[:,:2]-T.A)@np.array([T.U,T.V]).T
J=json.load(open(D/'distal_basin_fit_cp62.json'));crest=Point(J['center_sc_m']).buffer(J['outer_catch_outer_radius_m']+.4,resolution=128)
R0=json.load(gzip.open(D/'distal_paving_intersect_chaussees_cp69.json.gz','rt'));road=unary_union([Polygon([T.station(to_xy(*v))for v in r['geo_shape']['geometry']['coordinates'][0]])for r in R0['records']])
# Exact broader adjacent right cell with source class2. Explicitly exclude
# 2023 source-contradictory upper arc s<188 and actual basin crest.
zone=box(188,12,220,45).union(road.intersection(box(180,12,188,45))).difference(crest)
use=shapely.covers(zone,shapely.points(sc))&(g[:,2]>1.8)&(g[:,2]<5.5);q=g[use];s=sc[use];cell=np.floor(s/.35).astype(int);uv,ii=np.unique(cell,axis=0,return_inverse=True);V=[];C=[]
for i,k in enumerate(uv):
 a=q[ii==i]
 if len(a)>=2 and np.quantile(a[:,2],.9)-np.quantile(a[:,2],.1)<.19:V.append(np.median(a,axis=0));C.append(k)
V=np.array(V);C=np.array(C);SC=(V[:,:2]-T.A)@np.array([T.U,T.V]).T;block=np.floor(C/3).astype(int);hold=(block[:,0]*37+block[:,1]*17)%5==0;ind=np.flatnonzero(~hold);tri=Delaunay(SC[~hold]);f=tri.simplices;A=SC[ind[f]];Z=V[ind[f],2];ed=np.linalg.norm(A-np.roll(A,1,axis=1),axis=2);dz=abs(Z-np.roll(Z,1,axis=1));ok=(ed.max(1)<2.2)&(np.max(dz/np.maximum(ed,.001),axis=1)<.35)
for i in np.flatnonzero(ok):
 p=Polygon(A[i]);ok[i]=zone.covers(p)or p.difference(zone).area<1e-8
target=np.flatnonzero(hold);jj=tri.find_simplex(SC[target]);v=jj>=0;v[v]=ok[jj[v]];target=target[v];jj=jj[v];M=tri.transform[jj];b=np.einsum('nij,nj->ni',M[:,:2],SC[target]-M[:,2]);w=np.c_[b,1-b.sum(1)];pred=np.sum(w*V[ind[tri.simplices[jj]],2],axis=1);e=abs(pred-V[target,2]);assert len(target)>500 and np.quantile(e,.9)<.06
faces=ind[f[ok]];assert not np.intersect1d(faces,np.flatnonzero(hold)).size
src=D/'distal_adjacent_base_grade_cp73.npz';np.savez_compressed(src,xyz=V.astype(np.float32),training_faces=faces.astype(np.int32),held_cell_ids=np.flatnonzero(hold).astype(np.int32),held_supported_ids=target.astype(np.int32))
O={'source_zone_geojson':shapely.geometry.mapping(zone),'source_area_m2':zone.area,'source_points':len(q),'source_cell_vertices':len(V),'source_training_faces':len(faces),'source_held_count':int(hold.sum()),'source_held_supported_count':len(target),'source_held_error_median_p90_p99_m':np.quantile(e,[.5,.9,.99]).tolist(),'source_mesh_sha256':hashlib.sha256(src.read_bytes()).hexdigest(),'source_ground_archive':'lidar_distal_exterior_cp65_05m_open.npz','source_license':'IGN HD Licence Ouverte 2.0; Ville de Paris PVP ODbL','limits':'Ground-support training field only. Smooth coarse basal field may bridge real small curb discontinuity; not a curb mesh or final physical grade. Vertex targets require separate actual per-side training TIN, all incident exact source faces supported. Exclude incompatible earlier temporary source and real basin. Preserve independent held cells.'}
(F/'distal_adjacent_base_grade_cp73.json').write_text(json.dumps(O,indent=2)+'\n');print({k:v for k,v in O.items()if k!='source_zone_geojson'})
