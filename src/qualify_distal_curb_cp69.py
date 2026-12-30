"""Exact shared road/sidewalk source edge, independent survey labels/LiDAR and CP68 grade.
No candidate mesh; refuse floating curb where adjacent model's sidewalk grade disagrees.
"""
import pathlib,json,gzip,hashlib,numpy as np
from shapely.geometry import Polygon,Point,LineString,box
from shapely.strtree import STRtree
import terrace_cp2 as T
from acquire_terrain import to_xy
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data'
def load(n):return json.load(gzip.open(D/n,'rt'))
def polygon(r):
 return Polygon([T.station(to_xy(*q))for q in r['geo_shape']['geometry']['coordinates'][0]])
names=['distal_paving_chaussees_cp69.json.gz','distal_paving_trottoirs-emprises_cp69.json.gz','distal_paving_trottoirs_cp69.json.gz']
J=[load(n)for n in names];assert all('ODbL' in j['license']for j in J)
road,walk=[polygon(j['records'][0])for j in J[:2]]
assert road.is_valid and walk.is_valid and road.intersection(walk).area<.001
# Both source layers have identical surveyed line coordinates. This skips
# polygon boundary all other areas and deliberately qualifies only corner.
common=road.boundary.intersection(walk.boundary).intersection(box(191.1,19.,203.,31.5));lines=[g for g in (list(common.geoms)if hasattr(common,'geoms')else[common])if g.geom_type=='LineString'];assert sum(l.length for l in lines)>10
# Paired directly surveyed label positions on opposite sides, not assumed
# heights based on street standard. A same-date old source, LiDAR independent.
A={r['id']:r for r in load('distal_basin_survey_altitudes_cp62.json.gz')['records']}
pairs=[(1250969,1246991),(1250968,1246990),(1250967,1245763),(1250966,1245765),(1250965,1245764),(1250964,1245767),(1250963,1245768)]
Q=load('actual_distal_exterior_geometry_cp65.json.gz')['objects']['IGN terrain, 25 m grid, ground datum at tower']['local_faces'];C=json.load(open(D/'distal_vertex_grade_cp66.json'));V=[np.array(C['candidate_face_xyz'].get(str(q['face_id']),q['xyz']))for q in Q];tree=STRtree([Polygon(a[:,:2])for a in V])
def zact(p):
 xy=T.xy(*p);hit=[]
 for i in tree.query(Point(xy),predicate='intersects'):
  a=V[i];w=np.linalg.solve(np.c_[a[:,:2],np.ones(3)],a[:,2]);hit.append(float(np.r_[xy,1]@w))
 return max(hit)if hit else None
L=np.load(D/'lidar_distal_exterior_cp65_05m_open.npz');g=L['local_xyz_m'][L['classification']==2];sc=(g[:,:2]-T.A)@np.array([T.U,T.V]).T
res=[]
for upper,lower in pairs:
 r=[A[upper],A[lower]];x=np.array([T.station(to_xy(*v['geo_shape']['geometry']['coordinates']))for v in r]);z=np.array([v['altitude_en_metre']-T.DATUM for v in r]);d=np.linalg.norm(x[0]-x[1]);direct=[zact(p)for p in x];assert d<.13 and .07<z[0]-z[1]<.19
 mid=x.mean(0);normal=(x[0]-x[1])/d;tangent=np.array([-normal[1],normal[0]])
 s=(sc-mid)@tangent;c=(sc-mid)@normal
 # Compare robust medians at 0.18–0.6m outside both label points;
 # detrend across station using fitted plane and 0.5m spatial held block.
 obs=[]
 for sign in (1,-1):
  use=(abs(s)<1.0)&(sign*c>.18)&(sign*c<.65);q=np.c_[s[use],c[use],np.ones(use.sum())];vals=g[use,2];block=np.floor(sc[use]/.5).astype(int);hold=(block[:,0]*37+block[:,1]*17)%5==0
  if use.sum()>=5:
   coeff=np.linalg.lstsq(q,vals,rcond=None)[0];pred=float(np.array([0,sign*.35,1])@coeff)
  else:pred=None
  hd=None
  if (~hold).sum()>=4 and hold.sum()>=2:
   fit=np.linalg.lstsq(q[~hold],vals[~hold],rcond=None)[0];hd=float(np.quantile(abs(q[hold]@fit-vals[hold]),.9))
  obs.append({'count':int(use.sum()),'held_count':int(hold.sum()),'local_plane_held_p90_m':hd,'estimated_class2_side_grade_at_offset_035m':pred,'median_m':float(np.median(vals))if len(vals)else None})
 res.append({'upper_lower_ids':[upper,lower],'station_cross_m':x.tolist(),'source_label_z_m':z.tolist(),'source_plan_pair_separation_m':float(d),'source_vertical_drop_m':float(z[0]-z[1]),'actual_CP68_z_m':direct,'actual_grade_errors_m':[float(a-b)for a,b in zip(direct,z)],'lidar_side_grade_diagnostic':obs})
O={'source_geo_files':{n:{'sha256':hashlib.sha256((D/n).read_bytes()).hexdigest(),'license':j['license']}for n,j in zip(names,J)},'source_shared_boundary_length_m':sum(l.length for l in lines),'source_shared_boundary_pieces_sc_m':[list(l.coords)for l in lines],'source_road_id':J[0]['records'][0]['objectid'],'source_sidewalk_class':J[1]['records'][0]['lib_level'],'source_paired_levels':res,'documentary_reference':'2022 DiscoA340 CC BY-SA4.0 references/distal_palais_discoa340_2022_cp68.jpg shows real low curb at dark road/light sidewalk, source class only and no copied pixels','limits':'Exact municipal boundary in local transformed frame; old paired elevations and 2023 independent sparse LiDAR corroborate actual raised edge but not whole current sidewalk grade. Current CP68 almost continuous plane across curb, upper grade under by ~0.1–0.3m. No unsupported floating curb or mesh mutation allowed. Reconstruct coherent adjacent sidewalk grade only if further independent source supports it.'}
(D/'distal_curb_diagnostic_cp69.json').write_text(json.dumps(O,indent=2)+'\n')
print('measured shared boundary',O['source_shared_boundary_length_m'])
for r in res:print(r['upper_lower_ids'],r['source_vertical_drop_m'],r['actual_grade_errors_m'],r['lidar_side_grade_diagnostic'])
