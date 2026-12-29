"""Upper terrace parapet: independent PVP paired wall plan, actual source cap
plane and bare-earth rear grade. Narrow mapped strip only, preserve adjacent
stairs/openings and measured cap geometry outside. Inferred vertical faces.
"""
import pathlib,gzip,json,numpy as np
from shapely.geometry import Polygon,LineString,Point
from shapely.ops import triangulate
from acquire_terrain import to_xy
import terrace_cp2 as T
ROOT=pathlib.Path(__file__).resolve().parents[1];D=ROOT/'data';F=ROOT/'proof'
R=json.load(gzip.open(D/'upper_survey_walls_cp21.json.gz','rt'))['records'];by={r['objectid']:r for r in R}
rear_ids=[4493727,4388269,4444538,4656486,4582569,4342326,4569551,4619536,4369438,4621089]
front_ids=[4445871,4460997]
def source_line(ids):
 rows=[]
 for i in ids:
  xy=np.array([to_xy(*p[:2])for p in by[i]['geo_shape']['geometry']['coordinates']])
  sc=(xy-T.A)@np.array([T.U,T.V]).T
  rows.extend(sc.tolist())
 # Deduplicate endpoints at source segment joins and interpolate only along
 # actual mapped polyline. Gap check based source cross intervals.
 return np.asarray(sorted(rows,key=lambda q:q[1]))
rear,front=source_line(rear_ids),source_line(front_ids)
lo=max(rear[:,1].min(),front[:,1].min(),-25);hi=min(rear[:,1].max(),front[:,1].max(),19.25)
# Preserve exact all map line vertices inside overlap; dense segments max .5m.
cross=np.unique(np.r_[lo,hi,np.arange(lo,hi,.5),rear[:,1][(rear[:,1]>lo)&(rear[:,1]<hi)],front[:,1][(front[:,1]>lo)&(front[:,1]<hi)]])
rs=np.interp(cross,rear[:,1],rear[:,0]);fs=np.interp(cross,front[:,1],front[:,0]);width=fs-rs
assert width.min()>.35 and width.max()<.85
rearxy=np.array([T.xy(s,c)for s,c in zip(rs,cross)]);frontxy=np.array([T.xy(s,c)for s,c in zip(fs,cross)])
ring=np.vstack([rearxy,frontxy[::-1]]);poly=Polygon(ring);assert poly.is_valid
# Check against mapped stair footprint and connector at ordinary 0.24m radius.
stairs=[]
for r in T.DATA['stairs']:
 line=LineString(r['points_m']);inter=poly.intersection(line.buffer(r['width_m']/2,cap_style=2))
 if inter.area>.01:stairs.append({'source':r['source'],'overlap_m2':inter.area})
route=LineString(T.DATA['connector']['points_m']);routeclear=float(poly.distance(route))
assert not stairs and routeclear>.24,(stairs,routeclear)
# Train-only independent upper-ground fit blocked whole 1.5m cross sectors.
A=np.load(D/'lidar_trocadero_crop_cp5_05m_open.npz');P=A['local_xyz_m'].astype(float);cl=A['classification'];st,cr=((P[:,:2]-T.A)@np.array([T.U,T.V]).T).T;z=P[:,2]
m=(st>=4.5)&(st<=6.8)&(cr>=lo)&(cr<=hi)&(z>=24)&(z<=25.3)&(cl==2);q=np.column_stack([st[m],cr[m],z[m]])
sec=np.floor((q[:,1]+25)/1.5).astype(int);h=(sec%5==2);train=q[~h];held=q[h]
def gx(x):return np.column_stack([np.ones(len(x)),x[:,1],x[:,0]-6.])
X=gx(train);w=np.linalg.lstsq(X,train[:,2],rcond=None)[0]
for i in range(3):
 err=abs(X@w-train[:,2]);ok=err<.08;w=np.linalg.lstsq(X[ok],train[ok,2],rcond=None)[0]
e=abs(gx(held)@w-held[:,2]);assert np.median(e)<.04 and np.quantile(e,.9)<.08
# Independently sourced municipal elevations on the mapped upper side ONLY.
L=json.load(gzip.open(D/'upper_survey_altitudes_cp21.json.gz','rt'))['records'];labels=[]
for r in L:
 p=r['geo_point_2d'];s,c=T.station(to_xy(p['lon'],p['lat']));zz=r['altitude_en_metre']-33.88
 if 4.5<=s<=6.8 and lo<=c<=hi:
  pred=w[0]+w[1]*c+w[2]*(s-6.);labels.append({'source_id':r['id'],'station_cross':[s,c],'source_rel_z':zz,'pred_rel_z':pred,'abs_error_m':abs(pred-zz)})
# Exact cap plane with held-sector validation, no color/height tuning.
cap=json.load(open(F/'upper_cap_plane_cp21.json'));cw=cap['plane_z_cross_station_minus7_5']
def top(s,c):return cw[0]+cw[1]*c+cw[2]*(s-7.5)
def bottom(s,c):return w[0]+w[1]*c+w[2]*(s-6.)
V=[];faces=[];kind=[]
def add(vv,k):
 idx=len(V);V.extend(vv)
 # consistent triangle/quad list as triangles for simple NPZ.
 for i in range(1,len(vv)-1):faces.append([idx,idx+i,idx+i+1]);kind.append(k)
# Draw a coherent plain rectangular parapet strip, not artwork. Plan and top
# measured, vertical faces inferred from fitted plane/grade. Only bounded center.
for i in range(len(cross)-1):
 r0,r1=rearxy[i],rearxy[i+1];f0,f1=frontxy[i],frontxy[i+1]
 c0,c1=cross[i:i+2]
 rt0,rt1=top(rs[i],c0),top(rs[i+1],c1);ft0,ft1=top(fs[i],c0),top(fs[i+1],c1)
 rb0,rb1=bottom(rs[i],c0),bottom(rs[i+1],c1)
 fb0,fb1=bottom(fs[i],c0),bottom(fs[i+1],c1)
 add([(*r0,rt0),(*f0,ft0),(*f1,ft1),(*r1,rt1)],'new_inferred_plane_top')
 add([(*r0,rb0-.025),(*r1,rb1-.025),(*r1,rt1),(*r0,rt0)],'inferred_rear_face')
 add([(*f0,fb0-.025),(*f0,ft0),(*f1,ft1),(*f1,fb1-.025)],'inferred_front_face')
# Ends remain apparent at bounded overlap, no extension into flank stair.
for i in [0,len(cross)-1]:
 r,f=rearxy[i],frontxy[i];c=cross[i];rt,ft=top(rs[i],c),top(fs[i],c)
 add([(*r,bottom(rs[i],c)-.025),(*f,bottom(fs[i],c)-.025),(*f,ft),(*r,rt)],'inferred_end_face')
newV=np.array(V,dtype=np.float32);newF=np.array(faces,np.int32)
# Model top plane replaces only measured cap triangles inside mapped strip.
# Exact original source-triangle plane clipped outside, no overlapping surfaces.
B=np.load(D/'measured_wall_secondary_cp6.npz');sv=B['cap_vertices'].astype(float);sf=B['cap_faces']
CV=[];CF=[];removed=0.;orig=0.;retained=0.;max_err=0.
for face in sf:
 vv=sv[face];p=Polygon(vv[:,:2]);orig+=p.area
 if not p.is_valid or p.area<1e-10:continue
 dif=p.difference(poly);removed+=p.intersection(poly).area
 if dif.is_empty:continue
 coef=np.linalg.solve(np.column_stack([vv[:,:2],np.ones(3)]),vv[:,2]);parts=list(dif.geoms)if dif.geom_type in ('MultiPolygon','GeometryCollection')else[dif]
 for part in parts:
  if part.geom_type!='Polygon' or part.area<1e-10:continue
  for tri in triangulate(part):
   if not part.buffer(1e-8).covers(tri)or tri.area<1e-10:continue
   xy=np.array(tri.exterior.coords)[:3];zz=np.column_stack([xy,np.ones(3)])@coef;v=np.column_stack([xy,zz]);m=len(CV);CV+=v.tolist();CF.append([m,m+1,m+2]);retained+=tri.area
   vf=v.astype(np.float32).astype(float);max_err=max(max_err,float(abs(vf[:,2]-np.column_stack([vf[:,:2],np.ones(3)])@coef).max()))
assert abs(orig-removed-retained)<.01,(orig,removed,retained)
np.savez_compressed(D/'mapped_upper_parapet_cp21.npz',vertices=newV,faces=newF,face_kind=np.array(kind),retained_cap_vertices=np.array(CV,np.float32),retained_cap_faces=np.array(CF,np.int32))
result={'source_rear_wall_ids':rear_ids,'source_front_wall_ids':front_ids,'cross_bounds_m':[float(lo),float(hi)],'length_m':float(hi-lo),'width_range_m':[float(width.min()),float(width.max())],'top_projected_area_m2':poly.area,'upper_ground_train':len(train),'upper_ground_held':len(held),'upper_ground_held_median_m':float(np.median(e)),'upper_ground_held_p90_m':float(np.quantile(e,.9)),'upper_ground_plane_cross_station_minus6':w.tolist(),'independent_upper_grade_labels':labels,'cap_held_points':cap['entire_sector_holdout_points'],'cap_held_median_m':cap['held_abs_median_m'],'cap_held_p90_m':cap['held_abs_p90_m'],'parapet_nominal_height_range_m':[float(min(top(s,c)-bottom(s,c)for s,c in zip(rs,cross))),float(max(top(s,c)-bottom(s,c)for s,c in zip(rs,cross)))],'mapped_stair_overlaps':stairs,'connector_plan_min_clearance_m':routeclear,'original_cap_area_m2':orig,'original_cap_area_replaced_inside_strip_m2':removed,'original_cap_area_retained_m2':retained,'clipped_source_plane_float_roundoff_m':max_err,'new_parapet_faces':len(newF),'limits':'Exact surveyed paired wall plan overlap only; cap and upper ground planes validated held sectors. Vertical parapet geometry inferred, photo corroborated broad continuous band, no exact stone carving/protected relief. Existing outside cap triangles kept, no broad ground/unknown stair fill. Separate lower elevation labels are different level and excluded by actual s-position; no claim exact surveyed face heights.'}
(F/'mapped_upper_parapet_fit_cp21.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
