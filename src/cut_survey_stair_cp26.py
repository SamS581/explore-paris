"""Exact convex polygon subtraction from welded CP20/25 source terrain.
Preserve all unaffected faces/flags and interpolated elevations on fragments.
The tread surface is distinct, with independently fitted z and source width."""
import json,pathlib, numpy as np
from shapely.geometry import Polygon,LineString
import terrace_cp2 as TC
from terrace_cut_cp3 import clip,area
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';P=R/'proof'
Q=np.load(D/'mapped_lower_stair_cp26.npz');ring=Q['outline_xy_m'].tolist();poly=Polygon(ring)
if not poly.exterior.is_ccw:ring=ring[::-1]
a=np.load(D/'lidar_joined_ground_cp8.npz');v=a['vertices'];f=np.vstack([a['faces'],np.load(D/'adaptive_ground_gap_faces_cp9.npz')['faces']])
C=np.load(D/'path_material_exact_cp13.npz');w=np.load(D/'path_material_exact_welded_cp20.npz');mask=np.ones(len(f),bool);mask[C['replace_face_indices']]=False
flags=np.zeros(len(f),bool);flags[C['whole_inside_indices']]=True
f=np.vstack([f[mask],w['new_faces']]);flags=np.r_[flags[mask],C['new_inside_flags']];v=np.vstack([v,w['vertices_new']]).astype(float)
assert len(f)==len(flags)
for b in TC.BASIN_PLANES: assert poly.intersection(Polygon(b['ring_m'])).area<1e-6,b['source']
connector=LineString(TC.DATA['connector']['points_m']);in_connector=poly.intersection(connector).length
e=v[f,:2];lo=np.min(ring,axis=0);hi=np.max(ring,axis=0);sel=np.flatnonzero(np.all(e.max(1)>=lo,1)&np.all(e.min(1)<=hi,1))
newv=[];newf=[];newflags=[];removed=[];removed_area=0.;original_affected=0.;kept_area=0.
for i in sel:
 pts=v[f[i]].tolist();inside=pts;out=[]
 for x,y in zip(ring,ring[1:]+ring[:1]):
  fn=lambda p:(y[0]-x[0])*(p[1]-x[1])-(y[1]-x[1])*(p[0]-x[0])
  outside=clip(inside,fn,False);inside=clip(inside,fn,True)
  if len(outside)>=3 and area(outside)>1e-10:out.append(outside)
  if not inside:break
 if len(inside)<3 or area(inside)<1e-9:continue
 removed.append(int(i));ar=area(inside);removed_area+=ar;original_affected+=area(pts)
 for piece in out:
  for j in range(1,len(piece)-1):
   tri=[piece[0],piece[j],piece[j+1]];ar=area(tri)
   if ar<=1e-10:continue
   k=len(v)+len(newv);kept_area+=ar;newv+=tri;newf.append([k,k+1,k+2]);newflags.append(bool(flags[i]))
assert abs(original_affected-removed_area-kept_area)<1e-6
assert removed_area/poly.area>.94
# New treads' planes only within mapped footprint; existing perimeter surfaces untouched.
# Fit outer landing grades on source-near side with separate cross-block holdout.
L=np.load(D/'lidar_trocadero_crop_cp5_05m_open.npz');g=L['local_xyz_m'][L['classification']==2].astype(float);st,cr=((g[:,:2]-TC.A)@np.array([TC.U,TC.V]).T).T
held=(np.floor((cr+14.06)/1.).astype(int)%4)==1
fit=json.load(open(P/'mapped_lower_stair_fit_cp26.json'));landing=[];extra_v=[];extra_f=[]
for i in (0,-1):
 edge=Q['edge_xy_m'][i];a,b=np.array([TC.station(q)for q in edge]);ss=a[0]+(cr-a[1])/(b[1]-a[1])*(b[0]-a[0]);dt=st-ss
 M=(cr>a[1]+.25)&(cr<b[1]-.25)&((dt<-.07)&(dt>-.55) if i==0 else (dt>.07)&(dt<.55));tr=M&~held;te=M&held
 coef=np.linalg.lstsq(np.column_stack([np.ones(tr.sum()),cr[tr]]),g[tr,2],rcond=None)[0];err=abs(coef[0]+coef[1]*cr[te]-g[te,2]);assert te.sum()>10 and np.quantile(err,.9)<.07
 q=fit['fits'][i];cc=np.array([a[1],b[1]]);z0=coef[0]+coef[1]*cc;z1=q['z_intercept_m']+q['cross_slope']*cc
 diff=z0-z1
 assert max(abs(diff))<.18
 vv=[[*edge[0],z0[0]],[*edge[1],z0[1]],[*edge[1],z1[1]],[*edge[0],z1[0]]];k=len(Q['vertices'])+len(extra_v);extra_v+=vv;extra_f.append([k,k+1,k+2,k+3])
 landing.append({'edge_index':i,'train':int(tr.sum()),'held':int(te.sum()),'held_median_m':float(np.median(err)),'held_p90_m':float(np.quantile(err,.9)),'landing_minus_tread_edge_m':diff.tolist()})
np.savez_compressed(D/'mapped_lower_stair_cut_cp26.npz',removed_face_indices=np.array(removed,int),new_vertices=np.array(newv),new_faces=np.array(newf,int),new_inside_flags=np.array(newflags,bool),extra_landing_riser_vertices=np.array(extra_v),extra_landing_riser_faces=np.array(extra_f,int))
audit={'footprint_m2':poly.area,'original_terrain_area_removed_m2':removed_area,'original_affected_area_m2':original_affected,'area_fragments_preserved_m2':kept_area,'area_conservation_abs_m2':abs(original_affected-removed_area-kept_area),'removed_faces':len(removed),'new_clipped_original_faces':len(newf),'unchanged_source_faces':len(f)-len(removed),'footprint_basin_overlap_m2':0,'mapped_connector_overlap_m':in_connector,'landing_fits':landing,'limits':'No original surface removed outside exact mapped stair footprint. Landing transition source-fit faces only; neighboring grade unknown. Connector overlap does not certify physically traversable route.'}
(P/'mapped_lower_stair_cut_cp26.json').write_text(json.dumps(audit,indent=2)+'\n');print(json.dumps(audit,indent=2))
