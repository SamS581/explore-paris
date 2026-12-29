"""Reconstruct only point-supported vertical faces near mapped retaining lines.
Airborne LiDAR may omit most of a real vertical face; do not fill unsupported parts.
"""
import numpy as np,pathlib,json,math,os
from scipy.spatial import Delaunay
import terrace_cp2 as t
ROOT=pathlib.Path(__file__).resolve().parents[1];SFX='_05m' if os.environ.get('PARIS_GROUND_RES')=='0.5'else '';D=np.load(ROOT/'data'/f'lidar_trocadero_crop_cp5{SFX}_open.npz');P=D['local_xyz_m'].astype(float);C=D['classification'];G=P[(C==2)|(C==6)]
# Test only three major mapped retaining boundaries; use actual classified ground/building
# hits within 0.40m of mapped line. Fit independent vertical planes per segment.
targets={'way/1501601915','way/549724587','way/549724589'}
verts=[];faces=[];stats=[]
for w in t.DATA['walls']:
 if w['source']not in targets:continue
 for a,b in zip(w['points_m'],w['points_m'][1:]):
  a,b=np.array(a),np.array(b);d=b-a;L=np.linalg.norm(d)
  if L<.5:continue
  u=d/L;n=np.array([-u[1],u[0]]);r=G[:,:2]-a;s=r@u;lat=r@n
  mask=(s>=0)&(s<=L)&(np.abs(lat)<=.4);q=G[mask];ss=s[mask];ll=lat[mask]
  if len(q)<12:continue
  # Horizontal sub-bin: require multiple heights within <=.7m of the same
  # along-wall position, not only separate crest/base points far apart.
  bk=np.floor(ss/.7).astype(int);chunks=[]
  for k in np.unique(bk):
   mk=bk==k;z=q[mk,2]
   if len(z)>=4 and np.ptp(z)>=.65:
    # Keep only bins where actual points populate at least 3 of the vertical
    # categories, refusing crest/base-only inferred wall fill.
    zz=np.unique(np.floor(z/.35).astype(int))
    if len(zz)>=3:chunks.extend(np.where(mk)[0].tolist())
  if len(chunks)<15:continue
  chosen=np.array(sorted(set(chunks)));q=q[chosen];ss=ss[chosen];lat=ll[chosen]
  # Fit measured lateral center; if tilted/rough, retain actual source points
  # and reject outlying distances rather than projecting whole wall/landings.
  m=np.median(lat);ok=np.abs(lat-m)<.27;q=q[ok];ss=ss[ok];lat=lat[ok]
  if len(q)<10:continue
  # Deduplicate very close point pairs in local along-wall / vertical space.
  uv=np.column_stack([ss,q[:,2]]);_,ix=np.unique(np.round(uv/.10).astype(int),axis=0,return_index=True);q=q[ix];uv=uv[ix]
  if len(q)<10 or np.ptp(uv[:,1])<.65:continue
  try:tri=Delaunay(uv).simplices
  except Exception:continue
  q2=uv[tri];edge=np.linalg.norm(np.roll(q2,-1,axis=1)-q2,axis=2);area=.5*np.abs(np.cross(q2[:,1]-q2[:,0],q2[:,2]-q2[:,0]));valid=(edge.max(1)<=.95)&(area>.001)
  if not valid.any():continue
  # Use actual LIDAR 3D point coordinates, no flattening to guessed wall height.
  start=len(verts);verts.extend(q.tolist());faces.extend((tri[valid]+start).tolist())
  stats.append({'source':w['source'],'mapped_segment_length_m':float(L),'actual_support_points':len(q),'vertical_projected_area_m2':float(area[valid].sum()),'accepted_triangles':int(valid.sum()),'actual_lateral_span_m':float(np.ptp(lat)),'actual_z_span_m':float(np.ptp(q[:,2]))})
out=ROOT/'data'/f'lidar_wall_mesh_cp5{SFX}.npz';np.savez_compressed(out,vertices=np.array(verts,dtype=np.float32).reshape(-1,3),faces=np.array(faces,dtype=np.int32).reshape(-1,3))
r={'method':'classified ground/building returns within 0.4m OSM retaining line, multiple supported vertical bins, actual XYZ triangles max edge .95m','source_candidate_segments':len(stats),'triangles':len(faces),'vertices':len(verts),'vertical_projected_area_m2':sum(q['vertical_projected_area_m2']for q in stats),'segments':stats,'limits':'Patch fragments only. No reconstruction of occluded or broad missing wall faces, no interpolation beyond point support.'}
(ROOT/'proof'/f'lidar_wall_fit_cp5{SFX}.json').write_text(json.dumps(r,indent=2)+'\n')
print('actual measured wall fragments',len(stats),'vertices',len(verts),'triangles',len(faces),'projected m2',r['vertical_projected_area_m2'])
