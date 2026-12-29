"""Original branched Paulownia LOD constrained by actual observed occupied
training source anchors and documented measured envelope. No floating blobs."""
import math,random,numpy as np
from mathutils import Vector
def draw_tree(rec,points,z,batches,beam):
 x,y=rec['osm_xy_m'];root=Vector((x,y,z));up=Vector((0,0,1));rr=rec['source_trunk_radius_assumed_1.3m_m'];rng=random.Random(34000+rec['municipal_id'])
 lo,hi=np.array(rec['canopy_05_95_bounds_m']);lo-=.65;hi+=.65;hi[2]=min(hi[2],rec['source_top_world_m']+.20)
 audit={'wood_segments':0,'cards':0,'active_anchor_indices':[],'actual_card_centers_m':[],'inward_fallback_shifts_m':[],'modeled_leaf_bounds_m':[None,None]}
 bounds=[]
 def wood(a,b,r0,r1,sides=6):
  if (b-a).length<.03:return
  beam('paulownia_bark_cp34',a,b,max(.006,r0),sides,max(.004,r1));audit['wood_segments']+=1
 stemz=max(z+2.,lo[2]-.20);stem=Vector((x,y,stemz));middle=Vector((x+rng.uniform(-.08,.08),y+rng.uniform(-.08,.08),z+1.3))
 wood(root,middle,rr*1.12,rr,8);wood(middle,stem,rr,rr*.56,8)
 P=np.asarray(points);theta=(np.arctan2(P[:,1]-y,P[:,0]-x)+math.tau)%math.tau;sector=np.floor(theta/(math.tau/10)).astype(int);groups={}
 # Actual anchor sectors and 3 source height bands; branch center positions
 # derived from training occupancy, not unsupported fabricated canopy ellipses.
 for sec in range(10):
  idx=np.flatnonzero(sector==sec)
  if not len(idx):continue
  center=np.median(P[idx],axis=0);main=Vector(center);origin=stem-up*rng.uniform(.0,.40);bend=origin+(main-origin)*.48+up*.12
  wood(origin,bend,rr*.31,rr*.20,7);wood(bend,main,rr*.20,rr*.10,6)
  thresholds=np.quantile(P[idx,2],[1/3,2/3]);band=np.searchsorted(thresholds,P[idx,2],side='right')
  for k in range(3):
   ii=idx[band==k]
   if not len(ii):continue
   secondary=Vector(np.median(P[ii],axis=0));wood(main,secondary,rr*.10,rr*.04)
   for j in ii:groups[int(j)]=secondary
 assert len(groups)==len(P)
 for j,p in enumerate(P):
  pt=Vector(p);sec=groups[j];made=0
  # Occupied-source anchor center stays fixed, three differently oriented
  # physical sprays. Twig attaches the alpha card's branch base.
  for k in range(3):
   theta=rng.uniform(0,math.tau);d=Vector((math.cos(theta),math.sin(theta),rng.uniform(-.7,.9))).normalized();w=d.cross(Vector((rng.uniform(-.35,.35),rng.uniform(-.35,.35),1)))
   if w.length<.01:w=d.cross(Vector((1,0,0)))
   w.normalize();rotate=rng.uniform(-.8,.8);w=(math.cos(rotate)*w+math.sin(rotate)*d.cross(w)).normalized()
   chosen=None
   for scale in (1.,.82,.65,.48):
    a=d*(1.25*scale/2);b=w*(1.4*scale/2);vv=[pt-a-b,pt-a+b,pt+a+b,pt+a-b];v0=np.array([list(v)for v in vv])
    if np.all(v0>=lo)&np.all(v0<=hi):chosen=vv;break
   if chosen is None:continue
   base=(chosen[0]+chosen[1])/2;wood(sec,base,rr*.035,.009,5)
   batches['paulownia_spray_cp34_'+str(rng.randrange(3))].add(chosen,[(0,1,2,3)])
   audit['cards']+=1;made+=1;bounds.extend([list(v)for v in chosen]);audit['actual_card_centers_m'].append(list(pt))
  if not made and np.all(p>=lo) and np.all(p<=hi):
   # At measured boundary, fit an original spray parallel to the face with
   # smallest physically necessary inward center translation (<=.35m).
   # Envelope and original active-anchor gate remain unchanged. This is a
   # bounded modeled location variation, not new observed source evidence.
   axes=[Vector((1,0,0)),Vector((0,1,0)),Vector((0,0,1))]
   for scale in (.65,.48):
    candidates=[]
    for u,v0 in ((0,1),(0,2),(1,2)):
     du=axes[u]*1.25*scale/2;dv=axes[v0]*1.4*scale/2;margin=np.abs(np.array(du))+np.abs(np.array(dv))
     if np.any(hi-lo<2*margin):continue
     center=np.clip(p,lo+margin,hi-margin);shift=float(np.linalg.norm(center-p))
     if shift<=.35:candidates.append((shift,Vector(center),du,dv))
    if not candidates:continue
    shift,c0,du,dv=min(candidates,key=lambda a:a[0]);chosen=[c0-du-dv,c0-du+dv,c0+du+dv,c0+du-dv]
    if not (np.all(np.array(chosen)>=lo-1e-5)and np.all(np.array(chosen)<=hi+1e-5)):continue
    base=(chosen[0]+chosen[1])/2;wood(sec,base,rr*.035,.009,5)
    batches['paulownia_spray_cp34_'+str(rng.randrange(3))].add(chosen,[(0,1,2,3)])
    audit['cards']+=1;made+=1;bounds.extend([list(v)for v in chosen]);audit['actual_card_centers_m'].append(list(c0));audit['inward_fallback_shifts_m'].append(shift);break
  if made:audit['active_anchor_indices'].append(j)
 assert len(audit['active_anchor_indices'])>=.90*len(P),(rec['municipal_id'],len(audit['active_anchor_indices']),len(P))
 B=np.array(bounds);audit['modeled_leaf_bounds_m']=[B.min(0).tolist(),B.max(0).tolist()];assert np.all(B>=lo-1e-5)and np.all(B<=hi+1e-5)
 audit.update({'source_municipal_id':rec['municipal_id'],'source_osm_id':rec['osm_id'],'actual_ground_support_m':z,'source_ground_m':rec['source_ground_z_m'],'modeled_root_xyz_m':list(root),'source_radius_assumed_1.3m_m':rr,'source_envelope_expanded_bounds_m':[lo.tolist(),hi.tolist()],'source_anchor_total':len(P),'source_top_m':rec['source_top_world_m'],'limits':'All leaf card centers constrained by actual occupied training source anchors and geometrically connected by original modeled branches. Leaf extent clipped via scale rejection within measured quantile envelope+0.65m; no scanned individual leaves or exact branch measurement.'})
 return audit
