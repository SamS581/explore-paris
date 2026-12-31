"""CP88 original bounded representative broadleaf context geometry.
Existing OSM proxy crown center / envelope and world height retained;
not an exact species, inventory height or reconstruction claim.
"""
import math,random
from mathutils import Vector
def draw(rec,batches,beam):
 x,y=rec['osm_xy_m'];ground=rec['actual_ground_support_z_m'];lo,hi=map(Vector,rec['original_crown_bounds_m']);center=Vector(rec['original_crown_center_m']);rad=Vector(rec['original_crown_semiaxes_m']);h=rec['original_inferred_height_m'];rr=rec['old_trunk_radius_m'];seed=int(rec['osm_id'].split('/')[-1]);rng=random.Random(seed+88031);o=Vector((x,y,ground));up=Vector((0,0,1));oldlo=lo.copy();oldhi=hi.copy()
 # Use exact old angular bounding box plus continuous prior inferred
 # ellipsoid, not an enlarged new silhouette or assigned species.
 def inside(p,eps=1e-5):
  return all(lo[i]-eps<=p[i]<=hi[i]+eps for i in range(3)) and sum(((p[i]-center[i])/rad[i])**2 for i in range(3))<=1+eps
 def constrain(p,fac=.95):
  q=p-center;r=math.sqrt(sum((q[i]/rad[i])**2 for i in range(3)))
  if r>fac:q*=fac/r
  v=center+q
  for i in range(3):v[i]=max(lo[i]+.015,min(hi[i]-.015,v[i]))
  return v
 count={'woody_segments':0,'primary_branches':0,'secondary_branches':0,'cards':0};cv=[];phase=rng.uniform(0,math.tau)
 def wood(a,b,r0,r1,sides=6):
  if (b-a).length<.015:return
  beam('bark',a,b,max(.008,r0),sides,max(.004,r1));count['woody_segments']+=1
 bottom=Vector((x,y,ground-.025));collar=Vector((x,y,ground+.22));wood(bottom,collar,rr*1.03,rr*.92,9)
 lean=Vector((rng.uniform(-.12,.12)*rad.x,rng.uniform(-.12,.12)*rad.y,0));stem=[collar,o+up*(max(.30,center.z-ground)*.35),center+lean-up*rad.z*.55,center+lean*.85,constrain(center+lean+up*rad.z*.53,.90)]
 widths=[rr*.92,rr*.78,rr*.58,rr*.34,rr*.08]
 for i in range(len(stem)-1):wood(stem[i],stem[i+1],widths[i],widths[i+1],8)
 def card(p,d,variant=None,small=False):
  p=constrain(p,.96);d=Vector(d)
  if d.length<.01:return
  d.normalize();w0=d.cross(up)
  if w0.length<.04:w0=d.cross(Vector((0,1,0)))
  w0.normalize();L=rng.uniform(.65,.82)if not small else rng.uniform(.40,.50);W=rng.uniform(.55,.76)if not small else rng.uniform(.32,.43)
  def corners(v,w):return [p-w*W/2,p+w*W/2,p+w*W/2+v*L,p-w*W/2+v*L]
  inward=(center-p)
  if inward.length<.02:inward=Vector((1,0,.2))
  inward.normalize();dirs=[d,inward,(d+inward*1.5).normalized()]
  for j in range(6):
   a=rng.uniform(0,math.tau);zz=rng.uniform(-.8,.8);dirs.append(Vector((math.cos(a)*math.sqrt(1-zz*zz),math.sin(a)*math.sqrt(1-zz*zz),zz)))
  vs=None
  for v in dirs:
   if v.length<.01:continue
   w=v.cross(up)
   if w.length<.03:w=v.cross(Vector((0,1,0)))
   w.normalize()
   for roll in (rng.uniform(-1.2,1.2),0,.7,-.7,1.45):
    a=(math.cos(roll)*w+math.sin(roll)*v.cross(w)).normalized();test=corners(v,a)
    if all(inside(q)for q in test):vs=test;break
   if vs is not None:break
  if vs is None:return
  k=rng.randrange(4)if variant is None else variant;batches['spray'+str(k)].add(vs,[(0,1,2,3)]);cv.extend(vs);count['cards']+=1
 # Irregular scaffold branches across a broadleaf-shaped crown. Principal
 # branch height, azimuth and lateral reach differ by OSM seed.
 n=11+rng.randrange(3)
 for j in range(n):
  a=phase+j*2.399963+rng.uniform(-.31,.31);v=Vector((math.cos(a),math.sin(a),0));f=-.55+1.13*j/max(1,n-1)+rng.uniform(-.12,.12);reach=math.sqrt(max(.15,1-f*f))*rng.uniform(.62,.86)
  tip=constrain(center+Vector((v.x*rad.x*reach,v.y*rad.y*reach,f*rad.z)),.88);root=stem[1]+(stem[3]-stem[1])*max(.04,min(.87,(j+1)/n));bend=root+(tip-root)*.48+up*rng.uniform(-.10,.16);br=rr*rng.uniform(.13,.29)*(1-.32*j/n)
  wood(root,bend,br,br*.62,7);wood(bend,tip,br*.62,br*.30,6);count['primary_branches']+=1
  for k in range(4):
   aa=a+(k-1.5)*rng.uniform(.32,.52);vv=Vector((math.cos(aa),math.sin(aa),0));ff=max(-.82,min(.84,f+rng.uniform(-.22,.27)));rho=math.sqrt(max(.09,1-ff*ff))*rng.uniform(.65,.96)
   anchor=constrain(center+Vector((vv.x*rad.x*rho,vv.y*rad.y*rho,ff*rad.z)),.92);base=bend+(tip-bend)*rng.uniform(.58,1.0);wood(base,anchor,br*.25,br*.10,5);count['secondary_branches']+=1
   for m in range(3):
    az=aa+(m-1)*.73;direction=Vector((math.cos(az),math.sin(az),rng.uniform(-.65,.75)));twig=constrain(anchor+direction*min(.48,rad.x*.20),.96);wood(anchor,twig,br*.085,.009,5)
    for q in range(4):
     at=twig+(anchor-twig)*rng.uniform(.0,.55);ang=az+q*math.tau/4+rng.uniform(-.4,.4);card(at,Vector((math.cos(ang),math.sin(ang),rng.uniform(-.65,.85))))
 # Natural top leader with small physically scaled cards near upper old crown;
 # no generic opaque blob. Slight inward adjustment preserves prior envelope.
 top=constrain(center+up*rad.z*.87+lean*.3,.92);wood(stem[-1],top,rr*.06,.013,6)
 for j in range(12):
  a=phase+j*2.399963;pp=constrain(top+Vector((math.cos(a)*rad.x*.16,math.sin(a)*rad.y*.16,-.15)),.92);wood(top,pp,.015,.008,5);card(pp,Vector((math.cos(a)*.50,math.sin(a)*.50,.85)),small=True)
 # Internal connecting sprays increase fine canopy opacity without solid mass.
 for j in range(32):
  a=phase+j*2.399963;f=rng.uniform(-.68,.72);rho=math.sqrt(max(.15,1-f*f))*rng.uniform(.22,.64);p=constrain(center+Vector((math.cos(a)*rad.x*rho,math.sin(a)*rad.y*rho,f*rad.z)),.84);base=center+lean*.55;wood(base,p,.022,.009,5)
  for q in range(3):
   ang=a+q*math.tau/3;card(p,Vector((math.cos(ang),math.sin(ang),rng.uniform(-.45,.75))))
 assert cv and count['cards']>=280 and count['cards']<=760,(rec['osm_id'],count)
 assert all(inside(v)for v in cv)
 mins=[min(p[i]for p in cv)for i in range(3)];maxs=[max(p[i]for p in cv)for i in range(3)]
 # Preserve overall silhouette extents at LOD resolution; no new crown
 # exceeds old world bounds, and all three spans remain broadly comparable.
 ratio=[(maxs[i]-mins[i])/(hi[i]-lo[i])for i in range(3)];assert min(ratio)>.65 and max(ratio)<=1.0001,(rec['osm_id'],ratio)
 assert hi.z-maxs[2]<max(.45,.07*h),(rec['osm_id'],hi.z,maxs[2])
 return {'osm_id':rec['osm_id'],'old_inferred_crown_bounds_m':[list(oldlo),list(oldhi)],'actual_new_leaf_card_bounds_m':[mins,maxs],'actual_new_leaf_span_ratio':ratio,'actual_old_inferred_height_m':h,'actual_ground_support_m':ground,'original_trunk_radius_inferred_m':rr,**count}
