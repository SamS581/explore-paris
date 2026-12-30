"""Original deterministic bounded broadleaf branch and leaf-spray mid-distance LOD.
Inventory height and circumference fixed source quantities; source-genus representative crown and
branches inferred. No scaled ellipsoid or floating voxel geometry."""
import math,random
from mathutils import Vector
def draw_tree(rec,z,batches,beam):
 x,y=rec['osm_xy_m'];h=rec['source_height_m'];r=rec['modeled_trunk_radius_at_1.3m_m'];R=rec['inferred_crown_radius_m']
 rng=random.Random(int(rec['municipal_id'])+31031);o=Vector((x,y,z));up=Vector((0,0,1));stem_bend=Vector((rng.uniform(-.3,.3),rng.uniform(-.3,.3),0))
 limit=R+max(.20,.04*h)
 def confine(p,margin=.09):
  d=Vector((p.x-x,p.y-y,0));r0=d.length
  if r0>limit-margin:
   p=Vector(p);p.x=x+d.x*(limit-margin)/r0;p.y=y+d.y*(limit-margin)/r0
  return p
 count={'woody_segments':0,'cards':0,'primary_branches':0,'secondary_branches':0,'terminal_twigs':0};mins=[1e8,1e8,1e8];maxs=[-1e8]*3
 def record(p):
  for i in range(3):mins[i]=min(mins[i],p[i]);maxs[i]=max(maxs[i],p[i])
 def wood(a,b,r0,r1,n=6):
  if (b-a).length<.025:return
  beam('plane_bark_cp31',a,b,max(.008,r0),n,max(.004,r1));count['woody_segments']+=1;record(a);record(b)
 # Branch radius at the conventional 1.3m modeled section derived from source
 # circumference; measurement datum itself not specified by municipal row.
 stem=[o,o+1.3*up,o+h*.21*up+stem_bend*.35,o+h*.42*up+stem_bend*.65,o+h*.63*up+stem_bend,o+h*.82*up+stem_bend*1.3]
 widths=[r*1.18,r,r*.73,r*.54,r*.33,r*.09]
 for i in range(len(stem)-1):wood(stem[i],stem[i+1],widths[i],widths[i+1],10)
 def card(anchor,d,variant=None,force_top=False):
  d=Vector(d)
  if d.length<.01:d=Vector((1,0,.4))
  d.normalize();w=d.cross(Vector((rng.uniform(-.35,.35),rng.uniform(-.35,.35),1)))
  if w.length<.02:w=d.cross(Vector((0,1,0)))
  w.normalize();theta=rng.uniform(-.6,.6);w=(math.cos(theta)*w+math.sin(theta)*d.cross(w)).normalized()
  scale=rng.uniform(.84,1.0);size=1.7*scale;width=2.2*scale
  # Keep identical physical card dimensions. If a proposed card exceeds
  # the inferred crown envelope, rotate it at its existing branch anchor.
  # No detached card shifts or leaf-image rescaling.
  def corners(v,w):return [anchor-w*width/2,anchor+w*width/2,anchor+w*width/2+v*size,anchor-w*width/2+v*size]
  def admissible(vs):return max(q.z for q in vs)<=z+h+.02 and all(math.hypot(q.x-x,q.y-y)<=limit+1e-5 for q in vs)
  vs=corners(d,w)
  if not admissible(vs):
   inward=Vector((x-anchor.x,y-anchor.y,0));inward=Vector((1,0,0))if inward.length<.01 else inward.normalized()
   base=math.atan2(inward.y,inward.x);dz=max(-.8,min(.8,d.z));ds=[d]
   for turn in (0,.45,-.45,.85,-.85,1.28,-1.28,1.57,-1.57):
    a=base+turn;ds.append(Vector((math.sqrt(1-dz*dz)*math.cos(a),math.sqrt(1-dz*dz)*math.sin(a),dz)))
   chosen=None
   for dd in ds:
    ww=dd.cross(Vector((0,0,1)))
    if ww.length<.02:ww=dd.cross(Vector((0,1,0)))
    ww.normalize()
    for roll in (0,.55,-.55,1.0,-1.0,1.57):
     wr=(math.cos(roll)*ww+math.sin(roll)*dd.cross(ww)).normalized();test=corners(dd,wr)
     if admissible(test):chosen=test;break
    if chosen is not None:break
   if chosen is None:return
   vs=chosen
  k=rng.randrange(4)if variant is None else variant;batches['plane_spray_cp31_'+str(k)].add(vs,[(0,1,2,3)]);count['cards']+=1
  for v in vs:record(v)
 # Irregular branching pattern: broad rounded crown, top branches taper,
 # 12–14 major scaffold limbs with individual curvature and layered sprays.
 n=13;phase=rng.uniform(0,math.tau);ell=Vector((rng.uniform(.92,1.07),rng.uniform(.92,1.07),1))
 for j in range(n):
  a=phase+j*2.399963+rng.uniform(-.19,.19);rootf=.33+.027*j+rng.uniform(-.024,.024);root=o+rootf*h*up+stem_bend*rootf
  targetf=min(.89,.54+.025*j+rng.uniform(-.045,.045));fac=math.sqrt(max(.28,1-((targetf-.73)/.31)**2));reach=R*fac*rng.uniform(.69,.91)
  d=Vector((math.cos(a)*ell.x,math.sin(a)*ell.y,0));tip=confine(o+d*reach+up*(h*targetf)+stem_bend*.7,.15)
  mid=root+(tip-root)*.49+Vector((rng.uniform(-.24,.24),rng.uniform(-.24,.24),-h*.025))
  br=r*max(.11,.38-.017*j);wood(root,mid,br,br*.68,8);wood(mid,tip,br*.68,br*.34,7);count['primary_branches']+=1
  for k in range(4):
   aa=a+(k-1.5)*.35+rng.uniform(-.10,.10);sf=min(.95,targetf+rng.uniform(.035,.10));rr=R*math.sqrt(max(.12,1-((sf-.73)/.31)**2))*rng.uniform(.78,1.02)
   dd=Vector((math.cos(aa)*ell.x,math.sin(aa)*ell.y,0));ep=confine(o+dd*rr+up*(h*sf)+stem_bend*.60,.14)
   origin=mid+(tip-mid)*rng.uniform(.64,1.0);bend=origin+(ep-origin)*.55+up*rng.uniform(-.16,.18)
   brr=br*.25;wood(origin,bend,brr,brr*.62);wood(bend,ep,brr*.62,brr*.28);count['secondary_branches']+=1
   for m in range(3):
    aaa=aa+(m-1)*.72+rng.uniform(-.27,.27);ee=Vector((math.cos(aaa),math.sin(aaa),rng.uniform(-.20,.65)));ee.normalize();twig=confine(ep+ee*R*rng.uniform(.09,.18),.10);twig.z=min(twig.z,z+h-1.3);wood(ep,twig,brr*.27,.012,5);count['terminal_twigs']+=1
    for k2 in range(5):
     ca=aaa+k2*math.tau/5+rng.uniform(-.35,.35);direction=Vector((math.cos(ca),math.sin(ca),rng.uniform(-.55,.80)));card(twig,direction)
 # Central top source height anchor, naturally connected leader and leaf sprays.
 top_base=o+stem_bend*1.3+up*(h-1.65);wood(stem[-1],top_base,r*.07,.025,6)
 for i in range(7):
  a=phase+i*math.tau/7;tt=top_base+Vector((math.cos(a)*.5,math.sin(a)*.5,-.1));wood(top_base,tt,.023,.010,5);card(tt,Vector((math.cos(a),math.sin(a),.8)))
 # Final upward card exact source-height maximum within physical texture size.
 # The leaf alpha top is slightly inset, so visual silhouette < source bound.
 pts=[top_base+Vector((-1.1,0,0)),top_base+Vector((1.1,0,0)),top_base+Vector((1.1,0,1.65)),top_base+Vector((-1.1,0,1.65))]
 batches['plane_spray_cp31_0'].add(pts,[(0,1,2,3)]);count['cards']+=1
 for p in pts:record(p)
 assert count['cards']>400 and count['cards']<900
 assert abs(maxs[2]-(z+h))<.03
 assert max(abs(mins[0]-x),abs(maxs[0]-x),abs(mins[1]-y),abs(maxs[1]-y))<=limit+.001
 return {'osm_id':rec['osm_id'],'municipal_id':rec['municipal_id'],'ground_support_m':z,'source_height_m':h,'source_trunk_circumference_cm':rec['source_circumference_cm'],'modeled_radius_1.3m_m':r,'inferred_crown_radius_m':R,'modeled_horizontal_crown_limit_m':limit,'actual_generated_bounds_m':[mins,maxs],**count}
