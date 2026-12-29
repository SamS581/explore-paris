"""Original visually inferred clipped evergreen at real mapped ornamental
locations. Official city/photo supports cone shape, but foliage not measured."""
import math,random
from mathutils import Vector
def draw_mapped_yew(record,batches,beam,audit):
 x,y=record['xy_m'];z=record['ground_rel_m'];h=record['height_osm_m'];r=record['crown_radius_m_inferred']
 rng=random.Random(int(record['source'].split('/')[-1]));center=Vector((x,y,z));segments=32
 profile=[(.06,.32),(.15,.51),(.26,.61),(.38,.61),(.55,.60),(.75,.50),(.95,.43),(1.15,.35),(1.35,.26),(1.55,.18),(1.75,.11),(1.92,.045),(2.0,.008)]
 # actual height2m from map. Generic radii normalized to inferred0.61m.
 def radius_at(f):
  f=max(.06,min(2.,f))
  for (a,b),(c,d)in zip(profile,profile[1:]):
   if a<=f<=c:return (b+(d-b)*(f-a)/(c-a))*r/.61
  return profile[-1][1]*r/.61
 vs=[]
 for f,base in profile:
  for j in range(segments):
   a=math.tau*j/segments;rr=base*r/.61*(1+.023*math.sin(a*5+f*2.4)+rng.uniform(-.017,.017));vs.append((x+math.cos(a)*rr,y+math.sin(a)*rr,z+f*h/2))
 faces=[(i*segments+j,i*segments+(j+1)%segments,(i+1)*segments+(j+1)%segments,(i+1)*segments+j)for i in range(len(profile)-1)for j in range(segments)]
 batches['leaf1'].add(vs,faces);beam('trunk',(x,y,z),(x,y,z+.45),.035,8,.025)
 # Small flattened leaves/sprays on outer cone rather than a smooth plastic
 # solid. Yew clipping visual analogue; no actual exact needle shape assumed.
 for k in range(300):
  f=rng.uniform(.14,1.94);a=rng.uniform(0,math.tau);rad=radius_at(f);u=Vector((math.cos(a),math.sin(a),0));v=Vector((-math.sin(a),math.cos(a),0));anchor=center+u*(rad+rng.uniform(-.012,.025))+Vector((0,0,f*h/2))
  for j in range(3):
   D=(u*.75+v*(j-1)*.42+Vector((0,0,rng.uniform(-.45,.4)))).normalized();q=anchor+D*rng.uniform(.035,.070);w=v*rng.uniform(.003,.006)
   batches['detail_leaf'+str(rng.randrange(4))].add([anchor-w,anchor+w,q+w*.25,q-w*.25],[(0,1,2,3)])
   audit['mapped_yew_modeled_needles']+=1
 audit['mapped_yew_count']+=1
