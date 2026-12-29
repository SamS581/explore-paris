"""Reusable bounded context facade emitter: measured source eave height,
plausible cadastral floor count and generic structural-material appearance.
No actual building facade is copied or claimed surveyed."""
import math
from mathutils import Vector
def material_families(r):
 w=set(r['wall_material_declaration']);roof=set(r['roof_material_declaration'])
 if {'stone','brick'}<=w:wall='city_stone_brick'
 elif 'stone'in w:wall='city_stone'
 elif 'millstone'in w:wall='city_millstone'
 elif 'brick'in w:wall='city_brick'
 elif 'concrete'in w:wall='city_concrete'
 elif 'block'in w:wall='city_concrete'
 elif 'wood'in w:wall='city_wood'
 else:wall='wall'
 if {'slate','zinc_or_aluminum'}<=roof:rf='city_slate_zinc'
 elif 'zinc_or_aluminum'in roof:rf='roof'
 elif 'slate'in roof:rf='city_slate'
 elif 'tile'in roof:rf='city_tile'
 elif 'concrete'in roof:rf='city_roof_concrete'
 else:rf='roof'
 return wall,rf
def build_context(record,p,z,eave,detail_views,cam_positions,batches,poly,face_strip,inpoly,box,beam,audit):
 """Physically modeled generic bays only on visible-size facing walls."""
 wall,roof=material_families(record);audit['source_eave_buildings']+=1
 audit['wall_material_families'][wall]=audit['wall_material_families'].get(wall,0)+1
 audit['roof_material_families'][roof]=audit['roof_material_families'].get(roof,0)+1
 h=eave-z;poly(roof,p,[eave]*len(p))
 declared=record['floor_count_declared']
 if declared and 2.2<=h/declared<=5.3:nf=int(declared);audit['declared_floor_buildings']+=1
 else:nf=max(1,min(12,round(h/3.15)))
 # Face detail only where source-backed large visible projections warrant it.
 detailed=False
 for a0,b0 in zip(p,p[1:]+p[:1]):
  a,b=Vector(a0),Vector(b0);d=b-a;L=d.length
  if L<.01:continue
  d.normalize();normal=Vector((d.y,-d.x));mid=(a+b)/2
  if inpoly(tuple(mid+normal*.4),p):normal=-normal
  facing=any(normal.dot(Vector(cam_positions[n])-mid)>0 for n in detail_views if n in cam_positions)
  if not facing or L<3 or h<3:
   face_strip(wall,a,b,z,eave);continue
  detailed=True
  bayn=max(1,min(22,round(L/3.2)));bw=L/bayn
  floor_h=h/nf
  # Plain stone floor strips and structurally recessed generic glazed panels;
  # the source establishes floor count, not actual window number/shape.
  for k in range(nf):
   za=z+k*floor_h;zb=za+floor_h
   winlo=za+floor_h*.26;winhi=za+floor_h*.82
   face_strip(wall,a,b,za,winlo);face_strip(wall,a,b,winhi,zb)
   for j in range(bayn):
    x0=j*bw;left=a+d*(x0+bw*.23);right=a+d*(x0+bw*.77);p0=a+d*x0;p1=a+d*(x0+bw)
    face_strip(wall,p0,left,winlo,winhi);face_strip(wall,right,p1,winlo,winhi)
    Lp=left-normal*.14;Rp=right-normal*.14
    face_strip('palace_shadow',left,Lp,winlo,winhi);face_strip('palace_shadow',Rp,right,winlo,winhi);face_strip('window',Lp,Rp,winlo,winhi)
    # Plain material sill marks at actual approximate eave/floor rhythm only.
    audit['original_modeled_context_windows']+=1
   # Narrow exterior horizontal band, generic floor articulation.
   if k>0 and floor_h>2.4:beam('stone_light',(*(a+normal*.035),za+.04),(*(b+normal*.035),za+.04),.035,4)
  # Thin eave cornice bounded below actual eave, no roof-apex extension.
  beam(wall,(*(a+normal*.035),eave-.12),(*(b+normal*.035),eave-.12),.13,4)
 if detailed:audit['frustum_detail_buildings']+=1
