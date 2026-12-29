"""CP0002: ODbL-derived local stair/wall/terrace features and area-aware route connector."""
import xml.etree.ElementTree as E,math,json,collections,heapq,pathlib
from acquire_terrain import ROOT,to_xy
R=E.parse(ROOT/'paris.osm').getroot();N={n.get('id'):to_xy(float(n.get('lon')),float(n.get('lat')))for n in R.findall('node')};W={w.get('id'):w for w in R.findall('way')}
G=json.load(open(ROOT/'data/osm_extract_odbl.json'));A=(-423.273,415.303);U=(.7139,-.70025);norm=math.hypot(*U);U=(U[0]/norm,U[1]/norm);V=(-U[1],U[0])
def station(p):return ((p[0]-A[0])*U[0]+(p[1]-A[1])*U[1],(p[0]-A[0])*V[0]+(p[1]-A[1])*V[1])
def xy(s,t):return (A[0]+s*U[0]+t*V[0],A[1]+s*U[1]+t*V[1])
def tags(w):return {i.get('k'):i.get('v')for i in w.findall('tag')}
def ids(w):return [i.get('ref')for i in w.findall('nd')if i.get('ref')in N]
def coords(w):return [N[n]for n in ids(w)]
def roundpts(p):return [[round(x,2),round(y,2)]for x,y in p]
def length(p):return sum(math.dist(a,b)for a,b in zip(p,p[1:]))
def within(p):
 s,t=station(p);return -105<=s<=315 and -105<=t<=105

def segdist(p,a,b):
 dx=b[0]-a[0];dy=b[1]-a[1];L=dx*dx+dy*dy;f=0 if L<1e-10 else max(0,min(1,((p[0]-a[0])*dx+(p[1]-a[1])*dy)/L));return math.hypot(p[0]-a[0]-f*dx,p[1]-a[1]-f*dy)
def inside(p,ring,margin=.08):
 if min(segdist(p,a,b)for a,b in zip(ring,ring[1:]+ring[:1]))<=margin:return True
 x,y=p;ans=False
 for a,b in zip(ring,ring[1:]+ring[:1]):
  if (a[1]>y)!=(b[1]>y) and x<(b[0]-a[0])*(y-a[1])/(b[1]-a[1])+a[0]:ans=not ans
 return ans
stairs=[];walls=[];areas=[];basins=[];graph=collections.defaultdict(list);ped={'footway','path','pedestrian','steps','living_street','residential','service','unclassified'}
for k,w in W.items():
 t=tags(w);p=coords(w);ns=ids(w)
 if len(p)<2 or not any(within(q)for q in p):continue
 hw=t.get('highway');closed=p[0]==p[-1]
 if hw=='steps' and not closed and all(within(q)for q in p):
  try:count=int(t['step_count']);assert count>0
  except Exception:count=None
  try:width=float(t['width'].split()[0]);assert .7<=width<=30;wb='OSM width'
  except Exception:
   # monumental two broad side flights seen in plan; width inferred from 2026 aerial context, not independent width survey
   width=9 if k in ('79749361','79749380') else 4.8 if length(p)>10 else 2.4;wb='visual-width estimate, not surveyed'
  stairs.append({'source':'way/'+k,'points_m':roundpts(p),'step_count':count,'incline':t.get('incline'),'width_m':width,'width_basis':wb,'handrail':t.get('handrail'),'surface':t.get('surface','unspecified')})
 if t.get('barrier') in ('wall','retaining_wall') and all(within(q)for q in p) and length(p)>.45:
  walls.append({'source':'way/'+k,'kind':t['barrier'],'points_m':roundpts(p),'height_tag':t.get('height'),'material':t.get('material','unspecified')})
 if hw=='pedestrian' and t.get('area')=='yes' and closed and all(within(q)for q in p):
  areas.append({'source':'way/'+k,'name':t.get('name',''),'points_m':roundpts(p[:-1]),'surface':t.get('surface','unspecified')})
 if t.get('natural')=='water' and closed and all(within(q)for q in p):basins.append({'source':'way/'+k,'name':t.get('name',''),'points_m':roundpts(p[:-1])})
 if hw not in ped or t.get('area')=='yes' or t.get('tunnel') in ('yes','building_passage') or t.get('location')=='underground' or str(t.get('layer','')).startswith('-') or t.get('foot') in ('no','private') or t.get('access') in ('no','private'):continue
 for a,b in zip(ns,ns[1:]):
  if not(within(N[a]) and within(N[b])):continue
  d=math.dist(N[a],N[b]);cost=d*(1 if hw in ('path','footway','steps','pedestrian') else 2.25)
  if d<=0:continue
  for m,n in ((a,b),(b,a)):graph[m].append((n,cost,'way/'+k,hw))
# Area visibility: real mapped plaza polygons connect nodes only through their own interior.
N['_virtual_trocadero']=A;graph['_virtual_trocadero']=[]
visibility_added=0
for area in areas:
 ring=area['points_m'];cx=[i for i in graph if inside(N[i],ring)]
 if len(cx)>120:continue # bounded planar connection set
 for j,a in enumerate(cx):
  for b in cx[j+1:]:
   pa,pb=N[a],N[b];d=math.dist(pa,pb)
   if d<.025 or d>80:continue
   n=max(1,math.ceil(d/.55));ok=all(inside((pa[0]+(pb[0]-pa[0])*k/n,pa[1]+(pb[1]-pa[1])*k/n),ring)for k in range(n+1))
   if not ok:continue
   for m,n0 in ((a,b),(b,a)):graph[m].append((n0,d,area['source'],'pedestrian_area_visible_segment'))
   visibility_added+=1
# Join CP1 route at one of its first 7 nodes; shortest route score includes the
# remaining CP1 route distance (not an arbitrary direct connection through walls).
S='_virtual_trocadero';D={S:0};prev={};Q=[(0,S)]
while Q:
 d,a=heapq.heappop(Q)
 if d!=D[a]:continue
 for b,w,k,hw in graph[a]:
  if d+w<D.get(b,float('inf')):D[b]=d+w;prev[b]=(a,k,hw);heapq.heappush(Q,(d+w,b))
rp=G['route']['points_m'];candidates=[]
for j,p in enumerate(rp[:7]):
 nn=min(graph,key=lambda n:math.dist(N[n],p));dist=math.dist(N[nn],p)
 if dist<.04 and nn in D:candidates.append((D[nn]+length(rp[j:]),nn,j))
if not candidates:raise RuntimeError('area-aware connector disconnected; do not claim route')
_,dest,j=min(candidates);nodes=[dest];edges=[]
while nodes[-1] in prev:
 a,k,hw=prev[nodes[-1]];nodes.append(a);edges.append({'source':k,'kind':hw})
nodes.reverse();edges.reverse();p=[N[i]for i in nodes]
assert nodes[0]==S and any(e['kind']=='steps' for e in edges),'terrace descent must follow mapped steps'
# Existing route is joined exactly; rounded coordinates differ by <4cm only.
connector={'points_m':roundpts(p),'edges':edges,'length_m':round(length(p),2),'join_cp1_route_index':j,'join_offset_m':round(math.dist(p[-1],rp[j]),4),'combined_length_m':round(length(p)+length(rp[j:]),2),'visibility_edges_considered':visibility_added,'note':'Selected planar path follows mapped walkable polygon centerlines/steps to exact CP1 route junction. Collision and grade validity require separate scene audit. No real-world pedestrian access advice.'}
print('connector',json.dumps(connector,indent=2));print('stairs',len(stairs),'tagged counts',sum(s['step_count']is not None for s in stairs),'walls',len(walls),'areas',len(areas),'basins',len(basins))
out={'license':'ODbL 1.0','attribution':'© OpenStreetMap contributors','raw_source_sha256':G['source_sha256'],'source_date':'2026-12-29','axis':{'origin_xy_m':A,'toward_tower_unit_xy':U,'cross_unit_xy':V},'stairs':stairs,'walls':walls,'paving_areas':areas,'basins':basins,'connector':connector}
(ROOT/'data/terrace_osm_odbl.json').write_text(json.dumps(out,ensure_ascii=False,separators=(',',':'))+'\n')
