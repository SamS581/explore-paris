"""Pure source-geometry helpers for CP0002; no Blender or rendering dependency."""
import json,math,pathlib,statistics
ROOT=pathlib.Path(__file__).resolve().parents[1]
DATA=json.load(open(ROOT/'data/terrace_osm_odbl.json'));IGN=json.load(open(ROOT/'data/terrain_terrace_ign_open.json'));M=IGN['measurements'];DATUM=json.load(open(ROOT/'data/terrain_ign_open.json'))['anchors']['tower']['elevation_m'];AX=DATA['axis'];A=AX['origin_xy_m'];U=AX['toward_tower_unit_xy'];V=AX['cross_unit_xy']
def xy(s,t):return (A[0]+s*U[0]+t*V[0],A[1]+s*U[1]+t*V[1])
def station(p):
 dx=p[0]-A[0];dy=p[1]-A[1];return dx*U[0]+dy*U[1],dx*V[0]+dy*V[1]
def inpoly(p,ring):
 x,y=p;ans=False
 for a,b in zip(ring,ring[1:]+ring[:1]):
  if (a[1]>y)!=(b[1]>y) and x<(b[0]-a[0])*(y-a[1])/(b[1]-a[1])+a[0]:ans=not ans
 return ans

def clip_station(ring,lo,hi):
 p=list(ring)
 for v,sign in ((lo,1),(hi,-1)):
  new=[]
  if not p:return p
  for a,b in zip(p[-1:]+p[:-1],p):
   sa=station(a)[0];sb=station(b)[0];ai=sign*(sa-v)>=0;bi=sign*(sb-v)>=0
   if ai!=bi:
    t=(v-sa)/(sb-sa);new.append((a[0]+t*(b[0]-a[0]),a[1]+t*(b[1]-a[1])))
   if bi:new.append(b)
  p=new
 return p

def intersect_station(p,a,b):
 dx=b[0]-a[0];dy=b[1]-a[1];L=math.hypot(dx,dy)
 if L<.001:return None
 t=((p[0]-a[0])*dx+(p[1]-a[1])*dy)/(L*L);lateral=((p[0]-a[0])*(-dy)+(p[1]-a[1])*dx)/L
 return t,lateral,L

def stair_fits():
 good=[];rejected=[]
 for st in DATA['stairs']:
  a,b=st['points_m'][0],st['points_m'][-1];L=math.dist(a,b);zs=M['stairs:'+st['source']]['elevation_m'];za,zb=zs[0]-DATUM,zs[1]-DATUM;delta=zb-za
  count=st['step_count'];basis='mapped OSM step count' if count else 'inferred from bare-earth rise / 0.14m nominal';count=count or max(1,round(abs(delta)/.14));riser=abs(delta)/count;tread=L/count
  rec={'source':st['source'],'start_xy_m':a,'end_xy_m':b,'source_step_count':st['step_count'],'modeled_step_count':count,'count_basis':basis,'ground_start_m':za,'ground_end_m':zb,'source_midpoint_rel_m':zs[2]-DATUM,'riser_m':riser,'tread_depth_m':tread,'width_m':st['width_m'],'width_basis':st['width_basis'],'handrail':st['handrail'],'incline_tag':st['incline'],'tag_elevation_sign_agree':st['incline'] not in ('up','down') or (delta>0)==(st['incline']=='up')}
  # DTM endpoint measurements may be wrong for low stairs and decks. Do not
  # fabricate a height when the source implies an impossible riser/tread.
  if not (.04<=riser<=.25 and .16<=tread<=1.20 and abs(delta)>.20):rec['reason']='bare-earth endpoint rise / count or planar length incompatible with bounded visual riser/tread';rejected.append(rec)
  else:good.append(rec)
 return good,rejected
STAIRS,REJECTED=stair_fits()
def tread_at(s,index):
 a=s['start_xy_m'];b=s['end_xy_m'];n=s['modeled_step_count'];t0=index/n;t1=(index+1)/n;z0=s['ground_start_m'];z1=s['ground_end_m'];top=z0+(index+1)*(z1-z0)/n
 return ((a[0]+t0*(b[0]-a[0]),a[1]+t0*(b[1]-a[1])),(a[0]+t1*(b[0]-a[0]),a[1]+t1*(b[1]-a[1])),top)
def stair_surface(p,margin=0):
 best=None
 for s in STAIRS:
  a,b=s['start_xy_m'],s['end_xy_m'];m=s['width_m']/2+margin
  if not (min(a[0],b[0])-m<=p[0]<=max(a[0],b[0])+m and min(a[1],b[1])-m<=p[1]<=max(a[1],b[1])+m):continue
  out=intersect_station(p,s['start_xy_m'],s['end_xy_m']);
  if not out:continue
  t,lat,L=out
  if -.001<=t<=1.001 and abs(lat)<=s['width_m']/2+margin:
   i=min(s['modeled_step_count']-1,max(0,int(t*s['modeled_step_count'])));z=tread_at(s,i)[2]
   if best is None or z>best:best=z
 return best

# Main mapped basin contains curved ends and several higher connected wings.
# Source central samples from s~100 to 180 are strikingly flat at 37.3m.
main=next(b for b in DATA['basins'] if b['name']=='Fontaine de Varsovie');m=M['main_basin_centerline'];pairs=[(station(p)[0],z)for p,z in zip(m['xy_m'],m['elevation_m'])];main_level=statistics.median([z for s,z in pairs if 100<=s<=180])-DATUM
BASIN_PLANES=[]
for lo,hi in [(60,80),(80,88),(88,200)]:
 ring=clip_station(main['points_m'],lo,hi)
 if len(ring)<3:continue
 vals=[z for s,z in pairs if lo<=s<=hi];level=main_level if lo==88 else statistics.median(vals)-DATUM if vals else main_level+.65
 BASIN_PLANES.append({'source':main['source'],'ring_m':ring,'level_rel_m':level,'basis':'flat central bare-earth sample median plus inferred head-basin level separation','station_interval_m':[lo,hi]})
# The source contains independent shallow basins at the head and curved base;
# their surface levels are inferred from sampled terrain later, not claimed surveyed.
for b in DATA['basins']:
 if b['source']!=main['source']:BASIN_PLANES.append({'source':b['source'],'ring_m':b['points_m'],'level_rel_m':None,'basis':'mapped outline, level inferred from nearby bare-earth sample'})

def ground_detail(p,base):
 # Blend local measured samples across a 2-cell edge; independent near-terrace
 # camera anchor grid is applied by caller last, preserving direct camera support.
 x,y=p;d=IGN['step_m'];nx,ny=IGN['nx'],IGN['ny'];xx=(x-IGN['x0'])/d;yy=(y-IGN['y0'])/d
 if not(0<=xx<=nx-1 and 0<=yy<=ny-1):return base
 i,j=min(nx-2,int(xx)),min(ny-2,int(yy));a,b=xx-i,yy-j;z=IGN['z_m'];v=((1-a)*(1-b)*z[j*nx+i]+a*(1-b)*z[j*nx+i+1]+(1-a)*b*z[(j+1)*nx+i]+a*b*z[(j+1)*nx+i+1])-DATUM
 mix=min(1,min(xx,yy,nx-1-xx,ny-1-yy)/2);return base*(1-mix)+v*mix

def wall_segments():
 result=[]
 for w in DATA['walls']:
  m=M.get('walls:'+w['source']);
  if not m:continue
  # Segment samples are center, +normal, -normal at <=10m intervals.
  p=m['xy_m'];e=m['elevation_m'];samples=[(p[j],e[j:j+3])for j in range(0,len(p),3)]
  for a,b in zip(w['points_m'],w['points_m'][1:]):
   L=math.dist(a,b)
   if L<.15:continue
   n=max(1,math.ceil(L/10))
   for i in range(n):
    t0=i/n;t1=(i+1)/n;p0=(a[0]+(b[0]-a[0])*t0,a[1]+(b[1]-a[1])*t0);p1=(a[0]+(b[0]-a[0])*t1,a[1]+(b[1]-a[1])*t1);c=((p0[0]+p1[0])/2,(p0[1]+p1[1])/2);q,zs=min(samples,key=lambda q:math.dist(c,q[0]));lo=min(zs)-DATUM-.18;hi=max(zs)-DATUM;cap=.42 if w['kind']=='retaining_wall' else .75
    try:h=float(w['height_tag'].split()[0]);assert .15<=h<=6;cap=h
    except Exception:pass
    result.append({'source':w['source'],'kind':w['kind'],'segment_m':[p0,p1],'bottom_m':lo,'top_m':max(lo+.3,hi+cap),'cap_basis':'visual inference above max measured local bare-earth sides','side_elevation_difference_m':max(zs)-min(zs)})
 return result
WALL_SEGMENTS=wall_segments()
if __name__=='__main__':
 selected={e['source']for e in DATA['connector']['edges']if e['kind']=='steps'};fits={s['source']:s for s in STAIRS};assert selected<=set(fits),selected-set(fits)
 print('stairs accepted',len(STAIRS),'rejected',len(REJECTED),'known count accepted',sum(s['source_step_count'] is not None for s in STAIRS),'modeled treads',sum(s['modeled_step_count']for s in STAIRS),'connector stairs',[(k,fits[k]['modeled_step_count'],round(fits[k]['riser_m'],4),round(fits[k]['tread_depth_m'],4),fits[k]['tag_elevation_sign_agree']) for k in sorted(selected)],'walls',len(WALL_SEGMENTS),'basin planes',len(BASIN_PLANES),'main level abs',main_level+DATUM)
