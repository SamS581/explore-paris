"""Public OSM-derived database; retain attribution + ODbL. Never write contributor account metadata."""
import xml.etree.ElementTree as ET, json, math, pathlib, hashlib, heapq, collections
from acquire_terrain import to_xy,LAT0,LON0,X0,X1,Y0,Y1
ROOT=pathlib.Path(__file__).resolve().parents[1]
B=(X0,Y0,X1,Y1)
def tags(e): return {a.get('k'):a.get('v')for a in e.findall('tag')}
def roundpts(p):return [[round(x,2),round(y,2)] for x,y in p]
def area(p):return .5*sum(x*q-y*z for (x,y),(z,q) in zip(p,p[1:]+p[:1])) if len(p)>2 else 0.
def inside(p):return B[0]<=p[0]<=B[2] and B[1]<=p[1]<=B[3]
def bboxhit(p):return p and min(x for x,y in p)<B[2] and max(x for x,y in p)>B[0] and min(y for x,y in p)<B[3] and max(y for x,y in p)>B[1]
def length(p):return sum(math.dist(a,b)for a,b in zip(p,p[1:]))
def clip(p):
    p=list(p); p=p[:-1] if p and p[0]==p[-1] else p
    for axis,v,ge in [(0,B[0],1),(0,B[2],-1),(1,B[1],1),(1,B[3],-1)]:
        new=[]
        if not p:return []
        for a,b in zip(p[-1:]+p[:-1],p):
            ai=ge*(a[axis]-v)>=0;bi=ge*(b[axis]-v)>=0
            if ai!=bi:
                t=(v-a[axis])/(b[axis]-a[axis]);new.append(tuple(a[j]+t*(b[j]-a[j]) for j in [0,1]))
            if bi:new.append(b)
        p=new
    return p

def main():
    raw=ROOT/'paris.osm'; R=ET.parse(raw).getroot()
    N={i.get('id'):to_xy(float(i.get('lon')),float(i.get('lat')))for i in R.findall('node')}; W={i.get('id'):i for i in R.findall('way')}; Rel={i.get('id'):i for i in R.findall('relation')}
    def ids(w):return [a.get('ref')for a in w.findall('nd')]
    def points(k):return [N[i]for i in ids(W[k])if i in N]
    def rings(k):
        # Closed member ways and endpoint stitching; omit holes rather than silently fill sources with missing inner rings.
        r=Rel[k];members=r.findall('member');outer=[ids(W[a.get('ref')]) for a in members if a.get('role')=='outer' and a.get('ref')in W]
        if any(a.get('role')=='outer' and a.get('ref')not in W for a in members):return []
        out=[]
        while outer:
            path=outer.pop(0)
            while path[0]!=path[-1]:
                found=False
                for i,s in enumerate(outer):
                    if path[-1]==s[0] or path[-1]==s[-1]:
                        if path[-1]==s[-1]:s=s[::-1]
                        path+=s[1:];outer.pop(i);found=True;break
                if not found:break
            if path[0]==path[-1] and all(i in N for i in path):out.append([N[i]for i in path])
        return out
    def height(t):
        try:
            h=float(t.get('height','').split()[0]);assert 1<=h<=100;return round(h,2),'OSM height'
        except Exception:pass
        try:
            h=3.05*float(t.get('building:levels','')); assert 1<=h<=100;return round(h,2),'OSM levels × 3.05 m (inferred)'
        except Exception:return 13.5,'provisional 13.5 m (not surveyed)'
    def feature(p,src,t,kind):
        p=clip(p)
        if len(p)<3 or abs(area(p))<1:return None
        obj={'source':src,'ring_m':roundpts(p),'name':t.get('name',''),'kind':kind}
        if kind=='building':obj['height_m'],obj['height_basis']=height(t)
        return obj
    buildings=[];surfaces=[];roads=[];trees=[];memberids=set()
    for k,r in Rel.items():
        t=tags(r)
        if t.get('type')!='multipolygon':continue
        if t.get('building') and k!='6826569':continue # conservative: only verified named palace multipolygon in pilot
        if k=='6826569':kind='building'
        elif t.get('leisure') in ('park','garden') and (not any(a.get('role')=='inner' for a in r.findall('member'))):kind='park'
        else:continue
        for j,p in enumerate(rings(k)):
            if bboxhit(p):
                f=feature(p,f'relation/{k}:{j}',t,kind)
                if f:(buildings if kind=='building' else surfaces).append(f)
        memberids.update(a.get('ref')for a in r.findall('member')if a.get('role')=='outer')
    # river outer bank ways cross the entire crop. Join far endpoints before clipping;
    # closure is outside the crop; river islands not present in this pilot window.
    river=points('123374200')+points('930786304')
    f=feature(river,'relation/2191006;outer ways/123374200,930786304',{'name':'La Seine'},'river')
    assert f and abs(area(f['ring_m']))>40000;surfaces.append(f)
    allowed={'footway','path','pedestrian','steps','living_street','residential','service','unclassified','cycleway','secondary','tertiary','primary'}
    graph=collections.defaultdict(list)
    for k,w in W.items():
        t=tags(w);ns=ids(w);p=points(k)
        if not bboxhit(p):continue
        if len(p)>=4 and p[0]==p[-1] and k not in memberids and not t.get('building:part') and k!='5013364':
            kind=None
            if t.get('building'):kind='building'
            elif t.get('natural')=='water' or t.get('water') in ('basin','pond'):kind='basin'
            elif t.get('leisure') in ('park','garden') or t.get('landuse') in ('grass','forest','meadow') or t.get('natural') in ('grassland','wood','scrub'):kind='park'
            elif t.get('highway')=='pedestrian' and t.get('area')=='yes':kind='paving'
            if kind:
                f=feature(p,'way/'+k,t,kind)
                if f:(buildings if kind=='building' else surfaces).append(f)
        hw=t.get('highway')
        if hw not in allowed or t.get('tunnel') in ('yes','building_passage') or t.get('location')=='underground' or str(t.get('layer','')).startswith('-') or t.get('area')=='yes':continue
        if len(p)<2:continue
        try: width=float(t['width'].split()[0]); basis='OSM width';assert .5<=width<=40
        except Exception:
            width={'footway':2.1,'path':1.8,'steps':3,'pedestrian':5,'cycleway':2.2,'service':4,'living_street':5,'residential':7,'unclassified':7,'secondary':12,'tertiary':9,'primary':12}[hw];basis='inferred default'
        if length(p)<.1:continue
        # For reference scene, retain all path segments meeting crop; renderer clips segment extents.
        pts=[[round(x,2),round(y,2)]for x,y in p];bridge=t.get('bridge')=='yes'
        roads.append({'source':'way/'+k,'name':t.get('name',''),'kind':hw,'path_m':pts,'width_m':width,'width_basis':basis,'bridge':bridge,'surface':t.get('surface','unspecified')})
        if t.get('foot') in ('no','private') or t.get('access') in ('no','private') or hw not in ('footway','path','pedestrian','steps','living_street','service','residential','unclassified'):continue
        for a,b in zip(ns,ns[1:]):
            if a not in N or b not in N or not inside(N[a]) or not inside(N[b]):continue
            d=math.dist(N[a],N[b]);cost=d*(1 if hw in ('path','footway','steps','pedestrian') else 2.25)
            if cost<=0:continue
            for m,n in ((a,b),(b,a)):graph[m].append((n,cost,k,bridge))
    for n in R.findall('node'):
        t=tags(n);p=N[n.get('id')]
        if t.get('natural')=='tree' and inside(p):
            try:h=float(t.get('height','').split()[0]);assert 1<h<45;known=True
            except Exception:h=10;known=False
            trees.append({'source':'node/'+n.get('id'),'xy_m':roundpts([p])[0],'height_m':h,'height_basis':'OSM height' if known else 'provisional 10m'})
    # Route path is auditable OSM path network, not a verified public access/traffic instruction.
    start=N['1697202142'];end=to_xy(2.2944,48.85892)
    starts=sorted(graph,key=lambda i:math.dist(N[i],start))[:20];ends=sorted(graph,key=lambda i:math.dist(N[i],end))[:20]
    D={};prev={};Q=[]
    for a in starts:
        d=math.dist(start,N[a])*3;D[a]=d;heapq.heappush(Q,(d,a))
    while Q:
        d,a=heapq.heappop(Q)
        if d!=D[a]:continue
        for b,w,k,bridge in graph[a]:
            if d+w<D.get(b,float('inf')):D[b]=d+w;prev[b]=(a,k,bridge);heapq.heappush(Q,(d+w,b))
    targets=[n for n in ends if n in D];assert targets
    dest=min(targets,key=lambda i:D[i]+3*math.dist(N[i],end));route=[dest];edges=[]
    while route[-1] in prev:
        a,k,b=prev[route[-1]];route.append(a);edges.append({'source':'way/'+k,'bridge':b})
    route=route[::-1];edges=edges[::-1];rp=[N[a]for a in route];assert any(x['bridge'] for x in edges),'Mapped path failed to cross bridge'
    tower=points('5013364');f=feature(tower,'way/5013364',tags(W['5013364']),'landmark_footprint');assert f
    data={'license':'ODbL 1.0','attribution':'© OpenStreetMap contributors','source':'https://www.openstreetmap.org/copyright','source_bbox':[2.2820,48.8537,2.3010,48.8655],'source_sha256':hashlib.sha256(raw.read_bytes()).hexdigest(),'capture_date':'2026-12-29','origin_lonlat':[LON0,LAT0],'bounds_m':B,'buildings':buildings,'surfaces':surfaces,'roads':roads,'trees':trees,'tower_footprint':f,'route':{'points_m':roundpts(rp),'edges':edges,'length_m':round(length(rp),2),'start_offset_m':round(math.dist(start,rp[0]),2),'end_offset_m':round(math.dist(end,rp[-1]),2),'note':'Graph path on mapped pedestrian/allowed mixed routes, not an independent access or real-world navigation validation.'}}
    p=ROOT/'data/osm_extract_odbl.json';p.write_text(json.dumps(data,ensure_ascii=False,separators=(',',':'))+'\n');print('buildings',len(buildings),'surfaces',len(surfaces),'roads',len(roads),'trees',len(trees),'route',data['route']['length_m'],'m,',sum(x['bridge']for x in edges),'bridge edges');print('route offsets',data['route']['start_offset_m'],data['route']['end_offset_m']);print('database',p.stat().st_size,'bytes');print('tower footprint area',round(abs(area(f['ring_m']))));print('height bases',collections.Counter(x['height_basis']for x in buildings)); print('surface kinds',collections.Counter(x['kind']for x in surfaces))
if __name__=='__main__':main()
