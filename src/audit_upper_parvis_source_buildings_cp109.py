"""CP109 source-only conservative building eave-volume vs actual CP108 rays.
No new geometry/native/download. BD TOPO roof-edge polygons are not certified
ground footprints. Test only source conservative inner volume beneath lowest
valid source eave, accounting source plan/elevation precision."""
import pathlib,json,gzip,hashlib,collections
import numpy as np
from acquire_terrain import to_xy
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def blob(p):
 q=p.read_bytes();return hashlib.sha1(b'blob '+str(len(q)).encode()+b'\0'+q).hexdigest()
p=D/'bdtopo_cp5_open.json.gz';ctx=D/'context_building_sources_cp14.json.gz'
assert blob(p)=='047c6e9fd885953ec2c2ae60ff55af262fd95fdd' and blob(ctx)=='d7468ec9bf9d3cfd99fab84fc6a596c15560c7c7'
src=json.load(gzip.open(p,'rt'));context=json.load(gzip.open(ctx,'rt'));assert src['valid_roof_z_features']==1342 and len(context['records'])==326
p0=F/'upper_parvis_natural_vista_identity_cp108.json.gz';assert sha(p0)=='5151786b895b203b5826318aa39d620ac4a4e0862f64e07a100022a9f43fafb7'
J=json.load(gzip.open(p0,'rt'));rows=[r for r in J['rows']if r['actual'] is None or r['actual']['object'].startswith('city_')]
assert sum(r['actual']is None for r in rows)==1039
O=np.array([r['origin_m']for r in rows]);V=np.array([r['direction']for r in rows])
dist=np.array([np.linalg.norm(np.array(r['actual']['xyz_m'])-r['origin_m'])if r['actual'] else 3000 for r in rows])
def inside_dist(X,rings):
 inside=np.zeros(len(X),bool);d=np.full(len(X),np.inf)
 for ring in rings:
  b=np.zeros(len(X),bool)
  for a,z in zip(ring,np.roll(ring,-1,axis=0)):
   e=z-a;den=e@e
   if den<1e-12:continue
   if e[1]!=0:b^=((a[1]>X[:,1])!=(z[1]>X[:,1]))&(X[:,0]<a[0]+(X[:,1]-a[1])*e[0]/e[1])
   t=np.clip((X-a)@e/den,0,1);d=np.minimum(d,np.linalg.norm(X-a-t[:,None]*e,axis=1))
  inside^=b
 return inside,d
def cross(a,b):return a[...,0]*b[...,1]-a[...,1]*b[...,0]
def num(v):
 try:return float(v)
 except (ValueError,TypeError):return np.nan
hits=[None]*len(rows);used=0;rejected=collections.Counter();registry={}
near=np.array(J['cameras'][0]['position_m'][:2])
for f in src['features']:
 pr=f['properties'];id=pr['cleabs'];base=num(pr.get('altitude_minimale_sol'))-33.88;ap=num(pr.get('precision_altimetrique'));pp=num(pr.get('precision_planimetrique'))
 if not (np.isfinite(base)and -10<base<100 and np.isfinite(ap)and 0<ap<=2.5 and np.isfinite(pp)and 0<pp<=3.):rejected['uncertain base/precision']+=1;continue
 if pr.get('construction_legere'):rejected['light construction']+=1;continue
 ty=f['geometry']['type'];cs=f['geometry']['coordinates'];polys=cs if ty=='MultiPolygon' else [cs]if ty=='Polygon'else []
 for pi,rings0 in enumerate(polys):
  z=[num(q[2])for ring in rings0 for q in ring if len(q)>2]
  if not z or any(not np.isfinite(a)or a<-100 or a>250 for a in z):rejected['invalid source eave']+=1;continue
  top=min(z)-33.88-ap;bottom=base+ap
  if top-bottom<1:rejected['no conservative volume']+=1;continue
  rings=[np.array([to_xy(*q[:2])for q in ring])for ring in rings0]
  if not rings or len(rings[0])<3:continue
  b=rings[0];lo=b.min(0);hi=b.max(0);center=(lo+hi)/2;rad=np.linalg.norm(hi-lo)/2
  # Conservative source relevance: only source blocks <=220m from actual
  # eye; distant source tiles have unrelated broad skyline/geographic limits.
  if np.linalg.norm(center-near)-rad>220:continue
  used+=1
  # Ray must meet source volume not merely touch uncertain edge. First
  # segment intersection, then sample inward along path until inside
  # and > source plan precision away from every eave edge.
  ov=O[:,:2];d=V[:,:2];rel=center-ov
  horiz=(d*d).sum(1);tp=(rel*d).sum(1)/horiz
  perp=np.linalg.norm(rel-tp[:,None]*d,axis=1)
  cand=np.flatnonzero((tp>0)&(perp<=rad)&(tp-rad<dist-2))
  if not len(cand):continue
  for k in cand:
   lo_t=max(0.,tp[k]-rad/np.sqrt(horiz[k]));hi_t=min(dist[k]-2,tp[k]+rad/np.sqrt(horiz[k]))
   if hi_t-lo_t<2:continue
   # 0.5m deterministic sample along actual ray; no invisible sky fill.
   ts=np.arange(lo_t,hi_t+.001,.5)
   zz=O[k,2]+ts*V[k,2];ok=(zz>=bottom)&(zz<=top)
   if not ok.any():continue
   ts=ts[ok];xyz=O[k]+ts[:,None]*V[k]
   inside,dd=inside_dist(xyz[:,:2],rings);valid=inside&(dd>=pp)
   if not valid.any():continue
   j=np.flatnonzero(valid)[0];t=float(ts[j])
   if hits[k] is None or t<hits[k]['depth_m']:
    hits[k]={'source_building_id':id,'source_part':pi,'conservative_inner_hit_m':xyz[j].tolist(),'depth_m':t,'source_plan_inner_distance_m':float(dd[j]),'source_eave_lower_rel_m':float(top),'source_base_upper_rel_m':float(bottom),'source_plan_precision_m':pp,'source_alt_precision_m':ap}
  registry[id]={'source_id':id,'source_native_feature_id':f.get('id'),'source_object_nature':pr.get('nature'),'already_matched_CP14_osm_ids':[a['osm_id']for a in context['records']if a['source_ign_building']==id]}
# Significant candidate requires source-supported *actual miss* in both
# natural viewpoints, not just overlapping source building behind current.
res=collections.defaultdict(lambda:collections.Counter())
for r,h in zip(rows,hits):
 if h:res[h['source_building_id']][(r['camera'],'miss'if r['actual'] is None else'earlier context')]+=1
qualified=[]
for id,c in res.items():
 if min(c[('fixed','miss')],c[('translated','miss')])>=20:qualified.append(id)
out={'source_CP108_sha256':sha(p0),'source_BDTOPO_git_blob':blob(p),'source_CP14_git_blob':blob(ctx),'conservative_context_distance_m':220,'source_valid_tested_parts':used,'source_rejections':dict(rejected),'tested_actual_miss':1039,'tested_actual_city_hits':len(rows)-1039,'source_conservative_hits':sum(h is not None for h in hits),'source_building_hit_counts':[{'source_building_id':id,'counts':[{'key':list(k),'count':v}for k,v in sorted(c.items())],**registry[id]}for id,c in res.items()],'predeclared_broad_actual_miss_relevant_ids':qualified,'source_relevance_gate':bool(qualified),'rows':[{'camera':r['camera'],'pixel_xy':r['pixel_xy'],'actual':r['actual'],'source_candidate':h}for r,h in zip(rows,hits)],'limits':'BD TOPO eave outline/lowest eave and ground/precision declared; inner-volume ray test is conservative source geometry hypothesis, not confirmed building absence or exact facade. A qualified hit needs actual native source identity and source locality/visibility proof before any geometry. No scene edits.'}
with gzip.open(F/'upper_parvis_source_building_presence_cp109.json.gz','wt')as g:json.dump(out,g,separators=(',',':'))
print(json.dumps({k:v for k,v in out.items()if k!='rows'},indent=2))
