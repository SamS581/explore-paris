"""CP99 original representative measured-envelope tree geometry; light only.
Existing packed CP88 generic and CP80 Aesculus leaf sprays, exact source anchors.
Leaf card orientation, branching and botanical appearance are modeled inference,
not individual-tree survey geometry. Never refit held samples.
"""
import pathlib,gzip,json,hashlib,numpy as np,math
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
p=F/'visible_palace_crown_native_preflight_cp99.json.gz';assert sha(p)=='1ac5a07f5efdff11d10c8f3cd5e2e5d36e1aa0c76b7141a5da7b067aa01d0467'
J=json.load(gzip.open(p));assert J['source_native_contact_gate'] and J['actual_combined_target_hits']==1040
assert {r['osm_id']for r in J['actual_selected']}=={'node/3098031345','node/3098031333'}
def unit(x):
 n=np.linalg.norm(x);assert n>1e-9;return x/n
def nearest(a,b):
 return np.concatenate([np.sqrt(np.min(np.sum((a[i:i+128,None,:]-b[None,:,:])**2,axis=2),axis=1))for i in range(0,len(a),128)])
models=[]
for q in J['actual_selected']:
 source=q['source_qualified'];train=np.array(source['source_train_canopy_xyz_m']);held=np.array(source['source_held_canopy_xyz_m']);lo,hi=np.array(source['source_train_envelope_xyz_min_max_m'])
 generic=q['mutual_municipal_source'] is None
 assert generic==(q['osm_id']=='node/3098031345')
 species='generic broadleaf' if generic else 'Aesculus hippocastanum representative'
 rad=q['old_trunk_radius_m'] if generic else q['mutual_municipal_source']['circumference_cm']/100/(2*math.pi)
 x,y=q['osm_xy_m'];z=q['actual_ground_support_z_m'];base=np.array([x,y,z]);height=source['source_train_height_q98_m']
 rng=np.random.default_rng(int(q['osm_id'].split('/')[-1]))
 # Each measured training return is an anchor for 3 physically sized twig cards.
 # Fixed capped placement retries; holdout samples never used for construction.
 cards=[];anchorids=[];centers=[];vari=[]
 for i,p0 in enumerate(train):
  for k in range(3):
   for attempt in range(12):
    d=unit(rng.normal(size=3));c=p0+d*rng.uniform(0,.18)
    s=rng.uniform(.55,.76)if generic else rng.uniform(.68,.88)
    n=unit(rng.normal(size=3)+np.array([0,0,.45]));u=unit(np.cross(n,unit(rng.normal(size=3))));v=unit(np.cross(n,u));u*=s/2;v*=s*.78/2
    vs=np.array([c-u-v,c+u-v,c+u+v,c-u+v])
    if np.all(vs>=lo)and np.all(vs<=hi):
     cards.append(vs.tolist());anchorids.append(i);centers.append(c);vari.append(int(rng.integers(0,4)));break
 cs=np.array(centers);cur=np.array(cards)
 assert len(cards)>=2*len(train) and len(cards)<=3*len(train) and np.all(cur>=lo) and np.all(cur<=hi)
 assert max(np.linalg.norm(cs-train[anchorids],axis=1))<=.180001
 hd=nearest(held,cs);p90=float(np.quantile(hd,.9));support=float(np.mean(hd<=1.5));assert p90<=1. and support>=.95,(q['osm_id'],p90,support)
 # Connected representative branching: k-means centroids initialized from
 # angular/height strata, no literal interpretation of airborne canopy returns.
 # Curved trunk with broad early forks, tapered connected secondary limbs.
 rel=train-base;az=np.arctan2(rel[:,1],rel[:,0]);h=rel[:,2];K=[];members=[]
 for sector in range(10):
  a0=-math.pi+sector*math.tau/10;a1=a0+math.tau/10
  mask=(az>=a0)&(az<a1)
  for low,high in ((0,.55),(.55,.80),(.8,2)):
   m=mask&(h>=height*low)&(h<height*high)
   if sum(m)>=8:K.append(train[m].mean(0));members.append(train[m])
 assert len(K)>=8
 # Source-based top height relative to actual footing, no source/registry date reconciliation.
 top=min(float(hi[2]-.5),float(base[2]+height*.92));shift=np.mean(train[:,:2],axis=0)-base[:2];shift=np.clip(shift,-1.2,1.2)
 stem=[base+np.array([0,0,-.05])]
 for f in (.15,.33,.50,.68,.83,1):stem.append(np.array([base[0]+shift[0]*f*.75,base[1]+shift[1]*f*.75,base[2]+(top-base[2])*f]))
 segments=[]
 def add(a,b,ra,rb):
  if np.linalg.norm(b-a)>.05:segments.append({'a':a.tolist(),'b':b.tolist(),'radius_a':float(ra),'radius_b':float(rb)})
 stem_r=[rad,rad*.87,rad*.69,rad*.49,rad*.31,rad*.16,max(.025,rad*.05)]
 for a,b,ra,rb in zip(stem[:-1],stem[1:],stem_r[:-1],stem_r[1:]):add(a,b,ra,rb)
 for j,(c,pts) in enumerate(zip(K,members)):
  # A lower stem point always connects each primary limb; branches bend toward
  # occupied canopy centers, then split toward deterministic local sample leaves.
  k=min(4,max(1,int(np.searchsorted([v[2]for v in stem],c[2]-height*.23)-1)))
  a=stem[k];r0=max(.035,stem_r[k]*.44);mid=a+(c-a)*np.array([.48,.48,.62]);mid[2]+=min(.35,max(0.,(c[2]-mid[2])*.15))
  add(a,mid,r0,r0*.53);add(mid,c,r0*.53,r0*.20)
  # Subordinate branch forks traced toward representative distinct occupied samples.
  d=np.linalg.norm(pts-c,axis=1);idx=np.argsort(d)[::-1];choices=[]
  for k0 in idx:
   ep=pts[k0]
   if len(choices)>=5:break
   if not choices or min(np.linalg.norm(ep-v)for v in choices)>.55:choices.append(ep)
  for ep in choices:
   a0=mid+(c-mid)*.60;a1=a0+(ep-a0)*.56;a1[2]+=.10
   add(a0,a1,max(.012,r0*.22),max(.008,r0*.10));add(a1,ep,max(.008,r0*.10),.006)
 # Branch network may occupy interior below measured airborne canopy, explicitly
 # modeled, but must not extend beyond source top/XY extents or route proximity.
 bpoints=np.array([s[k]for s in segments for k in ('a','b')])
 assert bpoints[:,2].min()>=z-.05001 and bpoints[:,2].max()<=hi[2]+.001
 assert np.all(bpoints[:,:2]>=lo[:2]-.05)and np.all(bpoints[:,:2]<=hi[:2]+.05)
 model={'osm_id':q['osm_id'],'species_appearance_basis':species,'actual_ground_m':base.tolist(),'selected_source_ground_z_m':source['ground_plane_z0_xy_slopes'][0],'source_height_q98_m':height,'actual_municipal_source':q['mutual_municipal_source'],'inferred_trunk_radius_m':rad,'source_envelope_min_max_xyz_m':[lo.tolist(),hi.tolist()],'card_vertices_m':cards,'card_variant':vari,'card_anchor_train_ids':anchorids,'branch_segments':segments,'source_held_nearest_card_center_p90_m':p90,'source_held_within1p5m_fraction':support,'source_held_points_count':len(held),'source_train_points_count':len(train),'source_card_count':len(cards),'max_card_center_to_source_anchor_m':float(max(np.linalg.norm(cs-train[anchorids],axis=1)))}
 models.append(model)
out={'source_native_preflight_sha256':sha(p),'models':models,'limits':'Source-trained foliage occupancy envelope; physical twig card sizes and inferred branch hierarchy. Existing packed original CP88 generic or CP80 Aesculus materials only. Source municipal match only 1333, height18m registry vs 21m airborne canopy at differing epochs; no exact botanical reconstruction. Held proximity measures anchor support, not source surface error or photometric accuracy. Native actual geometry/contact/context/translated view still required.'}
with gzip.open(D/'visible_palace_crown_geometry_cp99.json.gz','wt')as f:json.dump(out,f,separators=(',',':'))
print('PASS CP99 original source envelope model',[(m['osm_id'],m['source_card_count'],len(m['branch_segments']),m['source_held_nearest_card_center_p90_m'],m['source_held_within1p5m_fraction'])for m in models])
