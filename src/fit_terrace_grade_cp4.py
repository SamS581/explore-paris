"""Fit distinct low-gradient terrace cells from 2m IGN measurements.
5m source points are reserved for a separate evaluation; neither is a survey.
No Blender import or render. A robust near-planar model is an inferred surface.
"""
import pathlib,json,math,statistics,random
import numpy as np
import terrace_cp2 as t
ROOT=pathlib.Path(__file__).resolve().parents[1];D=json.load(open(ROOT/'data/terrain_grade_cp4_ign_open.json'))
train=[(D['station0_m']+i*D['step_m'],D['cross0_m']+j*D['step_m'],D['z_m'][j*D['ns']+i])for j in range(D['nt'])for i in range(D['ns'])]
old=t.IGN;reserved=[(*t.station((old['x0']+i*old['step_m'],old['y0']+j*old['step_m'])),old['z_m'][j*old['nx']+i])for j in range(old['ny'])for i in range(old['nx'])]
S0,S1=D['station0_m'],D['station0_m']+(D['ns']-1)*D['step_m'];T0,T1=D['cross0_m'],D['cross0_m']+(D['nt']-1)*D['step_m']
def segdist(p,a,b):
 ds,dt=b[0]-a[0],b[1]-a[1];L2=ds*ds+dt*dt
 u=max(0,min(1,((p[0]-a[0])*ds+(p[1]-a[1])*dt)/L2))if L2>1e-12 else 0
 return math.hypot(p[0]-a[0]-u*ds,p[1]-a[1]-u*dt)
def valid(p,r,margin):
 s,q,z=p
 if not(S0<=s<=S1 and T0<=q<=T1):return False
 if not t.inpoly((s,q),r):return False
 if min(segdist((s,q),a,b)for a,b in zip(r,r[1:]+r[:1]))<margin:return False
 if t.stair_surface(t.xy(s,q),margin=.10)is not None:return False
 return True
def fit(p,anchor=None):
 p=np.array(p);s,q,z=p.T;X=np.column_stack([np.ones(len(p)),s,q]);rng=np.random.default_rng(2904)
 if anchor is not None:
  # Enforce the directly sampled CP1/CP2 fixed upper camera anchor exactly.
  X0=X[:,1:]-np.array(anchor[:2]);Y=z-anchor[2];nfit=2
 else:X0=X;Y=z;nfit=3
 cand=[]
 for i in range(1200):
  ix=rng.choice(len(p),nfit,replace=False);A=X0[ix]
  if np.linalg.matrix_rank(A)<nfit:continue
  w=np.linalg.lstsq(A,Y[ix],rcond=None)[0]
  if np.linalg.norm(w[-2:])>.09:continue
  r=np.abs(X0@w-Y);mask=r<=.28
  cand.append((int(mask.sum()),float(np.median(r[mask]))if mask.any()else 100,w,mask))
 if not cand:raise ValueError('no low-gradient fit')
 _,_,w,mask=max(cand,key=lambda a:(a[0],-a[1]))
 for j in range(4):
  nr=np.abs(X0@w-Y);mk=nr<=.28
  if mk.sum()<nfit:break
  w2=np.linalg.lstsq(X0[mk],Y[mk],rcond=None)[0]
  if np.linalg.norm(w2[-2:])>.09:break
  w=w2;mask=mk
 if anchor is not None:w=np.r_[anchor[2]-np.dot(w,anchor[:2]),w]
 return w
def metrics(points,w):
 if not points:return {'count':0}
 r=[abs(z-(w[0]+w[1]*s+w[2]*q))for s,q,z in points];rr=sorted(r)
 return {'count':len(r),'median_abs_m':statistics.median(r),'p90_abs_m':rr[min(len(r)-1,int(.90*len(r)))], 'fraction_within_.35m':sum(x<=.35 for x in r)/len(r)}
defs=[]
for area in t.DATA['paving_areas']:
 ring=[t.station(p)for p in area['points_m']]
 defs.append({'name':area['source'],'source_boundary':'mapped OSM pedestrian area','ring_station_cross_m':ring,'anchor':[0,0,59.01]if area['source']=='way/79749382'else None})
# Try a predefined subcell of the mapped upper polygon instead of accepting a
# poor whole-polygon fit. Clip in axial coordinates; no expansion of mapped boundary.
def slab_clip(r,axis,value,sign):
 out=[]
 for a,b in zip(r,r[1:]+r[:1]):
  da=(a[axis]-value)*sign;db=(b[axis]-value)*sign;ia=da>=0;ib=db>=0
  if ia:out.append(a)
  if ia!=ib:
   u=da/(da-db);out.append(tuple(a[j]+(b[j]-a[j])*u for j in range(2)))
 return out
upper=next(d for d in defs if d['name']=='way/79749382')
front=upper['ring_station_cross_m']
for axis,lim,sign in [(0,-13,1),(0,8.4,-1),(1,-43,1),(1,41,-1)]:front=slab_clip(front,axis,lim,sign)
defs.append({'name':'upper_front_subcell','source_boundary':'intersection of mapped OSM upper plaza with predetermined station/cross box near retaining way/1501601915','ring_station_cross_m':front,'anchor':[0,0,59.01]})
core=upper['ring_station_cross_m']
for axis,lim,sign in [(0,-8,1),(0,7.6,-1),(1,-24,1),(1,24,-1)]:core=slab_clip(core,axis,lim,sign)
defs.append({'name':'upper_front_core','source_boundary':'mapped upper plaza intersection with central apron near source retaining edge, narrower candidate','ring_station_cross_m':core,'anchor':[0,0,59.01]})
defs.append({'name':'lower_apron_candidate','source_boundary':'inferred rectangle around lower mapped pedestrian connector and flat regional samples, not OSM polygon','ring_station_cross_m':[(23.5,-28),(47,-28),(47,37),(23.5,37)],'anchor':None})
results=[]
for d in defs:
 r=d['ring_station_cross_m'];p=[q for q in train if valid(q,r,1.2)];h=[q for q in reserved if valid(q,r,1.2)]
 if len(p)<4:continue
 w=fit(p,d['anchor']);tr=metrics(p,w);ho=metrics(h,w);med=[statistics.median([q[2]for q in p]),0,0];baseline=metrics(h,med)
 selected=tr['median_abs_m']<.35 and ho.get('median_abs_m',10)<.45 and len(h)>=3
 if d['name']=='lower_apron_candidate':selected=selected and tr['fraction_within_.35m']>.68
 if d['name'] in ('upper_front_subcell','upper_front_core'):selected=selected and ho.get('p90_abs_m',10)<.85
 d.update({'plane_abs_m_coefficients':w.tolist(),'slope_fraction':float(np.linalg.norm(w[1:])),'train_2m':tr,'held_5m':ho,'held_flat_median_baseline':baseline,'selected_candidate':bool(selected),'limits':'Approximate plane from bare-earth samples, edge exclusions and robust fitting; retained physical stair count/grade separate.'});results.append(d)
 print(d['name'],len(p),len(h),'train median',round(tr['median_abs_m'],3),'held median',round(ho.get('median_abs_m',999),3),'slope',round(d['slope_fraction'],4),'selected',selected)
res={'source':'IGN Licence Ouverte 2.0 derived plane candidates; OSM boundary separately identified ODbL','training':'2m grid within source/inferred polygon, 1.2m boundary clearance plus fitted stair footprint exclusion','validation':'separate previous 5m-grid coordinates; masks fixed by geometry','fit_rule':'deterministic robust 0.28m inlier fit, maximum 9% plane slope, exact upper camera anchor. Candidate if held-out median <0.45m, training median <.35m and >=3 held points. Inferred apron additionally requires >68% training coverage within .35m.','cells':results}
p=ROOT/'proof/terrace_grade_candidates_cp4.json';p.write_text(json.dumps(res,indent=2)+'\n')
assert len(results)==7
