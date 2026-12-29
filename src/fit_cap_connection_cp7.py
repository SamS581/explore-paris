"""Observed cap-to-wall connection only in sectors with actual cap returns
and adjacent measured pier top. Inferred plain vertical fascia, no relief."""
import json,pathlib
import numpy as np
import terrace_cp2 as t
ROOT=pathlib.Path(__file__).resolve().parents[1]
D=np.load(ROOT/'data/lidar_trocadero_crop_cp5_05m_open.npz');P=D['local_xyz_m'];cl=D['classification'];s,c=((P[:,:2]-t.A)@np.array([t.U,t.V]).T).T;z=P[:,2]
F=json.load(open(ROOT/'proof/vertical_wall_fit_cp6.json'));w=np.array(F['consensus_plane_station_coefficients'])
C=json.load(open(ROOT/'proof/wall_secondary_fit_cp6.json'));cw=np.array(C['cap_plane']['coefficient_z_cross_s_minus7_5'])
piers=json.load(open(ROOT/'proof/pier_fit_cp6.json'))['piers']
src=(c>-25.5)&(c<20.6)&(z>25.5)&(z<26.25)&(abs(s-(w[0]+w[1]*c+w[2]*(z-20)))<.5)&(abs(z-(cw[0]+cw[1]*c+cw[2]*(s-7.5)))<.15)&np.isin(cl,[1,2,6,65,67])
def fr(q,h):return w[0]+w[1]*q+w[2]*(h-20)
def xyz(st,q,h):return (*t.xy(st,q),h)
records=[];v=[];f=[];rng=np.random.default_rng(7015)
for q in np.arange(-24.75,19,1.5):
 I=np.flatnonzero(src&(abs(c-q)<.75));rec={'cross_m':float(q),'cap_returns_near_front':len(I),'qualified':False}
 if len(I)<5:records.append(rec);continue
 a=rng.permutation(I);hold,train=a[:max(1,len(a)//5)],a[max(1,len(a)//5):];h=float(np.median(z[train]));res=float(np.median(abs(z[hold]-h)))
 # Source upper ground at same cross section, explicitly separate from cap.
 g=np.flatnonzero((abs(c-q)<.75)&(s>2)&(s<5)&(cl==2))
 if len(g)<6 or res>.18:records.append(rec);continue
 p=rng.permutation(g);gh,gt=p[:max(1,len(p)//5)],p[max(1,len(p)//5):];base=float(np.median(z[gt]));err=float(np.median(abs(z[gh]-base)))
 if not .5<h-base<1.8 or err>.12:records.append(rec);continue
 # Vertical band drawn only in region of corroborated front edge. Bottom
 # connects to measured adjacent pier front top or actual upper-ground level.
 neighbor=min(piers,key=lambda p:abs(p['center_cross_m']-q))
 low=min(base,neighbor['drawn_height_bounds_m'][1])
 rec.update(qualified=True,training_count=len(train),reserved_count=len(hold),cap_center_m=h,cap_held_m=res,upper_ground_m=base,upper_ground_reserved_m=err,drawn_bottom_m=low)
 records.append(rec)
for a,b in zip(records,records[1:]):
 if not a['qualified'] or not b['qualified']:continue
 qa,qb=a['cross_m'],b['cross_m'];ha,hb=a['cap_center_m'],b['cap_center_m'];la,lb=a['drawn_bottom_m'],b['drawn_bottom_m']
 i=len(v);v.extend([xyz(fr(q,h),q,h)for q,h in [(qa,la),(qb,lb),(qb,hb),(qa,ha)]]);f.append([i,i+1,i+2,i+3])
np.savez_compressed(ROOT/'data/measured_cap_connection_cp7.npz',vertices=np.array(v,dtype=np.float32),faces=np.array(f,dtype=np.int32))
proof={'sectors':records,'drawn_adjacent_qualified_segments':len(f),'qualified_sectors':sum(q['qualified']for q in records),'limits':'Photo-corroborated plain fascia inferred between real cap returns near measured front plane and neighboring measured pier top or measured upper bare-earth grade. This is not a directly observed vertical scan. Unqualified local sectors remain absent; no relief or inscriptions.'}
(ROOT/'proof/cap_connection_cp7.json').write_text(json.dumps(proof,indent=2)+'\n')
print('cap connection',proof['qualified_sectors'],'/',len(records),'qualified',len(f),'continuous segments')
