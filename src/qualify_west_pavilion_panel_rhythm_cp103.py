"""CP103 documentary vertical cladding course rhythm and tonal variation.
No copied pixels, no texture transfer. Source physical field geometry based on
CP102 actual exact plan and native identity, source period from independent
photos. Broad normalized period/variation only, not surveyed individual joints.
"""
import pathlib,json,hashlib,numpy as np
from PIL import Image
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
refs=[('west_pavilion_eutouring_2016_cp101.jpg','1acbf51dfe6a28bfa35e0728ce8a02c8c044c4a75a687c4a961d57bf9eda00c8'),('west_pavilion_nouhailler_2014_cp101.jpg','3e74a4870ed1c7d65e8f6dd185b98eb57c350ee7ed9d16b51659c9031c4a068b')]
# Frozen centerline traces of 8 distinct visible pier fronts from actual
# source photographs, top near soffit and bottom near floor. Manual approx,
# no absolute stone panel height or depth derived from image without geometry.
traces=[[[[x,273],[x,563]]for x in [196,279,361,443,525,607,689,771]],[[[333,203],[325,506]],[[416,217],[411,507]],[[493,233],[492,507]],[[562,243],[565,507]],[[627,252],[630,507]],[[685,263],[688,507]],[[737,272],[743,507]],[[785,279],[793,507]]]]
T=np.linspace(0,1,601)
def series(im,trace,w):
 a,b=np.array(trace,float);p=a+(b-a)*T[:,None];x=p[:,0];y=p[:,1];out=[]
 for dx in range(-w,w+1):
  u=x+dx;ix=np.floor(u).astype(int);iy=np.floor(y).astype(int);fx=u-ix;fy=y-iy
  s=(im[iy,ix]*(1-fx)[:,None]*(1-fy)[:,None]+im[iy,ix+1]*fx[:,None]*(1-fy)[:,None]+im[iy+1,ix]*(1-fx)[:,None]*fy[:,None]+im[iy+1,ix+1]*fx[:,None]*fy[:,None])
  out.append(s)
 return np.median(out,axis=0)
def grad(a):
 # Difference of averages just above/below each candidate boundary; suppress
 # slow lighting/gradient. Scale independently per pier by robust median.
 lum=a.mean(1);g=np.zeros(len(lum))
 for i in range(5,len(lum)-5):g[i]=abs(lum[i:i+5].mean()-lum[i-5:i].mean())
 norm=np.quantile(g[60:540],.75);return g/max(norm,1.)
def score(g,p,phase):
 k=np.arange(-20,30);pos=phase+k*p;pos=pos[(pos>=.12)&(pos<=.88)];away=pos+p/2;away=away[away<=.88]
 if len(pos)<7 or len(away)<7:return 0.
 # Matching a physically periodic source seam band within ±.004 relative
 # height, against off-course locations half a course away, independent.
 on=np.mean([np.max(g[abs(T-x)<=.004])for x in pos]);off=np.mean([np.max(g[abs(T-x)<=.004])for x in away])
 return float((on+.05)/(off+.05))
data=[];raw=[]
for (name,h),tr,w in zip(refs,traces,[4,2]):
 p=R/'references'/name;assert sha(p)==h
 im=np.array(Image.open(p).convert('RGB'),float);assert im.shape[1]==960
 ss=np.array([series(im,r,w) for r in tr]);raw.append(ss);data.append(np.array([grad(a) for a in ss]))
# 2016 alternating four train pier gradients, same-photo four held; 2014
# independent photographer/epoch view not used in rhythm selection.
train=[0,2,4,6];held=[1,3,5,7];pgrid=np.arange(.055,.0851,.0005)
def select(gs):
 # Single shared phase and period, median score avoids one noisy pier.
 z=[]
 for p in pgrid:
  for phi in np.arange(0,p,.0015):
   vals=[score(g,p,phi)for g in gs];z.append((float(np.median(vals)),float(p),float(phi),vals))
 return max(z,key=lambda x:x[0])
fit=select(data[0][train]);s,p,phi,_=fit
sv=[score(g,p,phi)for g in data[0][held]]
ind=select(data[1]);si,pi,phii,iv=ind
# Independent phase per photo allowed because distinct perspective and
# manual top/bottom, but period must agree. No re-fit training from held.
gate=bool(s>=1.25 and np.median(sv)>=1.15 and si>=1.15 and abs(pi-p)<=.010)
# Source tonal variation general (not source pixel transfer). Sample median
# center of each candidate course, relative to own column median RGB,
# then summarize robust inter-panel relative brightness contrasts. Lower
# broad darkening vs upper and pale base identified as documentary,
# not measured material reflectance.
tones=[]
for ss,period,phase in zip(raw,[p,pi],[phi,phii]):
 k=np.arange(-20,30);mid=phase+(k+.5)*period;mid=mid[(mid>=.12)&(mid<=.88)]
 rel=[];adj=[];lower=[];rgb=[]
 for a in ss:
  val=np.array([np.median(a[abs(T-m)<=.012],axis=0)for m in mid]);lum=val.mean(1);rel.extend((lum/np.median(lum)).tolist());adj.extend(abs(np.diff(np.log(np.maximum(lum,1)))).tolist())
  top=np.median(a[(T>=.20)&(T<=.40)],axis=0);low=np.median(a[(T>=.65)&(T<=.83)],axis=0);lower.append(float(low.mean()/top.mean()));rgb.append((np.median(val,axis=0)/np.median(val,axis=0)[0]).tolist())
 tones.append({'relative_course_luma_p10_p90':np.quantile(rel,[.1,.9]).tolist(),'adjacent_course_abs_log_luma_median_p90':np.quantile(adj,[.5,.9]).tolist(),'lower_upper_luma_ratio_median':float(np.median(lower)),'median_source_relative_R_G_B':np.median(rgb,axis=0).tolist(),'course_samples':len(rel)})
O={'source_CP102_actual_native_sha256':'a4086ac6e780db7dc442d01157cc05207d6e33491f0bd71ff4c040b8a44a4c06','source_previews':[{'file':p,'sha256':h}for p,h in refs],'source_manual_pier_trace_top_bottom_px':traces,'source_2016_train_piers_1based':[1,3,5,7],'source_2016_held_piers_1based':[2,4,6,8],'source_training_period_fraction_pier_height':p,'source_training_phase_fraction':phi,'source_training_comb_median_ratio':s,'source_held_2016_comb_ratios':sv,'source_held_2014_independent_period_fraction':pi,'source_held_2014_phase_fraction':phii,'source_held_2014_comb_median_ratio':si,'source_held_2014_comb_ratios':iv,'source_period_crossview_abs_difference':abs(pi-p),'source_tonal_relative_summary':tones,'source_panel_rhythm_gate':gate,'limits':'Independent documentary views with manual pier traces. Relative vertical rhythm and source illumination-conditioned panel tone only, not a surveyed panel joint or reflectance. Same photo held traces previously broadly viewed; independent 2014 different photographer/epoch. No photo pixels transferred to geometry/material; original metric joints and limited weathering model only if source gate and actual face identity pass.'}
(F/'west_pavilion_panel_rhythm_source_cp103.json').write_text(json.dumps(O,indent=2)+'\n')
print('CP103 source rhythm',gate,'train',s,p,phi,'held2016',sv,'independent',si,pi,phii,'delta',abs(pi-p),'tones',tones)
