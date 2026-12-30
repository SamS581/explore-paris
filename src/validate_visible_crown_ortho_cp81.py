"""CP81 frozen independent aerial corroboration, no scene edit.
Require two epochs, explicit static mapped controls and unchanged color gate.
"""
import pathlib,json,gzip,hashlib,numpy as np
from PIL import Image
from scipy.ndimage import gaussian_filter
from scipy.spatial import cKDTree
from shapely.geometry import Polygon,LineString,Point,box
from shapely.ops import unary_union
from acquire_terrain import to_xy
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof';REF=R/'references'
J=json.load(open(F/'visible_crown_ortho_epochs_cp81.json'));assert len(J['epoch_requests'])==2 and J['frozen_candidate_count']==12;images=[]
for rec in J['epoch_requests']:
 f=REF/rec['file'];assert hashlib.sha256(f.read_bytes()).hexdigest()==rec['archive_sha256'];images.append(np.asarray(Image.open(f).convert('RGB'),float)/255.)
A,B=images;H,W=A.shape[:2];assert A.shape==B.shape;x0,y0,x1,y1=J['epoch_requests'][0]['bounds_xy_m'];assert [W,H]==J['epoch_requests'][0]['size_px'] and J['epoch_requests'][1]['bounds_xy_m']==[x0,y0,x1,y1];ppm=np.array([W/(x1-x0),H/(y1-y0)])
G=json.load(gzip.open(D/'osm_extract_odbl.json.gz'));trees=np.array([q['xy_m']for q in G['trees']]);tt=cKDTree(trees)
region=box(x0,y0,x1,y1);lines=[]
for q in G['buildings']:
 p=Polygon(q['ring_m'])
 if p.intersects(region):lines.append(p.boundary)
for q in G['surfaces']:
 if q['kind']not in ('paving','basin'):continue
 p=Polygon(q['ring_m'])
 if p.intersects(region):lines.append(p.boundary)
for q in G['roads']:
 l=LineString(q['path_m'])
 if l.intersects(region):lines.append(l)
static=unary_union(lines);assert not static.is_empty
def pixel(x,y):return (int(round((x-x0)*ppm[0])),int(round((y1-y)*ppm[1])))
def green(q):return (q[...,1]>q[...,0]*1.05)&(q[...,1]>q[...,2]*1.06)
def hp(q):
 g=q.mean(2);return g-gaussian_filter(g,1.5)
a=hp(A);b=hp(B);controls=[]
# Frozen static plan-near grid, at least 5m apart, source tree centers >3m.
# Appearance correlation only after explicit non-vegetation/context gate.
for x in np.arange(x0+5,x1-5,5):
 for y in np.arange(y0+5,y1-5,5):
  if static.distance(Point(x,y))>2 or tt.query([x,y])[0]<3:continue
  ix,iy=pixel(x,y);rad=9;search=5
  ra=A[iy-rad:iy+rad+1,ix-rad:ix+rad+1];rb=B[iy-rad:iy+rad+1,ix-rad:ix+rad+1]
  if max(green(ra).mean(),green(rb).mean())>.12:continue
  u=a[iy-rad:iy+rad+1,ix-rad:ix+rad+1];u=u-u.mean();norm=np.linalg.norm(u)
  if norm/u.size**.5<.012:continue
  scores=[]
  for dy in range(-search,search+1):
   for dx in range(-search,search+1):
    v=b[iy+dy-rad:iy+dy+rad+1,ix+dx-rad:ix+dx+rad+1];v=v-v.mean();scores.append((float((u*v).sum()/max(norm*np.linalg.norm(v),1e-9)),dx,dy))
  scores.sort(reverse=True);score,dx,dy=scores[0];second=max(q[0]for q in scores if abs(q[1]-dx)>1 or abs(q[2]-dy)>1)
  if score<.65 or score-second<.10:continue
  controls.append({'source_xy_m':[float(x),float(y)],'shift_pixels':[dx,dy],'shift_xy_m':[float(dx/ppm[0]),float(-dy/ppm[1])],'ncc':score,'peak_margin':score-second,'held':bool((int(x/5)*37+int(y/5)*17)%3==0)})
train=[r for r in controls if not r['held']];held=[r for r in controls if r['held']];ok=False;reg={}
if len(train)>=8 and len(held)>=4:
 t=np.array([r['shift_xy_m']for r in train]);h=np.array([r['shift_xy_m']for r in held]);median=np.median(t,axis=0);e=np.linalg.norm(h-median,axis=1);ok=np.linalg.norm(median)<=.45 and np.quantile(e,.9)<=.30;reg={'train_count':len(t),'held_count':len(h),'median_shift_m':median.tolist(),'held_p90_residual_m':float(np.quantile(e,.9))}
# No image warp/translation is applied. Same absolute geo sample disk and
# old green thresholds; require qualification robust to ±.45m position.
out=[]
for q in J['frozen_candidates']:
 x,y=q['municipal_xy_m'];r=max(1.2,min(3.5,q['source_height_m']*.22));u,v=np.meshgrid(np.arange(-r,r,.5),np.arange(-r,r,.5));p=np.c_[u.ravel(),v.ravel()];p=p[np.linalg.norm(p,axis=1)<=r];p+=np.array([x,y]);epoch=[]
 for im in images:
  fs=[]
  for dx,dy in [(0,0),(.45,0),(-.45,0),(0,.45),(0,-.45)]:
   ix=((p[:,0]+dx-x0)*ppm[0]).astype(int);iy=((y1-p[:,1]-dy)*ppm[1]).astype(int);assert np.all((ix>=0)&(ix<W)&(iy>=0)&(iy<H));fs.append(float(green(im[iy,ix]).mean()))
  epoch.append({'source_center_fraction':fs[0],'position_uncertainty_offset_fractions':fs[1:],'worst_source_fraction':min(fs)})
 eligible=bool(ok and min(v['worst_source_fraction']for v in epoch)>=.18)
 out.append({**q,'epoch_color_context':epoch,'registration_and_both_epoch_color_gate':eligible,'source_selected':False,'requires_independent_visual_canopy_review_even_if_color_passes':True})
O={'source_requests':J['epoch_requests'],'static_source_registration_controls':controls,'static_registration_metrics':reg,'registration_gate':bool(ok),'frozen_candidate_count':len(out),'both_epoch_color_qualified_count':sum(q['registration_and_both_epoch_color_gate']for q in out),'candidates':out,'limits':'Source diagnostic only. Static mapped non-tree controls, independent spatial held registration; no georeference warp; old green ratio/fraction unchanged and both epochs strict ±.45m robustness. Any color-qualified candidate still requires actual source canopy visual review; no new tree selected or geometry/render.'}
(F/'visible_crown_ortho_validation_cp81.json').write_text(json.dumps(O,separators=(',',':'))+'\n');print(json.dumps({k:v for k,v in O.items()if k not in ('static_source_registration_controls','source_requests','candidates')},indent=2));print([(q['municipal_id'],q['registration_and_both_epoch_color_gate'],[x['worst_source_fraction']for x in q['epoch_color_context']])for q in out])
