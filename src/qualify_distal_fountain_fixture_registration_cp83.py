"""CP82/83 fixture independent hardscape registration diagnostic.
Only known immutable plan features and outer municipal wall arcs calibrate
epochs; circular jet observations are reserved entirely until after gates.
No source fixture placement if independent control support fails.
"""
import pathlib,json,gzip,hashlib,math,numpy as np
from PIL import Image
from scipy.ndimage import gaussian_filter,map_coordinates
from scipy.signal import fftconvolve
from scipy.optimize import least_squares
from scipy.spatial import cKDTree
from shapely.geometry import Polygon,LineString,Point,box
from shapely.ops import unary_union
import terrace_cp2 as T
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof';REF=R/'references'
J=json.load(open(F/'distal_fountain_disc_preliminary_unregistered_cp82.json'));B=json.load(open(D/'distal_basin_fit_cp62.json'));M=json.load(open(F/'main_basin_ortho_epochs_cp62.json'));I=[]
for e in M[:2]:
 f=REF/e['file'];assert hashlib.sha256(f.read_bytes()).hexdigest()==e['sha256'];I.append(np.asarray(Image.open(f).convert('RGB'),float)/255.)
A,C=I;H,W=A.shape[:2];assert A.shape==C.shape==(1423,1434,3);x0,y0,x1,y1=J['source_image_bounds_xy_m'];ppm=np.array([W/(x1-x0),H/(y1-y0)])
def pix(x,y):return np.array([(x-x0)*ppm[0],(y1-y)*ppm[1]])
def pixel_xy(ix,iy):return np.array([x0+ix/ppm[0],y1-iy/ppm[1]])
def pixel_sc(ix,iy):return np.array(T.station(pixel_xy(ix,iy)))
def green(q):return (q[...,1]>q[...,0]*1.05)&(q[...,1]>q[...,2]*1.06)
def hp(q):g=q.mean(2);return g-gaussian_filter(g,1.6)
a,b=map(hp,I);G=json.load(gzip.open(D/'osm_extract_odbl.json.gz'));trees=np.array([q['xy_m']for q in G['trees']]);tt=cKDTree(trees);region=box(x0,y0,x1,y1)
lines=[]
for q in G['buildings']:
 p=Polygon(q['ring_m'])
 if p.intersects(region):lines.append(p.boundary)
for q in G['surfaces']:
 if q['kind']!='paving':continue
 p=Polygon(q['ring_m'])
 if p.intersects(region):lines.append(p.boundary)
for q in G['roads']:
 l=LineString(q['path_m'])
 if l.intersects(region):lines.append(l)
for r in B['municipal_source']['paired_outer_walls']:lines.append(LineString([T.xy(*p)for p in r['points_sc_m']]))
static=unary_union(lines);assert not static.is_empty
# Fixed spatial grid, mapped durable hardscape, no basin interior/fixture
# pixels or known tree neighborhoods; actual search radius 3.15m.
controls=[];rad=12;search=35;n=(2*rad+1)**2;ones=np.ones((2*rad+1,2*rad+1))
for x in np.arange(x0+6,x1-6,5):
 for y in np.arange(y0+6,y1-6,5):
  if static.distance(Point(x,y))>1.5 or tt.query([x,y])[0]<3:continue
  s,c=T.station((x,y))
  if 72<s<193 and abs(c+2.16)<16:continue
  ix,iy=np.round(pix(x,y)).astype(int)
  ra=A[iy-rad:iy+rad+1,ix-rad:ix+rad+1];rb=C[iy-rad:iy+rad+1,ix-rad:ix+rad+1]
  if max(green(ra).mean(),green(rb).mean())>.12:continue
  u=a[iy-rad:iy+rad+1,ix-rad:ix+rad+1];u=u-u.mean();norm=np.linalg.norm(u)
  if norm/u.size**.5<.012:continue
  v=b[iy-rad-search:iy+rad+search+1,ix-rad-search:ix+rad+search+1]
  if v.shape!=(2*(rad+search)+1,)*2:continue
  dot=fftconvolve(v,u[::-1,::-1],mode='valid');total=fftconvolve(v,ones,mode='valid');sq=fftconvolve(v*v,ones,mode='valid');den=np.sqrt(np.maximum(sq-total*total/n,1e-12))*norm;ncc=dot/den
  iy0,ix0=np.unravel_index(np.argmax(ncc),ncc.shape);score=float(ncc[iy0,ix0]);copy=ncc.copy();copy[max(0,iy0-3):iy0+4,max(0,ix0-3):ix0+4]=-1;second=float(copy.max())
  if score<.65 or score-second<.08:continue
  dx,dy=int(ix0-search),int(iy0-search);delta_sc=pixel_sc(ix+dx,iy+dy)-pixel_sc(ix,iy)
  controls.append({'xy_m':[float(x),float(y)],'dry_to_wet_shift_pixels':[dx,dy],'dry_to_wet_shift_sc_m':delta_sc.tolist(),'ncc':score,'peak_margin':score-second,'held':bool((int(x/5)*37+int(y/5)*17)%3==0)})
train=[r for r in controls if not r['held']];held=[r for r in controls if r['held']];reg=False;relative={}
if len(train)>=8 and len(held)>=4:
 t=np.array([r['dry_to_wet_shift_sc_m']for r in train]);h=np.array([r['dry_to_wet_shift_sc_m']for r in held]);med=np.median(t,axis=0);e=np.linalg.norm(h-med,axis=1);reg=bool(np.linalg.norm(med)<=3.5 and np.quantile(e,.9)<=.40);relative={'training_count':len(t),'held_count':len(h),'median_shift_sc_m':med.tolist(),'held_p90_residual_m':float(np.quantile(e,.9))}
# Absolute epoch offsets independently fit municipal concentric catch wall
# pair (source actual radii 19.938/20.474m). Whole angular held sectors.
center=np.array(B['center_sc_m']);rads=np.array([B['outer_catch_inner_radius_m'],B['outer_catch_outer_radius_m']]);rows=[]
angles=np.linspace(-math.pi/2+.13,math.pi/2-.13,31);rs=np.arange(-3.,3.001,.045)
def profile(g,n):
 vals=[]
 for r in rads:
  xyz=np.array([T.xy(*(center+n*(r+dr)))for dr in rs]);p=np.array([pix(*q)for q in xyz]);v=map_coordinates(g,[p[:,1],p[:,0]],order=1,mode='nearest');vals.append(abs(np.gradient(v,rs)))
 return vals
for k,im in enumerate(I):
 g=gaussian_filter(im.mean(2),1.35)
 for idx,ang in enumerate(angles):
  n=np.array([math.cos(ang),math.sin(ang)]);v=profile(g,n);score=np.sqrt(v[0]*v[1]);j=int(np.argmax(score));keep=abs(rs-rs[j])>.25;second=float(max(score[keep]))
  if score[j]<.035 or score[j]-second<.008:continue
  rows.append({'epoch_index':k,'angle_rad':float(ang),'normal_sc':n.tolist(),'pair_radial_shift_m':float(rs[j]),'pair_gradient_score':float(score[j]),'peak_margin':float(score[j]-second),'held':idx%4==0})
absolute=[];absok=True
for k in range(2):
 t=[r for r in rows if r['epoch_index']==k and not r['held']];h=[r for r in rows if r['epoch_index']==k and r['held']];q={'epoch_index':k,'train_count':len(t),'held_count':len(h),'gate':False}
 if len(t)>=8 and len(h)>=4:
  def pred(d,N):
   rr=float(np.mean(rads));dot=N@d;return dot+np.sqrt(np.maximum(rr*rr-(d@d)+dot*dot,1e-6))-rr
  N=np.array([r['normal_sc']for r in t]);Y=np.array([r['pair_radial_shift_m']for r in t]);fit=least_squares(lambda d:pred(d,N)-Y,[0,0],bounds=(-3,3),loss='soft_l1',f_scale=.20);d=fit.x;HH=np.array([r['normal_sc']for r in h]);HY=np.array([r['pair_radial_shift_m']for r in h]);e=abs(pred(d,HH)-HY);q.update({'translation_sc_m':d.tolist(),'held_radial_p90_m':float(np.quantile(e,.9)),'gate':bool(np.linalg.norm(d)<=3.5 and np.quantile(e,.9)<=.40)})
 absok &=q['gate'];absolute.append(q)
cross=None;gate=False
if reg and absok:
 delta=np.array(absolute[1]['translation_sc_m'])-np.array(absolute[0]['translation_sc_m']);cross=float(np.linalg.norm(delta-relative['median_shift_sc_m']));gate=bool(cross<=.50)
out=[]
for q in J['preliminary_manual_visual_trace']:
 r={**q,'fixture_position_qualified':False}
 if gate:
  dry=np.array(q['dry_unregistered_sc_m'])-absolute[0]['translation_sc_m'];wet=np.array(q['wet_unregistered_sc_m'])-absolute[1]['translation_sc_m'];e=float(np.linalg.norm(dry-wet));r.update({'dry_independently_registered_sc_m':dry.tolist(),'wet_held_independently_registered_sc_m':wet.tolist(),'held_epoch_position_error_m':e,'fixture_position_qualified':bool(e<=.65)})
 out.append(r)
O={'relative_static_controls':controls,'relative_registration':relative,'relative_gate':reg,'absolute_municipal_wall_controls':rows,'absolute_epoch_fits':absolute,'absolute_and_relative_shift_disagreement_m':cross,'independent_registration_gate':gate,'source_fixture_trace_after_registration':out,'number_source_position_qualified':sum(q['fixture_position_qualified']for q in out),'limits':'Source diagnostic only. Independent static mapped controls and separate municipal concentric arc angular holdouts; no fixture points in registration. No direct source placement if any gate fails. Raw visual trace coordinates manual approximate, held epoch position corroboration tolerance .65m. No fixture exact diameter, current operation or hydraulic claims.'}
(F/'distal_fountain_fixture_registration_cp83.json').write_text(json.dumps(O,separators=(',',':'))+'\n');print(json.dumps({k:v for k,v in O.items()if k not in ('relative_static_controls','absolute_municipal_wall_controls','source_fixture_trace_after_registration')},indent=2))
