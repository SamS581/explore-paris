"""Joint OSM / municipal tree inventory position consistency; select visually
relevant context trees outside already measured crop. No canopy-shape claims."""
import json,gzip,pathlib,numpy as np,math
from scipy.spatial import cKDTree
from acquire_terrain import to_xy
ROOT=pathlib.Path(__file__).resolve().parents[1];D=ROOT/'data';F=ROOT/'proof'
G=json.load(gzip.open(D/'osm_extract_odbl.json.gz','rt'));I=json.load(gzip.open(D/'paris_tree_inventory_cp5_odbl.json.gz','rt'))['records'];cams=json.load(open(F/'scene_audit_cp20.json'))['camera_checks'];crops=json.load(open(F/'joined_ground_fit_cp8.json'))['crop_rectangles_scene_xy_m'];CROP=crops[0]
Y={r['source']for r in json.load(open(D/'mapped_fountain_yews_cp15.json'))['trees']}
M=[r for r in I if r.get('geo_point_2d') and 1<=(r.get('hauteurenm')or 0)<=45 and 5<=(r.get('circonferenceencm')or 0)<=800]
p=np.array([to_xy(r['geo_point_2d']['lon'],r['geo_point_2d']['lat'])for r in M]);osm=np.array([r['xy_m']for r in G['trees']])
d,idx=cKDTree(p).query(osm,k=2,workers=1);mut=cKDTree(osm).query(p,k=1,workers=1)[1]
ok=(d[:,0]<2)&(d[:,1]-d[:,0]>.5)&(mut[idx[:,0]]==np.arange(len(osm)))
from shapely.geometry import LineString,Point
import terrace_cp2 as TC
walk=[LineString(G['route']['points_m']),LineString(TC.DATA['connector']['points_m'])]
CAM=[r for r in cams if r['name'] in ('trocadero','lower_a_translate2m','fountain_side','bridge','tower_approach')]
out=[];reject={}
def rej(k):reject[k]=reject.get(k,0)+1
for i in np.flatnonzero(ok):
 r=G['trees'][i];v=M[idx[i,0]];x,y=r['xy_m'];h=float(v['hauteurenm']);cc=float(v['circonferenceencm']);gen=v['genre']
 if r['source'] in Y or CROP[0]<=x<=CROP[2] and CROP[1]<=y<=CROP[3]:rej('existing measured/yew component');continue
 if r['height_basis']=='OSM height'and (abs(h-r['height_m'])>4 or not .5<h/r['height_m']<2):rej('explicit height disagreement');continue
 if gen not in ('Platanus','Aesculus','Tilia','Styphnolobium','Acer','Prunus','Paulownia','Quercus','Carpinus','Fagus','Celtis'):rej('different genus, no broadleaf analog');continue
 vis=[];ds=[]
 for cam in CAM:
  a=np.array(cam['position_m'][:2]);k=np.array(cam['target_m'][:2])-a
  if np.linalg.norm(k)<1:continue
  u=k/np.linalg.norm(k);n=np.array([-u[1],u[0]]);q=np.array([x,y])-a;s=q@u;off=q@n
  # horizontal frustum +- 0.6 at 30mm, actual crown width approximated .65h
  if s>6 and abs(off)<s*(18/cam['lens_mm'])+h*.35:
   area=(640*cam['lens_mm']/36*h/max(6,s))**2*.65
   if area>=25:vis.append((cam['name'],area));ds.append(float(np.linalg.norm(q)))
 route_dist=min(l.distance(Point(x,y))for l in walk)
 if not vis and route_dist>35:continue
 out.append({'osm_id':r['source'],'municipal_id':v['idbase'],'osm_xy_m':[x,y],'municipal_xy_m':p[idx[i,0]].tolist(),'position_agreement_m':float(d[i,0]),'source_height_m':h,'source_circumference_cm':cc,'source_genus':gen,'source_species':v.get('espece'),'old_height_m':r['height_m'],'old_height_basis':r['height_basis'],'visible_views':vis,'nearest_visible_cam_distance_m':min(ds)if ds else None,'route_distance_m':route_dist,'score':max((s for _,s in vis),default=0.)})
out.sort(key=lambda q:q['score'],reverse=True)
sel=out[:32];ids={r['osm_id']for r in sel};near=sorted((r for r in out if r['osm_id']not in ids),key=lambda r:r['route_distance_m'])[:32];sel.extend(near)
for r in sel:r['render_lod']='detailed original branches+leaves'if r in near[:12] else 'layered original crown'
j={'source_inventory':'Ville de Paris municipal tree inventory ODbL and OSM mapped tree points ODbL','mutual_position_matches_before_filters':int(ok.sum()),'median_all_match_distance_m':float(np.median(d[ok,0])),'qualified_projected_context_trees':len(out),'selected_context_budget':len(sel),'detailed_budget':12,'rejections':reject,'records':sel,'limits':'Independent position match and municipal genus/height/trunk circumference only. Canopy envelope and exact individual leaves inferred, not surveyed; source epochs differ. Existing measured trees and mapped yews not replaced. No actual render yet.'}
(F/'municipal_tree_context_cp24.json').write_text(json.dumps(j,indent=2)+'\n');print(json.dumps({k:v for k,v in j.items()if k!='records'},indent=2))
