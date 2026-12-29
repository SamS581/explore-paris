"""Only actual missing terrain centerlines with supported adjacent grade.
Existing measured wall pieces remain untouched. No closed broad infill."""
import json,numpy as np,pathlib
from shapely.geometry import Point,Polygon
from shapely.strtree import STRtree
from scipy.spatial import cKDTree
ROOT=pathlib.Path(__file__).resolve().parents[1];D=ROOT/'data';F=ROOT/'proof'
j=json.load(open(F/'survey_retaining_candidates_cp16.json'))
a=np.load(D/'lidar_joined_ground_cp8.npz');v=a['vertices'];f=np.concatenate([a['faces'],np.load(D/'adaptive_ground_gap_faces_cp9.npz')['faces']]);xy=v[f][:,:,:2]
allpts=np.array([r[k]for r in j['records'] for k in ('start_xy','end_xy')]);lo=allpts.min(axis=0)-2;hi=allpts.max(axis=0)+2
reg=np.all(xy.min(axis=1)<hi,axis=1)&np.all(xy.max(axis=1)>lo,axis=1)
tree=STRtree([Polygon(q)for q in xy[reg]])
p=[]
for n in ('measured_piers_cp6','measured_wall_secondary_cp6','measured_lateral_walls_cp7','measured_cap_connection_cp7'):
 q=np.load(D/(n+'.npz'));p.extend([q[k]for k in q.files if k.endswith('vertices') and not k.startswith('recess')])
wall=cKDTree(np.vstack(p)[:,:2])
rows=[];rejected=[];crops=json.load(open(F/'joined_ground_fit_cp8.json'))['crop_rectangles_scene_xy_m']
for r in j['records']:
 p,q=np.array(r['start_xy']),np.array(r['end_xy']);u=(q-p)/3;n=np.array([-u[1],u[0]])
 points=p+np.linspace(.1,2.9,15)[:,None]*u
 nearest=float(wall.query(points)[0].min())
 counts=[sum(len(tree.query(Point(v),predicate='intersects'))>0 for v in points+s*n)for s in (-.45,0,.45)]
 inside=any(all(a[0]<=v[0]<=a[2] and a[1]<=v[1]<=a[3]for v in points)for a in crops)
 extra={'center_support_count':counts[1],'side_support_count':counts[::2],'source_wall_min_vertex_distance_m':nearest,'in_measured_crop':inside}
 r.update(extra)
 if counts[1]<=7 and nearest>2 and inside:rows.append(r)
 else:rejected.append(r)
result={'selected_inferred_segments':len(rows),'sum_length_m':3*len(rows),'rejected_segments':len(rejected),'records':rows,'rejected':rejected,'limits':'Only missing-centerline grade-supported surveyed boundaries. Vertical retaining face inferred; exact wall thickness and cap not measured. Existing measured walls and terrain geometry untouched. Selection prior to render.'}
(F/'survey_wall_gap_selection_cp16.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({k:v for k,v in result.items()if k not in ('records','rejected')},indent=2))
