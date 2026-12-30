"""Conservative lawn interior from two pre-event IGN orthos; 2021–23 held.
Keep only full original terrain faces inside polygon AND outside municipal crest.
No geometry edits and no ortho pixels used as texture.
"""
import json,pathlib,gzip,numpy as np,hashlib
from PIL import Image
from shapely.geometry import Polygon,Point
import terrace_cp2 as T
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
Q=json.load(gzip.open(F/'distal_exterior_identity_cp63.json.gz','rt'));J=json.load(open(D/'distal_basin_fit_cp62.json'));E=json.load(open(F/'distal_exterior_ortho_epochs_cp63.json'));center=J['center_sc_m'];radius=J['outer_catch_outer_radius_m']+.4965
# Visually conservative intersection of 2017 and wet 2016–20 lawn interior.
# Not traced to survey precision. Preserve side path/outer crest.
ring=[(178,19.6),(178,25.0),(184,25.0),(188,23.8),(192,21.6),(192,12.5),(185,16.8)]
region=Polygon(ring).difference(Point(center).buffer(radius,resolution=128));assert region.is_valid
target={};controls=set();n=0
for k,c in Q['cameras'].items():
 for r in c['records']:
  a=r['actual_first'];n+=1
  if a['object']!='IGN terrain, 25 m grid, ground datum at tower':continue
  if r['control']:controls.add(a['face'])
  if r['label']=='right_black_strip':
   assert region.covers(Point(a['station_cross_m']))
   target[a['face']]=a['vertices_world_m']
whole={i:v for i,v in target.items()if region.covers(Polygon([T.station(p[:2])for p in v]))};assert len(whole)>=180 and not(set(whole)&controls)
summary={}
for e in E:
 a=np.array(Image.open(F/f"cp63_exterior_{e['epoch_layer']}_registered.jpg"));o={}
 for lab in ('right_black_strip','right_near_stone_control','left_black_patch'):
  v=[]
  for cam in Q['cameras'].values():
   for r in cam['records']:
    h=r['actual_first']
    if r['label']!=lab or not h['object'].startswith('IGN terrain'):continue
    s,c=h['station_cross_m'];x=int((c+10)*14);y=int((s-178)*14)
    if 0<=x<a.shape[1] and 0<=y<a.shape[0]:v.append(np.median(a[max(0,y-2):y+3,max(0,x-2):x+3],axis=(0,1)))
  m=np.median(v,0);linear=np.where(m/255<=.04045,m/255/12.92,((m/255+.055)/1.055)**2.4);o[lab]={'samples':len(v),'median_encoded_rgb8':m.tolist(),'linear_rgb_relative_to_green':(linear/linear[1]).tolist()}
 summary[e['epoch_layer']]=o
# Relative hue from training epochs, same diffuse green median as prior
# approved grass, muted red/blue scaling; held source may be dormant/brown.
# Not calibrated reflectance or absolute photographic exposure.
rel=np.median([summary[e]['right_black_strip']['linear_rgb_relative_to_green']for e in ('2017','2016-2020')],axis=0)
target_median=np.round(rel*.103,3);scan=np.array(json.load(open(F/'normalized_scan_material_cp19.json'))['materials']['grass']['median_source_linear']);tint=target_median/scan
assert .07<target_median[0]<.095 and .04<target_median[2]<.075
O={'baseline_cp62':'e60c64cefdcea9f20733cf806e28546c849a3322','audit_cp63':'1cc8e5645313ae8ae19823e313e85d418f1ad815','terrain_name':'IGN terrain, 25 m grid, ground datum at tower','candidate_ring_sc_m':ring,'exclusion_center_sc_m':center,'exclusion_radius_m':radius,'plan_region_area_m2':region.area,'whole_frozen_source_faces':{str(i):v for i,v in whole.items()},'target_audited_faces':len(target),'whole_audited_faces':len(whole),'all_frozen_rays':n,'bright_control_face_ids':sorted(controls),'source_epochs':E,'source_relative_color_diagnostic':summary,'scan_median_linear':scan.tolist(),'candidate_relative_tint':tint.tolist(),'candidate_median_linear':target_median.tolist(),'source_material':'Poly Haven leafy_grass CC0 Charlotte Baglioni, 2m physical UV, existing roughness and normal, training source relative color proxy only','limits':'Three actual epochs support lawn class, muted recent held color. Region conservatively traced visual interior not surveyed boundary. Whole original triangles only; no changes to grade, basin, water or left ambiguous patch. No ortho source pixel embedded. Color is relative nonradiometric source evidence, not absolute calibrated reflectance.'}
(D/'distal_lawn_cp64.json').write_text(json.dumps(O,indent=2)+'\n');print({k:v for k,v in O.items()if k not in ('whole_frozen_source_faces','bright_control_face_ids','source_epochs','source_relative_color_diagnostic')})
