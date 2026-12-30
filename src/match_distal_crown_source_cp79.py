"""CP79 selected CP71 actual synthetic crown source association.
Actual first-hit component only, then independent municipal/OSM mutual match.
Preserve existing CP5 measured crowns, CP15 yews, CP31/34 selected replacements.
No source claim for unmatched or ambiguous components.
"""
import pathlib,json,gzip,collections,numpy as np
from scipy.spatial import cKDTree
from acquire_terrain import to_xy
from PIL import Image
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
A=json.load(gzip.open(F/'distal_crown_identity_cp79.json.gz'));O=json.load(gzip.open(D/'osm_extract_odbl.json.gz'))['trees'];P=np.array([r['xy_m']for r in O]);OT=cKDTree(P)
I=json.load(gzip.open(D/'paris_tree_inventory_cp5_odbl.json.gz'))['records'];M=[r for r in I if r.get('geo_point_2d') and 3<=(r.get('hauteurenm')or 0)<=45 and 15<=(r.get('circonferenceencm')or 0)<=800];MP=np.array([to_xy(r['geo_point_2d']['lon'],r['geo_point_2d']['lat'])for r in M]);MT=cKDTree(MP)
excluded_osm={r['source']for r in json.load(open(D/'mapped_fountain_yews_cp15.json'))['trees']}
excluded_municipal={r['idbase']for r in json.load(gzip.open(D/'measured_vegetation_pilot_cp5.json.gz'))['trees']}
for path,k in [(F/'plane_context_selection_cp31.json','records'),(F/'actual_crown_association_cp33.json','selected')]:
 for q in json.load(open(path))[k]:
  if q.get('osm_id'):excluded_osm.add(q['osm_id'])
  if q.get('municipal_id'):excluded_municipal.add(q['municipal_id'])
sources=[]
for p in ['lidar_trocadero_crop_cp5_05m_open.npz','lidar_fountain_crop_cp8_05m_open.npz','lidar_distal_exterior_cp65_05m_open.npz']:
 d=np.load(D/p);v=d['local_xyz_m'].astype(float);sources.append((p,v[d['classification']==5],v[d['classification']==2]))
ortho=json.load(open(D/'ortho_ign_meta.json'));im=np.asarray(Image.open(D/'ortho_ign_open.jpg').convert('RGB'),float);H,W=im.shape[:2];x0,y0,x1,y1=ortho['bounds_xy_m']
obs=collections.defaultdict(list);count=collections.Counter();seen=set()
for r in A['records']:
 h=r['first'];c=h.get('connected_component')if h else None
 if not h or not h['object'].startswith('leaf')or not c or not c.get('component_center_m'):continue
 xy=np.array(c['component_center_m'][:2]);d,i=OT.query(xy,k=2);q=O[i[0]]
 if d[0]>2.6 or d[1]-d[0]<.5:continue
 k=(q['source'],h['object'],tuple(c['component_center_m']));count[q['source']]+=1
 if k not in seen:seen.add(k);obs[q['source']].append({'actual_object':h['object'],'component_center_m':c['component_center_m'],'component_bounds_m':c['component_bounds_m'],'component_extent_m':c['component_extent_m'],'component_vertices':c['vertex_count'],'component_to_osm_m':float(d[0]),'next_osm_margin_m':float(d[1]-d[0])})
sel=[];rejected=[]
for j,q in enumerate(O):
 if q['source'] not in obs:continue
 xy=P[j];d,i=MT.query(xy,k=2);m=M[i[0]];back=OT.query(MP[i[0]],k=2);height=m['hauteurenm'];circ=m['circonferenceencm'];reason=[];hits=count[q['source']]
 if q['source'] in excluded_osm or m['idbase'] in excluded_municipal:reason.append('already source-replaced or measured')
 if d[0]>=2 or d[1]-d[0]<=.5 or back[1][0]!=j or back[0][1]-back[0][0]<=.5:reason.append('ambiguous municipal/OSM identity')
 if hits<3:reason.append('too few actual visible synthetic hits')
 if m['genre']not in ('Platanus','Aesculus','Tilia','Styphnolobium','Acer','Prunus','Paulownia','Quercus','Carpinus','Fagus','Celtis'):reason.append('unsupported broadleaf analogue')
 if q.get('height_basis')=='OSM height'and(abs(height-q['height_m'])>4 or not .5<height/q['height_m']<2):reason.append('source height conflict')
 x,y=MP[i[0]];r0=max(1.2,min(3.5,height*.22));u,v=np.meshgrid(np.arange(x-r0,x+r0,.5),np.arange(y-r0,y+r0,.5));uv=np.c_[u.ravel(),v.ravel()];uv=uv[np.linalg.norm(uv-[x,y],axis=1)<=r0];ix=((uv[:,0]-x0)/(x1-x0)*W).astype(int);iy=((y1-uv[:,1])/(y1-y0)*H).astype(int);valid=(ix>=0)&(ix<W)&(iy>=0)&(iy<H);co=im[iy[valid],ix[valid]];green=float(np.mean((co[:,1]>co[:,0]*1.05)&(co[:,1]>co[:,2]*1.06)))if len(co)else 0.
 if green<.18:reason.append('coarse aerial crown context insufficient')
 rec={'osm_id':q['source'],'osm_xy_m':xy.tolist(),'municipal_id':m['idbase'],'municipal_xy_m':MP[i[0]].tolist(),'municipal_osm_position_delta_m':float(d[0]),'source_genus':m['genre'],'source_species':m.get('espece'),'source_height_m':height,'source_circumference_cm':circ,'old_height_m':q['height_m'],'old_height_basis':q.get('height_basis'),'actual_visible_hit_count':hits,'actual_components':obs[q['source']],'aerial_green_fraction_diagnostic':green,'source_lidar_crown_diagnostic':[]}
 for name,V,G in sources:
  if len(G)==0 or len(V)==0:continue
  dg=np.linalg.norm(G[:,:2]-MP[i[0]],axis=1);ig=np.argsort(dg)[:8]
  if dg[ig[0]]>.75:continue
  z=float(np.median(G[ig,2]));lim=min(8,max(1.5,height*.47));dV=np.linalg.norm(V[:,:2]-MP[i[0]],axis=1);cand=np.flatnonzero((dV<lim)&(V[:,2]>z+.7)&(V[:,2]<z+height*1.5));vv=V[cand]
  if not len(vv):continue
  dn,ni=MT.query(vv[:,:2],k=2);vv=vv[(ni[:,0]==i[0])&(dn[:,1]-dn[:,0]>.25)]
  cells=np.floor(vv[:,:2]/.7).astype(int);hld=(cells[:,0]+3*cells[:,1])%4==0;t=vv[~hld];hh=vv[hld];q0={'source_archive':name,'source_ground_z_m':z,'ground_nearest_m':float(dg[ig[0]]),'train_count':len(t),'held_count':len(hh),'qualified':False}
  if len(t)>=22 and len(hh)>=8:
   lo,hi=np.quantile(t,[.05,.95],axis=0);c=(lo+hi)/2;r=(hi-lo)/2;top=float(np.quantile(t[:,2],.98)-z);err=np.linalg.norm(np.maximum(abs(hh-c)-r,0),axis=1);frac=float(np.mean(err<.65))
   q0.update({'source_canopy_bounds_m':[lo.tolist(),hi.tolist()],'source_canopy_above_ground_m':top,'source_held_065m_envelope_fraction':frac,'source_held_envelope_error_p90_m':float(np.quantile(err,.9)),'qualified':bool(.45*height<=top<=1.5*height and min(r[:2])>=.4 and np.linalg.norm(c[:2]-MP[i[0]])<=lim*.85 and frac>=.85)})
  rec['source_lidar_crown_diagnostic'].append(q0)
 if reason:rejected.append({**rec,'rejections':reason})
 else:sel.append(rec)
sel.sort(key=lambda q:q['actual_visible_hit_count'],reverse=True);O={'source_actual_samples':A['sample_count'],'qualified_visible_source_trees':sel,'rejected':rejected,'limits':'Actual disconnected synthetic leaf components matched to unique OSM tree; mutual municipal+OSM positions, municipal genus/height/circumference, coarse aerial vegetation, and optional independently held LiDAR canopy where qualified. No exact canopy shape claim absent source. No new geometry/render. Existing measured, yew, CP31 and CP34 qualified replacements excluded. Actual object component matching requires exact visual removal identity in any future candidate.'}
(F/'distal_crown_source_association_cp79.json').write_text(json.dumps(O,separators=(',',':'))+'\n');print('qualified',len(sel),'rejected',len(rejected));print([(q['municipal_id'],q['source_genus'],q['source_height_m'],q['actual_visible_hit_count'],sum(x['qualified']for x in q['source_lidar_crown_diagnostic']))for q in sel])
