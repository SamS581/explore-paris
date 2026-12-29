"""Prioritize source-backed buildings with meaningful projected extent in
already verified walking cameras. This is projected visibility, not actual
occlusion, historical facade or photographic similarity."""
import json,gzip,pathlib,math
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parents[1]
p=ROOT/'data/osm_extract_odbl.json';G=json.load(open(p))if p.exists()else json.load(gzip.open(str(p)+'.gz','rt'));osm={r['source']:r for r in G['buildings']}
D=json.load(gzip.open(ROOT/'data/context_building_sources_cp14.json.gz','rt'))['records']
CAM=json.load(open(ROOT/'proof/scene_audit_cp10.json'))['camera_checks'];names={'lower_a','fountain_side','trocadero','bridge','tower_approach'}
cams=[q for q in CAM if q['name']in names]
records=[]
for r in D:
 b=osm[r['osm_id']];xy=np.asarray(b['ring_m']);n=len(xy);verts=np.column_stack([np.vstack([xy,xy]),np.r_[np.full(n,r['source_base_rel_m']),np.full(n,r['source_eave_rel_m'])]])
 projections=[]
 for q in cams:
  o=np.asarray(q['position_m']);forward=np.asarray(q['target_m'])-o;forward/=np.linalg.norm(forward);right=np.cross(forward,[0,0,1]);right/=np.linalg.norm(right);up=np.cross(right,forward)
  v=verts-o;depth=v@forward;ok=depth>.1
  if ok.sum()<4:continue
  f=q['lens_mm']/36*640;u=320+f*(v[ok]@right)/depth[ok];vv=180-f*(v[ok]@up)/depth[ok]
  x0,x1=max(0.,u.min()),min(640.,u.max());y0,y1=max(0.,vv.min()),min(360.,vv.max())
  area=max(0.,x1-x0)*max(0.,y1-y0)
  if area<18:continue
  projections.append({'camera':q['name'],'projected_bbox_area_px2':float(area),'min_depth_m':float(depth[ok].min()),'bbox':[float(x0),float(y0),float(x1),float(y1)]})
 if projections:
  score=max(q['projected_bbox_area_px2']for q in projections)
  records.append({'osm_id':r['osm_id'],'score':score,'projected_views':projections})
records.sort(key=lambda r:r['score'],reverse=True)
# Bounded detailed panel budget: source height still available across all 326.
selected=records[:96]
out={'source_buildings':len(D),'candidate_projected_buildings':len(records),'detailed_panel_budget':len(selected),'cameras':sorted(names),'selected':selected,'limits':'Projected bbox at 640x360, no occlusion test; prioritize physically visible-size context only. Actual source floor counts where plausible; window bay spacing and exterior materials remain generic reconstruction, no actual facade photo claim.'}
(ROOT/'data'/'visible_context_cp14.json').write_text(json.dumps(out,indent=2)+'\n')
print('projected',len(records),'detailed',len(selected),'score range',selected[0]['score'],selected[-1]['score'])
print('camera counts',{n:sum(any(p['camera']==n for p in r['projected_views'])for r in selected)for n in names})
