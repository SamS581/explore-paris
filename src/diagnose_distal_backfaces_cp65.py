"""Exact offline geometric normal vs view audit using CP63 actual ray hits."""
import gzip,json,pathlib,numpy as np,hashlib
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof';p=F/'distal_exterior_identity_cp63.json.gz';J=json.load(gzip.open(p,'rt'));sun=np.array(J['source_sun']);rows=[]
for k,c in J['cameras'].items():
 for l in sorted(set(r['label']for r in c['records'])):
  rs=[r for r in c['records']if r['label']==l and r['actual_first']['object'].startswith('IGN terrain')]
  N=np.array([r['actual_first']['normal']for r in rs]);W=np.array([r['direction']for r in rs]);V=np.array([r['actual_first']['vertices_world_m']for r in rs]);cross=np.cross(V[:,1]-V[:,0],V[:,2]-V[:,0]);cross/=np.linalg.norm(cross,axis=-1)[:,None];agreement=(N*cross).sum(1)
  view=-(N*W).sum(1);s=N@sun
  assert np.min(agreement)>1-1e-6
  if rs[0]['control']:assert np.min(view)>0
  else:assert np.max(view)<0
  rows.append({'camera':k,'roi':l,'control':rs[0]['control'],'terrain_samples':len(rs),'source_triangle_winding_agreement_min':float(agreement.min()),'view_facing_cosine_min_median_max':np.quantile(view,[0,.5,1]).tolist(),'sun_incidence_cosine_min_median_max':np.quantile(s,[0,.5,1]).tolist(),'backface_count':int((view<0).sum()),'sun_open_count':sum(r['sun_obstruction']is None for r in rs)})
result={'source_audit_sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'summary':rows,'terrain_dark_backfaces':sum(r['backface_count']for r in rows if not r['control']),'terrain_control_frontfaces':sum(r['terrain_samples']-r['backface_count']for r in rows if r['control']),'limits':'Exact geometric winding and camera rays. Correctly upward-wound source faces are view-backfacing, so holes or unmodeled near occlusion permit underside visibility. Does not establish shape of missing foreground support or current absolute material reflectance. No normal flip, geometry or illumination edit.'}
assert result['terrain_dark_backfaces']==393 and result['terrain_control_frontfaces']==512
(F/'distal_backface_diagnosis_cp65.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
