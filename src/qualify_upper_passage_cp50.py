"""CP50 whole-source-triangle material qualification for CP49 failed wide.
No shader-coordinate dependence, no geometry edits, exact source coordinates.
Only upper existing source geometry, not lower coarse ground or distant hits.
"""
from pathlib import Path
import numpy as np,json,gzip
import terrace_cp2 as T
R=Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
M=np.load(D/'lidar_joined_ground_cp8.npz');V=M['vertices'];F0=np.vstack([M['faces'],np.load(D/'adaptive_ground_gap_faces_cp9.npz')['faces']]);C=np.load(D/'path_material_exact_cp13.npz');W=np.load(D/'path_material_exact_welded_cp20.npz');keep=np.ones(len(F0),bool);keep[C['replace_face_indices']]=False
V=np.vstack([V,W['vertices_new']]);F0=np.vstack([F0[keep],W['new_faces']]);R0=np.load(D/'two_terraces_cut_cp41.npz');keep=np.ones(len(F0),bool);keep[R0['removed_face_indices']]=False
F0=np.vstack([F0[keep],R0['new_faces'],R0['apron_faces']+len(V)+len(R0['new_vertices'])]);V=np.vstack([V,R0['new_vertices'],R0['apron_vertices']]);assert len(V)==157608 and len(F0)==304193
Q=json.load(open(D/'low_gap_material_masks_cp49.json'))['regions'][2];tri=V[F0];sc=(tri[:,:,:2]-T.A)@np.array([T.U,T.V]).T;z=tri[:,:,2];norm=np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0]);ln=np.linalg.norm(norm,axis=1)
source=(sc[:,:,0].min(1)>=Q['s'][0])&(sc[:,:,0].max(1)<=Q['s'][1])&(sc[:,:,1].min(1)>=Q['c'][0])&(sc[:,:,1].max(1)<=Q['c'][1])&(z.min(1)>=Q['z'][0])&(z.max(1)<=Q['z'][1])&(abs(norm[:,2])>.85*ln)&(ln>1e-8)
idx=np.flatnonzero(source);J=json.load(gzip.open(F/'low_gap_actual_identity_cp48.json.gz','rt'));qualified=set(int(i)for i in idx)
# Recover exact source offset by matching source triangle vertices from actual
# previous scene. Validate every audited selected source hit independently.
offsets=[];selected=[]
for k,cam in J['cameras'].items():
 for r in cam['records']:
  a=r['actual_first']
  if not a or 'ORTHO'not in a['material']:continue
  if not Q['s'][0]<=T.station(a['hit_m'][:2])[0]<=Q['s'][1] or not Q['c'][0]<=T.station(a['hit_m'][:2])[1]<=Q['c'][1]:continue
  vv=np.array(a['vertices_m']);p=int(a['face'])-62564
  if not 0<=p<len(F0):continue
  assert np.max(abs(tri[p]-vv))<1e-4
  offsets.append(int(a['face'])-p)
  if p in qualified:
   assert not r['control'];selected.append({'camera':k,'pixel_xy':r['pixel_xy'],'label':r['label'],'source_face_relative':p,'actual_face':a['face']})
assert len(offsets)>100 and set(offsets)=={62564} and len(selected)>=115
o={'source_region':Q,'source_count':len(F0),'exact_source_start_in_cp42_47':62564,'source_relative_face_ids':idx.tolist(),'source_face_count_qualified':len(idx),'source_candidate_projected_area_m2':float(abs(norm[idx,2]).sum()/2),'source_candidate_3d_area_m2':float(ln[idx].sum()/2),'actual_matching_source_face_checks':len(offsets),'actual_selected_rays':selected,'actual_selected_dark':len(selected),'actual_selected_controls':0,'material':'existing neighboring Stone paving approximation (Poly Haven pavement_01 CC0 generic scan, 1.5m World UV). Only source-qualified whole triangle and material index0 reassign; no lower coarse triangles, no new geometry, no direct claim exact stone identity.','limits':'CP49 world mask did not modify intended actual wide pixels; no causal diagnosis confirmed. CP50 bypasses shader mask and checks exact source face assignment. Region conservative internal source-supported local mineral passage, not surveyed material boundaries.'}
(D/'upper_passage_material_cp50.json').write_text(json.dumps(o,indent=2)+'\n');print({k:v for k,v in o.items()if k not in ['source_relative_face_ids','actual_selected_rays','source_region']})
