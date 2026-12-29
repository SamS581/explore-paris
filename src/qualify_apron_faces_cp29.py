"""Exact planar source-face qualification of CP29 material-only candidate.
No partial triangle semantics: require whole projected source triangle to be
inside one documentary region, excluding plan pedestals and basin buffers."""
import json,pathlib,numpy as np
from shapely.geometry import Polygon
from shapely.ops import unary_union
from shapely.prepared import prep
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';P=R/'proof'
a=np.load(D/'lidar_joined_ground_cp8.npz');v=a['vertices'];f=np.vstack([a['faces'],np.load(D/'adaptive_ground_gap_faces_cp9.npz')['faces']])
C=np.load(D/'path_material_exact_cp13.npz');W=np.load(D/'path_material_exact_welded_cp20.npz');keep=np.ones(len(f),bool);keep[C['replace_face_indices']]=False
f=np.vstack([f[keep],W['new_faces']]);v=np.vstack([v,W['vertices_new']]).astype(float)
S=json.load(open(P/'apron_mineral_mask_cp29.json'));A=json.load(open(P/'scene_audit_cp25.json'));assert len(f)==A['measured_patch']['source_mesh_triangles']
regions={r['name']:unary_union([Polygon(q['outer'],q['holes'])for q in r['rings_xy_m']])for r in S['regions']}
tri=v[f];z=tri[:,:,2];norm=np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0]);slope=np.degrees(np.arctan2(np.linalg.norm(norm[:,:2],axis=1),abs(norm[:,2])));bmin=tri[:,:,:2].min(1);bmax=tri[:,:,:2].max(1)
qual={}
for name,p in regions.items():
 qmin=np.array(p.bounds[:2]);qmax=np.array(p.bounds[2:]);m=(z.min(1)>=10.15)&(z.max(1)<12.25)&(slope<=42)&np.all(bmin>=qmin,1)&np.all(bmax<=qmax,1)
 pp=prep(p);ix=[];area=0
 for i in np.flatnonzero(m):
  polygon=Polygon(tri[i,:,:2])
  if polygon.is_valid and polygon.area>1e-8 and pp.covers(polygon):ix.append(int(i));area+=polygon.area
 qual[name]={'source_relative_face_indices':ix,'whole_triangles_eligible':len(ix),'planar_area_m2':area}
 assert len(ix)>0
A2=json.load(open(P/'foreground_actual_identity_cp28.json'));start=A2['source_face_start'];flat=set(i for q in qual.values()for i in q['source_relative_face_indices'])
j={'source_face_count':len(f),'source_face_start_cp25':start,'regions':qual,'whole_triangles_eligible':len(flat),'actual_predeclared_cp25_ortho_ray_coverage':sum(bool(r['first']) and 'ORTHO' in (r['first']['material']or '') and (r['first']['face']-start)in flat and r['first']['source_geometry_class'].startswith('source-derived')for r in A2['records']),'limits':'Exact projected triangle coverage of conservative documentary material-region polygons; actual material index0 source terrain only reassigned by Blender. No topology edits, no precise paving identity claim.'}
(P/'apron_material_eligible_faces_cp29.json').write_text(json.dumps(j,indent=2)+'\n')
print({k:{x:y for x,y in q.items()if x!='source_relative_face_indices'}for k,q in qual.items()});print(j['whole_triangles_eligible'],j['actual_predeclared_cp25_ortho_ray_coverage'])
