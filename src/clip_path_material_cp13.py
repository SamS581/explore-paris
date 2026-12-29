"""Exact source-mapped garden asphalt boundary clipping on accepted ground.
Only subdivides existing planar terrain faces; no source height change."""
import pathlib,json,gzip
import numpy as np
from shapely.geometry import Polygon,LineString,box
from shapely.ops import unary_union,triangulate
import shapely
ROOT=pathlib.Path(__file__).resolve().parents[1]
p=ROOT/'data/osm_extract_odbl.json';G=json.load(open(p))if p.exists()else json.load(gzip.open(str(p)+'.gz','rt'))
paths=[r for r in G['roads']if r['source']in ('way/25831359','way/472119301')and r['surface']=='asphalt']
assert len(paths)==2
path_poly=unary_union([LineString(r['path_m']).buffer(r['width_m']/2,cap_style=2,join_style=2)for r in paths])
M=np.load(ROOT/'data/lidar_joined_ground_cp8.npz');V=M['vertices'].astype(float);F=np.vstack([M['faces'],np.load(ROOT/'data/adaptive_ground_gap_faces_cp9.npz')['faces']]);Q=V[F]
# Restrict expensive polygon queries to path bbox intersection.
bounds=path_poly.bounds
mask=(Q[:,:,0].max(1)>=bounds[0])&(Q[:,:,0].min(1)<=bounds[2])&(Q[:,:,1].max(1)>=bounds[1])&(Q[:,:,1].min(1)<=bounds[3])
ids=np.flatnonzero(mask);polys=shapely.polygons(Q[ids,:,:2]);hits=shapely.intersects(polys,path_poly)
ids=ids[hits];polys=polys[hits];whole=shapely.covered_by(polys,path_poly)
inside_ids=ids[whole];cut_ids=ids[~whole];cutpolys=polys[~whole]
vertices=[];faces=[];inside_flags=[];splits=[];area_old=0.;area_new=0.;exact_asphalt_area=0.;new_asphalt_area=0.;maxzerr=0.;failures=[]
# Original inside triangle unchanged; cut boundary triangles into exact planar
# pieces. Shapely polygons in meter world coordinates. Original plane z from
# three source vertices via barycentric interpolation, never reshaped.
for fi,P0 in zip(cut_ids,cutpolys):
 q=Q[fi];xy=q[:,:2];det=np.linalg.det(np.column_stack([xy,np.ones(3)]))
 if abs(det)<1e-9:failures.append({'face':int(fi),'why':'degenerate'});continue
 coef=np.linalg.solve(np.column_stack([xy,np.ones(3)]),q[:,2])
 geom=[(P0.intersection(path_poly),True),(P0.difference(path_poly),False)]
 local=[];local_area=0.;asphalt=0.
 for obj,inside in geom:
  if obj.is_empty:continue
  parts=list(obj.geoms)if obj.geom_type in ('MultiPolygon','GeometryCollection')else [obj]
  for part in parts:
   if part.geom_type!='Polygon' or part.area<1e-9:continue
   for tri in triangulate(part):
    # Tolerate subnanometer rounding on exact intersection boundary only.
    if not part.buffer(1e-8).covers(tri)or tri.area<1e-9:continue
    xy0=np.array(tri.exterior.coords)[:3];zz=np.column_stack([xy0,np.ones(3)])@coef
    local.append((np.column_stack([xy0,zz]),inside));local_area+=tri.area;asphalt+=tri.area if inside else 0
 target=P0.intersection(path_poly).area
 if abs(local_area-P0.area)>max(1e-6,P0.area*1e-5) or abs(asphalt-target)>max(1e-6,P0.area*1e-5):
  failures.append({'face':int(fi),'why':'area_conservation','area_error_m2':float(local_area-P0.area)});continue
 splits.append(int(fi));area_old+=P0.area;area_new+=local_area;exact_asphalt_area+=target;new_asphalt_area+=asphalt
 for q0,inside in local:
  k=len(vertices);vertices.extend(q0.tolist());faces.append([k,k+1,k+2]);inside_flags.append(inside)
  # Actual z represented in float32 Blender mesh after write.
  zf=q0.astype(np.float32).astype(float);pred=np.column_stack([zf[:,:2],np.ones(3)])@coef
  maxzerr=max(maxzerr,float(np.max(abs(zf[:,2]-pred))))
proof={'source_mapped_paths':[{'source':r['source'],'surface':r['surface'],'width_m':r['width_m'],'width_basis':r['width_basis']}for r in paths],
 'original_ground_faces':len(F),'whole_inside_original_faces':len(inside_ids),'candidate_boundary_faces':len(cut_ids),'accepted_exact_split_faces':len(splits),'failed_split_examples':failures[:10],'failed_split_count':len(failures),'split_generated_faces':len(faces),'split_original_projected_area_m2':area_old,'split_generated_projected_area_m2':area_new,'area_conservation_abs_m2':abs(area_old-area_new),'exact_path_boundary_area_m2':exact_asphalt_area,'split_asphalt_area_m2':new_asphalt_area,'path_area_conservation_abs_m2':abs(exact_asphalt_area-new_asphalt_area),'max_vertex_z_roundoff_m':maxzerr,'whole_source_path_area_m2':float(path_poly.area),'limits':'Exact clipping of source-mapped centerline buffer (width as OSM or inferred default), not exact surveyed asphalt edge. Subdivision preserves existing planar source terrain and applies material only; no gap or shape reconstruction.'}
assert len(splits)>100 and len(failures)<20 and proof['area_conservation_abs_m2']<.01 and proof['path_area_conservation_abs_m2']<.01 and maxzerr<.003
np.savez_compressed(ROOT/'data/path_material_exact_cp13.npz',replace_face_indices=np.array(splits,dtype=np.int32),whole_inside_indices=np.array(inside_ids,dtype=np.int32),new_vertices=np.array(vertices,dtype=np.float32),new_faces=np.array(faces,dtype=np.int32),new_inside_flags=np.array(inside_flags,dtype=bool))
(ROOT/'proof/path_material_clip_cp13.json').write_text(json.dumps(proof,indent=2)+'\n')
print(json.dumps(proof,indent=2))
