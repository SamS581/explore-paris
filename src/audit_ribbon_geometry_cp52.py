"""Exact lower duplicate paving ribbon geometry/underlying support extraction.
No rendering or geometry edits. Source polygons matched outside Blender later.
"""
import sys,pathlib,json,gzip,runpy,math
from mathutils import Vector
from mathutils.bvhtree import BVHTree
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof';D=R/'data'
sys.argv=[sys.argv[0],'--','--camera','palace_glazing_center'];runpy.run_path(str(R/'src/render_upper_flank_walls_cp47.py'))
import bpy,terrace_cp2 as T
S=bpy.context.scene;dg=bpy.context.evaluated_depsgraph_get();obj=bpy.data.objects['paving'];mesh=obj.data;terrain=bpy.data.objects['IGN terrain, 25 m grid, ground datum at tower']
assert obj.matrix_world.is_identity and terrain.matrix_world.is_identity
Q=json.load(open(D/'low_gap_material_masks_cp49.json'))['regions'][:2]
target={5351,7274,5392};out=[]
# Extract exact polygons intersecting local conservative source masks, including
# other paving faces that could continue the same physical conflict.
for p in mesh.polygons:
 xyz=[list(mesh.vertices[i].co)for i in p.vertices];sc=[T.station(x[:2])for x in xyz]
 z=[q[2]for q in xyz]
 intersects=[r['name']for r in Q if min(x[0]for x in sc)<=r['s'][1]and max(x[0]for x in sc)>=r['s'][0]and min(x[1]for x in sc)<=r['c'][1]and max(x[1]for x in sc)>=r['c'][0]and min(z)<=r['z'][1]+.2 and max(z)>=r['z'][0]-.2]
 if intersects or p.index in target:
  out.append({'face':p.index,'vertices':xyz,'vertex_ids':list(p.vertices),'normal':list(p.normal),'plan_stc':sc,'target_obstructor':p.index in target,'candidate_regions_bbox':intersects})
assert target<=set(x['face']for x in out)
# Existing actual terrain-only downward support rays for the source-bounded
# candidate map. A gap or poor relative grade stays explicit.
samples=[]
for r in Q:
 ss,cc=r['s'],r['c'];step=.25
 for i in range(math.ceil((ss[1]-ss[0])/step)+1):
  s=min(ss[1],ss[0]+i*step)
  for j in range(math.ceil((cc[1]-cc[0])/step)+1):
   c=min(cc[1],cc[0]+j*step);x,y=T.xy(s,c)
   h,loc,n,fi=terrain.ray_cast(Vector((x,y,50)),Vector((0,0,-1)),distance=100)
   if h:
    p=terrain.data.polygons[fi];vs=[list(terrain.data.vertices[k].co)for k in p.vertices]
    samples.append({'name':r['name'],'stc':[s,c],'terrain_hit':list(loc),'terrain_face':fi,'terrain_normal':list(n),'terrain_material':terrain.data.materials[p.material_index].name,'terrain_vertices':vs})
   else:samples.append({'name':r['name'],'stc':[s,c],'terrain_hit':None})
O={'actual_scene':'Exact verified CP47 scene, no CP49/50 material changes','paving_faces_total':len(mesh.polygons),'paving_vertices_total':len(mesh.vertices),'selected_overhead_faces':sorted(target),'candidate_paving_polygons':out,'terrain_support_samples':samples,'source_regions':Q,'limits':'Candidate bounding-box extraction only; exact projected source-clipping and ground support qualification occurs separately. Terrain-only rays exclude paving/other geometry, no claim route clearance or edit.'}
(F/'ribbon_geometry_actual_cp52.json').write_text(json.dumps(O,indent=2)+'\n')
print({'candidate_faces':len(out),'overhead_target_faces':[(x['face'],x['plan_stc'],[z[2]for z in x['vertices']])for x in out if x['target_obstructor']],'support_total':len(samples),'supported':sum(x['terrain_hit']is not None for x in samples)},flush=True)
