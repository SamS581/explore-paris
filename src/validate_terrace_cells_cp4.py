"""Lightweight geometry test on full measured 2m source grid; no Blender."""
import math,json
from terrace_cells_cp4 import *
G=GRADE;ns,nt=G['ns'],G['nt'];d=G['step_m']
v=[(*T.xy(G['station0_m']+i*d,G['cross0_m']+j*d),G['z_m'][j*ns+i]-T.DATUM)for j in range(nt)for i in range(ns)]
f=[]
for j in range(nt-1):
 for i in range(ns-1):
  k=j*ns+i;f.extend([(k,k+1,k+ns+1),(k,k+ns+1,k+ns)])
def ground(x,y):return source_dense((x,y),T.ground_detail((x,y),0))
changes=adjust_stairs();cells,walls=build_cells(ground)
vv,ff,a=grade_faces(v,f,cells)
orig=sum(area([v[i]for i in q])for q in f);final=sum(area([vv[i]for i in q])for q in ff)
assert abs(orig-final)<.001
assert len(PLANES)==4 and len(walls)==52 and len(changes)==7
assert abs(a['coverage_by_cell_m2']['lower_apron_candidate']-1527.5)<.001
result={'basis':'Actual measured 2m source grid tested outside Blender; no stair rectangle cut in this separate area-conservation test; no actual visual render claim','original_planar_area_m2':orig,'regraded_planar_area_m2':final,'area_difference_m2':abs(orig-final),'mesh_vertices':len(vv),'mesh_triangles':len(ff),'selected_plane_count':len(PLANES),'wall_candidate_segments':len(walls),'stair_endpoint_adjustments':changes,**a}
(ROOT/'proof/terrace_grade_source_mesh_cp4.json').write_text(json.dumps(result,indent=2)+'\n')
print('PASS full source-grid planar coverage preserved:',round(final,6),'m²; inferred apron',round(a['coverage_by_cell_m2']['lower_apron_candidate'],2),'m²; 52 wall candidates.')
