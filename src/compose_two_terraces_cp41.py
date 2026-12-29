"""Compose independent disjoint CP36 and CP37+39 source cuts; no double cut.
Both independent actual visual components selected; combined actual gate remains.
"""
import json,pathlib,numpy as np
from shapely.geometry import Polygon
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
a=np.load(D/'pre_event_apron_cut_cp36.npz');b=np.load(D/'east_flank_apron_edge_corrected_cp39.npz')
A=json.load(open(D/'pre_event_apron_cp36.json'));B=json.load(open(D/'east_flank_apron_fit_cp37.json'))
pa,pb=Polygon(A['polygon_xy_m']),Polygon(B['footprint_xy_m'])
assert pa.intersection(pb).area<1e-8 and pa.distance(pb)>0
assert not set(a['removed_face_indices']).intersection(b['removed_face_indices'])
def cat(key):return np.concatenate((a[key],b[key]),axis=0)
newf=np.concatenate([a['new_faces'],b['new_faces']+len(a['new_vertices'])],axis=0)
apronf=np.concatenate([a['apron_faces'],b['apron_faces']+len(a['apron_vertices'])],axis=0)
seamf=np.concatenate([a['transition_faces'],b['transition_faces']+len(a['transition_vertices'])],axis=0)
np.savez_compressed(D/'two_terraces_cut_cp41.npz',removed_face_indices=cat('removed_face_indices'),new_vertices=cat('new_vertices'),new_faces=newf,new_inside_flags=cat('new_inside_flags'),new_original_face_indices=cat('new_original_face_indices'),apron_vertices=cat('apron_vertices'),apron_faces=apronf,transition_vertices=cat('transition_vertices'),transition_faces=seamf,apron_face_source=np.r_[np.zeros(len(a['apron_faces']),int),np.ones(len(b['apron_faces']),int)])
out={'independent_components':['CP36 ordinary central apron','CP37+39 upper east source platform with verified corrected edge'],'base_cp34':'7d9b9c911b29ddab4989cebcbe3eaddb08ed0f63','combined_projected_area_m2':pa.area+pb.area,'source_candidate_distance_m':pa.distance(pb),'shared_original_faces_removed':0,'combined_removed_faces':len(a['removed_face_indices'])+len(b['removed_face_indices']),'combined_new_outside_fragment_faces':len(newf),'combined_model_faces':len(apronf),'combined_boundary_joins':len(seamf),'limits':'Exact disjoint cut composition only, CP35 not included. Both actual scoped components qualified independently; no automatic selection before combined actual visual/physical gates.'}
(F/'two_terraces_compose_cp41.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
