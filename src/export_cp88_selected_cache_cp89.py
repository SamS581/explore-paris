"""Optional exact CP88 selected scene cache export after all existing gates.
Owner-only .blend backup; public-safe semantic context contains only project
source geometry/probes and hashes, no account identifier or private link.
"""
import pathlib,json,hashlib
from mathutils import Vector
def export_cache(G,poses):
 import bpy
 R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof';D=R/'data';S=bpy.context.scene
 expected='54c399e55571c5084d0a85049125a3bde0b8c802b23a7ce5d3c859fa8a951570'
 audit=F/'scene_audit_distal_basin_cp88.json';actual=hashlib.sha256(audit.read_bytes()).hexdigest();assert actual==expected
 Q=json.load(open(audit));assert Q['actual_tree_count']==21 and Q['actual_total_card_count']==14015 and Q['actual_692_nonfoliage_controls']==692 and Q['actual_912_foreground_controls']==912 and Q['actual_417_route_and_head']==417 and Q['actual_154_basin']==154 and Q['actual_74_fence']==74 and Q['actual_2_eyes']==2
 assert Q['actual_frozen_809_green_ray_counts']=={'target_old_proxy':247,'target_now_representative':196,'target_reveals_existing_scene':51,'unrelated_unchanged':555,'new_bounded_crown_occlusion':7}
 # Existing CP88 actual proof passed before cache save, and source complete.
 route=[list(p)for p in G['route']];support=G['support'];rp=[support(*p)for p in route];assert len(route)==417
 assert all(bool(a)==bool(b)and(not a or(a[1]==b[1]and abs(a[0]-b[0])<.001))for a,b in zip(rp,G['r0']))
 assert len(G['old912'])==912 and len(G['old692'])==692 and len(G['phys'])==154 and len(G['fence'])==74 and len(G['anchors'])==2
 names=G['G']['G']['G']['support_names'];assert isinstance(names,list)
 cameras={k:{'position_m':v['actual_camera_xyz_m'],'rotation':v['actual_camera_rotation'],'lens_mm':S.camera.data.lens,'exposure':S.view_settings.exposure}for k,v in poses.items()}
 assert (S.camera.matrix_world.translation-Vector(cameras['distal_basin']['position_m'])).length<.001
 frame=S.camera.data.view_frame(scene=S);frame_bounds=[min(q.x/-q.z for q in frame),max(q.x/-q.z for q in frame),min(q.y/-q.z for q in frame),max(q.y/-q.z for q in frame)]
 # Verify the compact cache itself and preserve source ray records for future
 # native gate replays. Do not save modified or pending CP89 geometry.
 blend=F/'paris_pilot_selected_cp88.blend';bpy.ops.wm.save_as_mainfile(filepath=str(blend));assert blend.exists()and blend.stat().st_size>1_000_000
 h=hashlib.sha256()
 with blend.open('rb')as f:
  while True:
   b=f.read(1024*1024)
   if not b:break
   h.update(b)
 ctx={'source_selected_commit':'00d846fd3d4c5ba8db99b455445cedd7426ff442','source_CP88_fixed_semantic_audit_sha256':actual,'serialized_blend_file_name':blend.name,'serialized_blend_bytes':blend.stat().st_size,'serialized_blend_sha256':h.hexdigest(),'source_CP88_exact_controls':{k:Q[k]for k in ('actual_tree_count','actual_total_card_count','actual_692_nonfoliage_controls','actual_912_foreground_controls','actual_417_route_and_head','actual_154_basin','actual_74_fence','actual_2_eyes','actual_frozen_809_green_ray_counts')},'source_route_xy_m':route,'source_support_object_names':names,'actual_route_support':rp,'actual_route_head_first_hits':G['head'],'source_protected_CP912':G['old912'],'source_protected_CP692':G['old692'],'source_protected_CP692_origin_m':G['G']['origin'],'source_basin154':[(list(p),h)for p,h in G['phys']],'source_fence74':[(list(p),h)for p,h in G['fence']],'source_eyes2':[(list(p),h)for p,h in G['anchors']],'source_camera_poses':cameras,'actual_camera_frame_bounds':frame_bounds,'actual_scene_mesh_bindings':{o.name:[o.data.name,len(o.data.vertices),len(o.data.polygons),[m.name for m in o.data.materials]]for o in S.objects if o.type=='MESH'},'limits':'Cache exported immediately after exact CP88 source replay and all original physical gates, before CP89 scan/mutation. Binary checksum verifies this specific serialization, not deterministic Blender serialization across rebuilds. Retain binary owner-only, no public download link or private ID. Future cache consumers must verify binary hash and semantic source audit, then re-run physical/ray/source identity gates.'}
 p=F/'cp88_selected_cache_context_cp89.json';p.write_text(json.dumps(ctx,separators=(',',':'))+'\n');print({'CP88_cache_export':blend.name,'bytes':ctx['serialized_blend_bytes'],'sha256':ctx['serialized_blend_sha256'],'semantic_audit':actual,'context_sha256':hashlib.sha256(p.read_bytes()).hexdigest()},flush=True)
