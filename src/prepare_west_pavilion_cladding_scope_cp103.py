"""CP103 exact source face scope and representative metric course scale.
Native CP102 actual face records prove existing geometry; no mesh mutation.
Source-panel rhythm is separately documentary qualified, not surveyed seams.
"""
import pathlib,json,gzip,hashlib,collections,numpy as np
R=pathlib.Path(__file__).resolve().parents[1];D=R/'data';F=R/'proof'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
a=F/'west_pavilion_native_identity_cp102.json.gz';b=F/'west_pavilion_panel_rhythm_source_cp103.json';c=D/'left_palace_mns_tier_fit_cp91.json';d=D/'west_pavilion_aperture_source_controls_cp101.json'
assert sha(a)=='a4086ac6e780db7dc442d01157cc05207d6e33491f0bd71ff4c040b8a44a4c06' and sha(b)=='4acfc5d4cc4b5a74d56b7d54f0ec256d4cf3e3fc5b4835298a2cdf4d1fa03560' and sha(c)=='1925a80e59b14163f6148675850759c0d86b34fc4134f58793c28383ce876b68'
J=json.load(gzip.open(a));S=json.load(open(b));P=np.array(json.load(open(c))['source_polygon_world_xy_m']);Q=json.load(open(d));assert S['source_panel_rhythm_gate'] and J['source_plan_screen_relevance_gate']
FACES=[]
for r in J['actual_face_exact_records']:
 if r['object']!='palace_stone' or r['material']!='Pale weathered ashlar, original generic limestone':continue
 v=np.array(r['world_vertices_m']);xy=v[:,:2]
 if np.ptp(v[:,2])<.1:continue
 for k in range(67,98):
  p,q=P[k:k+2];vec=q-p;t=(xy-p)@vec/np.dot(vec,vec);closest=p+t[:,None]*vec;res=float(np.max(np.linalg.norm(xy-closest,axis=1)))
  if res<.003 and np.min(t)>=-.0008 and np.max(t)<=1.0008 and np.ptp(t)>.001:
   FACES.append({**r,'source_plan_segment':k,'source_plan_edge_xy_m':[p.tolist(),q.tolist()],'maximum_source_plan_xy_residual_m':res});break
ids={f['face']for f in FACES};assert len(FACES)==len(ids)==39 and len({r['source_plan_segment']for r in FACES})==19
screen=collections.Counter((r['camera'],r['region'])for r in J['actual_screen_rows']if r['actual']and r['actual']['object']=='palace_stone'and r['actual']['face']in ids)
assert screen[('fixed','facade')]==196 and screen[('translated','facade')]==247
# Scale ratio from source direct image vertical course/aperture extent
# and existing actual seven aperture modeled height, not surveyed joint scale.
ref=np.array(Q['views'][1]['approx_manual_opening_corners_tl_tr_br_bl'],float);top=float(np.median(ref[:,:2,1]));bottom=float(np.median(ref[:,2:,1]));assert bottom-top>230
native=[]
for r in J['actual_face_exact_records']:
 if r['object']=='window'and 10918<=r['face']<=10924:
  v=np.array(r['world_vertices_m']);native.append({'face':r['face'],'sill_z_m':float(v[:,2].min()),'lintel_z_m':float(v[:,2].max()),'actual_height_m':float(np.ptp(v[:,2]))})
assert len(native)==7
height=float(np.median([r['actual_height_m']for r in native]));lintel=float(np.median([r['lintel_z_m']for r in native]))
m_per_px=height/(bottom-top);pt=S['source_manual_pier_trace_top_bottom_px'][0];top_pier=float(np.median([r[0][1]for r in pt]));bottom_pier=float(np.median([r[1][1]for r in pt]));pixels=bottom_pier-top_pier
period_px=S['source_training_period_fraction_pier_height']*pixels;course=period_px*m_per_px
phase=top_pier+S['source_training_phase_fraction']*pixels
first_below=phase+np.ceil((top-phase)/period_px)*period_px;anchor=lintel-(first_below-top)*m_per_px
assert 1.4<course<1.9 and 44<anchor<46.32
O={'source_CP102_native_sha256':sha(a),'source_CP103_panel_rhythm_sha256':sha(b),'source_CP91_polygon_sha256':sha(c),'exact_face_scope':sorted(FACES,key=lambda r:r['face']),'source_scope_count':len(FACES),'source_scope_segment_count':19,'actual_screen_face_scope_counts':dict(fixed=196,translated=247),'actual_native_aperture_metric_scale_refs':native,'source_aperture_height_px':bottom-top,'source_pier_visible_height_px':pixels,'source_training_course_period_px':period_px,'representative_metric_course_height_m':course,'representative_phase_anchor_z_m':anchor,'original_material_rules':{'panel_factor_min_max':[.85,1.10],'joint_width_m':.012,'joint_recess_bump_distance_m':.004,'joint_color_factor':.88,'joint_bump_strength':.8,'same_horizontal_phase_all_faces':True,'segment_specific_panel_seed':True,'geometry_and_all_noneligible_faces_unchanged':True},'limits':'Metric scale maps independently qualified relative documentary course spacing to existing native modeled aperture heights. Not measured physical joint width/depth, exact stone material or individual course position. Recessed-joint width/depth original restrained inference, broad course color variation source analogue not source photo color. Exactly 39 currently observed source-qualified faces over 19 mapped plan segments; unobserved others unchanged.'}
(D/'west_pavilion_cladding_face_scope_cp103.json').write_text(json.dumps(O,indent=2)+'\n')
print('CP103 exact observed face scope PASS',len(FACES),19,'screen',screen,'metric course',course,'inferred anchor',anchor,'native aperture median height',height)
