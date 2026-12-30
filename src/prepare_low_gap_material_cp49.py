"""Conservative source-semantic material-only masks from actual CP48 first hits.
Coordinates chosen inside official lower multi-epoch hardscape and upper stone
stair-side passage. Geometry, unverified distant hits and controls untouched.
"""
import pathlib,json,gzip,hashlib,collections
import terrace_cp2 as T
R=pathlib.Path(__file__).resolve().parents[1];F=R/'proof';D=R/'data'
J=json.load(gzip.open(F/'low_gap_actual_identity_cp48.json.gz','rt'))
sources=json.load(open(F/'low_gap_orthos_cp48.json'))['images']+[json.load(open(F/'low_gap_historic_ortho_cp48.json'))]
for x in sources:assert hashlib.sha256((R/'references'/x['file']).read_bytes()).hexdigest()==x['sha256']
regions=[{'name':'lower_local_paved_apron','s':[75.7,82.0],'c':[29.1,35.8],'z':[9.7,11.1],'source':'Current and ordinary 2016–20 IGN aerial show persistent mineral apron under transient objects/shadow; mapped footway approach way/1213647864 and adjacent way/472119301, exact material species unknown.'},{'name':'lower_step_approach_mineral','s':[69.2,74.0],'c':[35.0,41.7],'z':[9.7,11.1],'source':'Current and ordinary 2016–20 IGN aerial show clear mineral approach, mapped footway way/595908354 ending at steps way/595908336; no stair or garden extent change.'},{'name':'upper_stone_flank_passage','s':[8.5,18.7],'c':[19.1,26.0],'z':[13.4,16.7],'source':'Current IGN aerial shows pale continuous hardscape between source walls and actual classified source terrain. Geometry/source wall CP47 preserved, no unsupported far-hit closure.'}]
for q in regions:
 counts=collections.Counter();faces=set();rr=[]
 for v in J['cameras'].values():
  for r in v['records']:
   a=r['actual_first']
   if not a or 'ORTHO'not in a['material']:continue
   s,c=T.station(a['hit_m'][:2]);z=a['hit_m'][2]
   if q['s'][0]<s<q['s'][1] and q['c'][0]<c<q['c'][1] and q['z'][0]<z<q['z'][1] and a['normal'][2]>.85:
    assert not r['control'];counts[r['label']]+=1;faces.add(a['face']);rr.append({'label':r['label'],'pixel_xy':r['pixel_xy'],'source_face':a['face'],'source_hit_stcz':[s,c,z]})
 q['actual_cp48_ortho_qualified_counts']=dict(counts);q['actual_cp48_ortho_face_count']=len(faces);q['actual_cp48_qualified_rays']=rr;q['area_plan_m2']=(q['s'][1]-q['s'][0])*(q['c'][1]-q['c'][0])
assert sum(sum(q['actual_cp48_ortho_qualified_counts'].values())for q in regions)==327
out={'sources':sources,'coordinate_basis':{'A':list(T.A),'U':list(T.U),'V':list(T.V)},'regions':regions,'material':'Existing Poly Haven pavement_01 CC0 generic 1.5m PBR scan, same physically scaled neighboring paving. Source aerial used only as local mineral hardscape classification, not exact material or color. Lower ordinary pavement may be different specific product.','limits':'Conservative internal material mask rectangles, not surveyed material boundaries. Original aerial retained outside masks and on all non-ortho surfaces; mask also bounded in altitude and true normal z>0.85. Zero qualified controls, 327 dark first hits predicted. No height or geometry edits, no claim of fixing distant gaps.'}
(D/'low_gap_material_masks_cp49.json').write_text(json.dumps(out,indent=2)+'\n');print([(q['name'],q['actual_cp48_ortho_qualified_counts'],q['actual_cp48_ortho_face_count'])for q in regions])
