"""Deduplicate neighboring near-parallel source boundary candidates, avoiding
coincident inferred walls. Independent official numeric labels are untouched."""
import numpy as np,json,pathlib
ROOT=pathlib.Path(__file__).resolve().parents[1];F=ROOT/'proof'
j=json.load(open(F/'survey_retaining_grade_fit_cp16.json'))
sel=[]
# held lidar scores used explicitly for candidate ranking, not unbiased
# final validation. Separate external survey labels remain independent.
for q in sorted(j['records'],key=lambda q:sum(s['held_abs_median_m']for s in q['side_metrics'])):
 a,b=np.array(q['start_xy']),np.array(q['end_xy']);u=(b-a)/3;m=(a+b)/2
 duplicate=False
 for p in sel:
  c,d=np.array(p['start_xy']),np.array(p['end_xy']);v=(d-c)/3;n=(c+d)/2;delta=n-m
  if abs(u@v)>.98 and abs(delta@u)<1.7 and abs(u[0]*delta[1]-u[1]*delta[0])<.8:
   duplicate=True;break
 if not duplicate:sel.append(q)
errs=[v for q in sel for s in q['independent_survey_labels'] for v in s['all_abs_errors_m']]
r={'qualified_segments_before_duplicate_selection':len(j['records']),'retained_distinct_segments':len(sel),'length_m_sum':len(sel)*3,'source_side_held_medians_m':float(np.median([s['held_abs_median_m']for q in sel for s in q['side_metrics']])),'independent_numeric_survey_label_count':len(errs),'independent_label_abs_errors_m':errs,'records':sel,'limits':'Selected supported plan line and two-sided grade discontinuity only; no observed wall face. Parallel edges are deduplicated; source location of remaining face is approximate width choice, vertical surface modeled. Overlap against CP12 existing wall required before build.'}
(F/'survey_retaining_candidates_cp16.json').write_text(json.dumps(r,indent=2)+'\n')
print(json.dumps({k:v for k,v in r.items()if k!='records'},indent=2))
