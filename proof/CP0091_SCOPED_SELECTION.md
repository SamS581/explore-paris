# CP0091: scoped optional left Palais pavilion roof geometry

Selected as an **optional geometry component on this experimental branch**, not a default/main change or claim of lifelike realism. Prior selected optional CP88 scene remains the exact baseline. No roof access, crown/architectural ornament, hidden courtyard plan or use is asserted.

## Grounding and source limits

- IGN LiDAR HD native 0.50 m MNS, Licence Ouverte 2.0, official public WMS Lambert-93 layer, raw Float32. Exact left and right crop files and metadata are archived. The left GeoTIFF embeds incomplete base datum authority; the official service CRS semantics and exact projection parameters were verified without rewriting the source. Right CP40 compatibility on 135 reserved broad roof source points: median absolute 0.0274 m, p90 0.2502 m; upper rim 15-point subgroup fails at 2.236 m, explicitly excluded. These may be the same acquisition, not independent surveys. Local MNS acquisition epoch unknown; surface raster may include temporary objects.
- CP90 original source low-cell count gate rejected and retained. Distinct CP91 protects all 876 observed central cells below the predeclared intermediate elevation threshold, including all 280 below 85 m. These are lower source surfaces, not an independently verified courtyard plan.
- 4,540 intermediate and 1,372 upper native cells (two distinct upper components). Exact mapped building footprint clipping, shared native edges preserved before nonlinear coordinate conversion; both shells closed and manifold. Physical source level fits and exact actual old roof support establish broad geometry. Vertical fascia and generic stone/zinc appearance are bounded modeled inference, not surveyed. 2022 independent documentary view and other attributed historical images corroborate the broad raised pavilion form, not hidden roof details or an exact facade material. No reference pixels embedded.

## Actual matched evidence

- Fixed untouched CP88 baseline `proof/left_palace_fixed_baseline_day_raw_cp91.png` SHA ae1f1a05f57e2892c7f42325d14a39ea7a6152d70f54d3b4ad3ff7ab2020f97e
- Fixed CP91 candidate `proof/left_palace_fixed_candidate_day_raw_cp91.png` SHA fed1815a00f0fbfcc99ee93962c1949951bfc60f436be5fc98666fa0accd0ff7
- Translated untouched CP88 baseline `proof/left_palace_translated_baseline_day_raw_cp91.png` SHA ed4fb162aa25db1ab3632d1e3a9b6b116cc3fc29dd6627a18adc44956297cb74
- Translated CP91 candidate `proof/left_palace_translated_candidate_day_raw_cp91.png` SHA fd1ab5a07e12f34d073f4d06e632854efee90474fe3481e2feed2dc26dfe7883
- Both exact actual 640×360 Cycles 10 samples pairs preserve 239 prior mesh bindings, 417 route/head, 912 and 692 source control rays, 154 basin, 74 fence and two existing eyes, plus all nine new view-body clearance/support probes. Candidate 5,912 actual roof-cell rays, 876 old lower hits unchanged; 160 held target rays, translated intermediate p90 0.1067 m and upper p90 0.0879 m. Held source spatial partition is not independent acquisition. Exact 2 m lateral translated camera at supported 1.65 m eye with unchanged heading/lens/exposure.
- The formerly flat left pavilion now has actual source-supported raised stepping. This persists after moving 2 m, and right/other scene remains visually unchanged. Full frame mean absolute RGB changes 0.153 fixed and 0.152 translated /255; source roof ROI 10.142 and 10.347 /255 respectively. These are change measurements, not photograph accuracy. Roof still pale/schematic, exterior terrain and landscape visibly synthetic; broader realism remains unfinished.

## Reproduce

Use exact selected CP88 cache and proof context, both verified by SHA in `src/render_left_palace_source_solids_cp91_corrected.py`. The private cache must be provided by its authorized owner; no private identifiers included here. Source shell gzip SHA d71d2945e798218ad7f6ae684c0b42caeb48aa1f650c0cec3e16e4ac19e566ee. Corrected recipe verifies exact baseline camera and source SHA, runs original physical controls, and refuses any mismatch. Run baseline then candidate for each camera separately with `--solids-sha`, `--mode baseline|candidate`, `--camera fixed|translated`, `--render` under the existing native Blender workflow. Main remains CP2 and no new route claim.
