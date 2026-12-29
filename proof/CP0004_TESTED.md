# CP0004 — tested grade-cell experiment, not selected

**CP0002 remains selected main.** CP0003 and CP0004 are experimental branches with actual evidence and explicit limitations. More source measurements improved the mathematical grade support but did not produce a convincing visual scene.

| CP0003 lower forward | CP0004 lower forward |
|---|---|
| ![CP3 actual](lower_a_day_raw_cp3.png) | ![CP4 actual](lower_a_day_raw_cp4.png) |
| CP0003 reverse palace | CP0004 reverse palace |
| ![CP3 actual](palace_reverse_day_raw_cp3.png) | ![CP4 actual](palace_reverse_day_raw_cp4.png) |

![CP4 actual fixed Trocadéro overview](trocadero_day_raw_cp4.png)

Three actual raw Cycles renders completed at 640×360, 10 samples, 1 CPU thread. Fixed top camera, lighting, targets, lenses and XY camera positions are unchanged; lower eye heights follow new physical support at 1.65m, lowering 2.7mm/17.4mm versus CP0003. Times including save: 12.01, 10.73, 16.70 s; peak reported overall scene memory 425.49 MB, not process RSS. No post-processing or photo pixels overlaid.

## Actual geometry and source results

- Four selected fitted surfaces from 3,149 official additional elevation samples, three mapped lower areas and one explicitly inferred lower apron. 18,697 input terrain triangles regraded. Actual inferred apron area 1,527.50m². Actual source-side retaining meshes contain 53 segments, mapped boundary positions but inferred vertical heights/profiles. See [plane fits and reserved source metrics](terrace_grade_candidates_cp4.json) and [actual scene audit](scene_audit_cp4.json).
- All 389/389 modeled tread-center geometry rays, 99/99 connector tread rays and 418/418 support samples pass. Seven flights have ten adjusted inferred endpoints within predefined tolerance; exact prior direct samples preserved in the audit. Zero terrain overlap in the tread probes.
- Successive support jumps >0.30m decrease from five to three, but worst **increases to 1.220m**: the route still cannot pass a physical continuous walking-height grade gate.
- Five static camera positions have 1.65m eye support and no 24cm radial probes hit. Fixed Trocadéro camera remains unchanged.
- **Visual rejection:** the lower reverse jagged triangular terrain banks are replaced by coherent but massive, blank retaining-wall geometry, not a credible representation of the actual plaza/stairs. A very obvious dark gap along the newly regraded forecourt edge appears. This demonstrates that separately fitted bare-earth planes and side-height constraints do not recover real vertical wall/landing/architectural geometry. The prior appearance has not been improved enough to select. Foliage and surrounding facades remain highly stylized.

Next gate: obtain actual open 3D source geometry for the bounded palace/terrace rather than adding inferred retaining profiles. Official IGN LiDAR HD is Open Licence 2.0, [classified point clouds](https://www.data.gouv.fr/datasets/nuages-de-points-lidar-hd), with huge 1km tiles; do not load whole tiles blindly. COPC range/cropped queries could supply measured neighborhood surfaces if source tile availability and datum are confirmed. The documented WFS tile index query returned an unknown namespace, so coverage is not yet verified. [City of Paris Volumes bâtis](https://opendata.paris.fr/explore/assets/volumesbatisparis/) is ODbL; its API returned 113 nearby volume records for a small palace bbox, but the highest-floor attribute is not a measured building height in metres. A verified actual source geometry/height layer and independent alignment are prerequisites before selecting replacements.
