# CP0005 — actual measured-only source candidate, not selected

CP0002 remains selected main. CP0005 significantly improves measured ground geometry but the actual lower reverse raw view demonstrates that missing vertical surfaces still prevent near-lifelike realism. This branch records the evidence and does not promote the incomplete scene.

| CP0004 lower-forward | CP0005 actual measured terrain and botanical source |
|---|---|
| ![CP4 actual](lower_a_day_raw_cp4.png) | ![CP5 actual](lower_a_day_raw_cp5.png) |
| CP0004 reverse palace | CP0005 reverse palace, missing vertical surfaces exposed |
| ![CP4 actual](palace_reverse_day_raw_cp4.png) | ![CP5 actual](palace_reverse_day_raw_cp5.png) |

![Actual fixed prior top camera](trocadero_day_raw_cp5.png)

All are actual raw 640×360 Blender Cycles near-source renders, 10 samples, one CPU thread, same generic daylight and absolute fixed top camera. No photo overlays/retouching or inferred blanket fill beneath missing terrain. Lower camera XY headings fixed; Z follows the actual measured surface to preserve 1.65m eye height. Actual render times 8.41 / 9.73 / 12.85 s including save, peak reported overall scene memory 494.91MB (not process total).

## Real measured geometry

- Official IGN LiDAR tile queried only spatially and by verified byte ranges. 0.5m LOD bounded crop contains 182,025 classified source points; 130,359 ground. 83,809 training vertices, 165,167 accepted TIN triangles, 11,803.85 m² supported measured footprint. 25,618 of 26,071 withheld source ground points supported, median absolute interpolation error 1.243cm vs prior RGE 12.734cm; P95 4.65cm vs 134cm. These are withheld-point interpolants of the same capture, not survey accuracy. Source metadata and licensing in [source preparation](CP0005_SOURCE_PREP.md).
- Actual scene terrain support 417/418 predefined connector center samples, no adjacent supported changes greater than 30cm and max 27.73cm. One missing center remains. The 16 inferred stair flights crossing the measured patch were removed rather than snapped onto contradicting measurements; all 55 retained outer-region tread center rays pass. The connector is therefore a measured inclined ground representation, not measured individual tread geometry or a verified character walk.
- Fixed prior top camera now sits 1.956m above actual source terrain; separately constructed corrected normal-eye camera and the two lower cameras are 1.65m, with no static 24cm-radius body probe hits. The actual lower same-XY source support moved slightly vs CP4. Static source camera/probe tests do not certify continuous navigation.
- Four actual source palace eave polygons preserve independently observed upper and lower roof levels, recorded source ground altitude and source accuracy attributes. Generic original walls/openings are inferred vertical extrusions, not protected sculptural elements or exact facade geometry.
- Seventeen actual city tree positions/species/circumferences in the crop; 15 qualified observed LiDAR canopy envelopes and 3,483 unassigned measured high-vegetation voxel envelopes. Trunks/crowns are visual analogues with source scale, not real measured leaf/branch meshes. Municipal inventory ODbL and IGN source point archive Licence Ouverte remain separate.
- **Visual gate failed.** The lower reverse view exposes large underside/sky gaps in the ground because the actual airborne source has insufficient vertical wall evidence (only ten tiny supported vertical triangles). CP0004's large guessed slab was explicitly removed. The forward view also shows a newly represented actual tree/canopy and an obvious unsampled gap near fountain. No synthetic terrain or unsupported wall face has been inserted to conceal these holes, and the old selected build is unchanged.

Next: use all-return source evidence (not just classified ground/building), source-registered independent licensed photo geometry and actual adjacent upper/lower crest/base lines to reconstruct bounded validated vertical surfaces. Keep missing regions explicit until evidence supports them. Correct source crown geometry/occlusion and water/stone material rendering separately. All actual scene metrics and limits in [scene audit](scene_audit_cp5.json); [measured route proof](lidar_measured_route_cp5.json); [withheld ground point fit](lidar_ground_fit_cp5_05m.json).
