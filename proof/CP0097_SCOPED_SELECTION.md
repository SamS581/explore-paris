# CP0097: scoped optional left Palais curved projecting cornice

Selected as an **optional source-supported architectural component only** on this experimental branch after exact matched fixed and translated actual renders. Main CP2 remains unchanged; previous optional CP91 roof and CP88 scene remain intact. The rest of the scene is schematic and not photorealistic.

## Source and limitations

- One narrow official IGN LiDAR HD native classified COPC crop, 4,823,944 exact verified HTTP 206 bytes, 9,233 native points, source date 2023-03-03, official IGN69 vertical datum and Lambert-93 coordinate semantics, Open Licence 2.0. Source and metadata exact SHA/provenance archived. Same flight as previous source, not independent survey.
- CP96 original full-sector criterion failed because final sector had 14 direct returns but no original held block; failure preserved. CP97 separately excluded all 14 formerly observed end-sector returns and retained all 21 original held samples from fit; training 106, original21 p90 0.0614 m, whole end14 p90 0.1469 m, joint35 p90 0.08357 m. This is cross-validation of previously observed native data, not a second untouched acquisition.
- Source width first seven training knots 1.918–2.449 m, last width predicted from preceding knot 2.389 m, all35 held within 10cm, 31 actual inside model width. Broad sloping top supported; exact edge extent, underside and lower fascia are not surveyed.
- Documentary left pavilion photos: xiquinhosilva, 2017-05-26, CC BY 2.0, Wikimedia Commons (source/rights archived); DiscoA340, 2022-07-19, CC BY-SA 4.0. They substantiate a broad projecting layered horizontal band. Original profile about1.9845m thick (approximate independent documentary estimate2.205m), no copied architectural ornament, inscriptions, sculptures or image pixels. Generic original lower profile and same existing stone; no mirrored right geometry or hidden facade claim.

## Actual matched proof

- Fixed baseline raw `proof/left_palace_cornice_fixed_baseline_day_raw_cp97.png` SHA 7be37bd406d7bb3464420b06b2af19a67bec4257ab0581c678f8086eb6e03dc1
- Fixed candidate raw `proof/left_palace_cornice_fixed_candidate_day_raw_cp97.png` SHA 5e69964bb9cf7624ac0a55c5cf2768b6b8fb9c602afbb83504e4f34c2fbaf8f7
- Translated baseline raw `proof/left_palace_cornice_translated_baseline_day_raw_cp97.png` SHA f04a4e33e8bff6d67c93ed105dd500cba4c68732e2be35d4034759759b259b2e
- Translated candidate raw `proof/left_palace_cornice_translated_candidate_day_raw_cp97.png` SHA 04ac0e21b1dd32bb2020c2f0b943f0b0ea0f183357f0f9a4aa72637872f13120
- Native physical source verification: exactly 102 old generic ledge box faces removed, remaining vertices/face topology/material/smooth and 240 other prior bindings unchanged, 17 exact old wall contacts retained, 31 source top actual scene hits p90 0.09697m, plane interpolation max8.73µm (mesh numerical interpolation, not source accuracy), source outer actual visible 20/21 fixed and21/21 translated. All 417 route/head, 912/692 controls,154 basin,74 fence,2 old eyes,160 roof,876 lower,28 central glazing,12 right flanks,135 right roof and9 new body probes passed. Exact supported walking-eye viewpoint 35mm, +2m along actual supported local right, unchanged lighting/exposure/640×360/10 samples for baseline and candidate.
- Broad projecting curved ledge persists under translation and improves actual architectural silhouette and relief. Whole-frame mean absolute RGB change .588 fixed/.545 translated out of255; 1.08%/1.01% pixels >10. These measure actual change, not source photograph accuracy. Other architecture is still pale/flat, trees and ground visibly unrealistic.

## Reproduce

Use authorized exact CP88 cache and CP91 source roof geometry with `src/render_left_palace_cornice_cp97.py`; source geometry gzip SHA 8fa8074e50e4561494bf2d0abd8029201bb292b4c7c71f2e1d82fd96faba9a97, native preflight SHA c0e44bbcc0384d209be288e7f19c371e2c5a53e981bf2d8700bfe3e725f7a3f4. Run exact baseline before candidate for each fixed/translated camera. Private cache handles are not public; no current-condition, roof access, global realism or main-default claim.
