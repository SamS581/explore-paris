# CP0003 tested experiment — not selected

**CP0002 remains the selected main branch.** This checkpoint is a physically meaningful terrain/stair support repair and a useful lower-view diagnostic. It is not a photorealistic improvement overall. No further heavy rendering was performed after this bounded comparison.

| CP0002 fixed Trocadéro | CP0003 same camera, lights and render configuration |
|---|---|
| ![CP2 fixed](trocadero_day_raw_cp2.png) | ![CP3 fixed](trocadero_day_raw_cp3.png) |

![Actual lower walking-height tower-facing view](lower_a_day_raw_cp3.png)

![Actual translated lower walking-height reverse palace view](palace_reverse_day_raw_cp3.png)

The two lower cameras are 16.03 m apart, with different forward/reverse headings to inspect both the tower and near architecture. All views are actual standalone raw Blender outputs at 640 × 360, 10 samples, one CPU thread, same prior generic daylight. No photograph plates, copied sculpture, composited foliage, denoising or exposure adjustment. Render times including save were 7.28, 10.54 and 14.65 s respectively; peak overall scene memory reported 402.19 MB (not process RSS). The three actual render images and full static audit are pinned.

## Verified improvements and exposed blockers

- Exact terrain triangle subtraction removes 840.50 m² of overlap from 4,240 triangles beneath inferred stair footprints. Outside each cut original XYZ interpolants are retained. All **389/389 tread center rays and 99/99 connector treads pass** versus CP2's 355/389 and 96/99. Maximum tested terrain protrusion 0 m versus prior 0.758 m.
- All 418 predefined 0.5 m support samples across the connector have a physical terrain or stair surface. Five successive support heights differ by more than 0.30 m, max 0.573 m. This does not pass walking-grade or continuous collision clearance. The upper, middle stair, two lower and reverse-view eye positions all have 1.65 m ground support and no radial 24 cm body probes hit at 0.25, 0.95 or 1.65 m above ground. These are only static camera probes. The lower views show why mathematical tread clearance is insufficient.
- 77 actual deep recessed glazed opening bays in the two mapped palace buildings, including 19 constrained to mapped inner axial edge segments. Seven east and eight west inner-wing edge measurements imply median pitches 5.380 m and 5.339 m respectively; source photos support general tall glazing and material rhythm. Source construction remains generalized, not surveyed or exact proprietary design. No protected ornament copied; review architecture/artwork rights before final distribution.
- The wall algorithm considered sloped stair-side caps, but no reliably aligned mapped wall segment qualified. Zero graded caps were added. Existing 248 segment shapes are retained.
- 26 nearby mapped tree locations have detail LOD: 54,912 small leaf meshes, 1,144 secondary branches. The new crown distribution looks sparse irregularly rather than convincingly dense; do not treat this as a visual fidelity win.
- **Visual gate failed:** the fixed overview remains pale, sparsely detailed, noisy and synthetic; the lower reverse scene exposes major jagged terrain-bank fragments/intersections hidden in the earlier overview. Although isolated geometry reads as recessed architecture, the near retained terraces are implausible, vegetation remains stylized, and the earlier proxy upper courtyard mass is not a convincing photographic reconstruction. Keep CP2 selected while replacing the sloped terrain cells and landings with source-constrained coherent level/grade surfaces, wall faces, physical plant volumes and clearer walking views.

See [actual audit](scene_audit_cp3.json), [bay spacing](palace_bay_spacing_cp3.json), and [candidate/source provenance](CP0003_CANDIDATE.md). Source scripts and selected CP2 assets remain unchanged. `python src/validate_cp3.py` reports the actual static evidence, not a quality or navigation pass.
