# Explore Paris · physical scene pilot

Goal: a lifelike guided but freely explorable day-to-night visit from the Trocadéro through the gardens and across the Seine to the Eiffel Tower, including future accurate observation-deck scenery. Visual quality, real scale, reference consistency and low-clutter presentation take priority over gameplay/UI.

## Checkpoint 0002 — source-grounded physical refinement

![Actual raw daylight renderer, same CP0001 camera and lighting](proof/trocadero_day_raw_cp2.png)

The source-derived terrace now includes 389 modeled treads across 22 bounded physical stair flights, separate fountain levels, mapped retaining-wall candidates and physical stone materials, plus a 914.64 m connected mapped route candidate from the upper terrace. Actual Blender rays pass for 355/389 treads and 96/99 on the connector: remaining terrain overlaps must be repaired before claiming continuous walking. The tower silhouette and material are visibly stronger but the overall scene remains simplistic, sparse, overbright and non-photorealistic. See the [same-camera comparison, actual validation and limitations](proof/CP0002.md).

Reproduce the new source verification and raw geometry output:

```bash
python src/validate_cp2.py
blender -b -t 1 -P src/build_scene_cp2.py -- --render --camera trocadero --resolution 640 --samples 10
```

The original CP0001 code and proof remain for comparison. The CP0002 render uses generic daylight, not real-time photorealistic simulation; no copied protected nighttime lighting or photographic façade textures. Camera and source materials are described in the [source register](SOURCES.md).

## Checkpoint 0001 — actual geometric foundation

![Actual 640 x 360 raw Cycles proof from normal eye height at the Trocadéro](proof/trocadero_day_raw.png)

* This is a raw **generated** daylight rendering from actual scene geometry, not a source photo, not photorealistic, and not yet an interactive build. The initial silhouette is recognizable; the pale featureless façades, stylized trees, overly smooth water, noisy 10-sample lighting and approximate truss details remain major visual deficiencies.
* An actual connected **802.62 m** route was found in the mapped path network with two bridge edges. Its initial node is 14.06 m away from the mapped Trocadéro viewpoint, and it ends 32.76 m from the selected tower-area reference. The real terrace-to-path connection, steps, access, collision and continuous traversal are not yet modeled or verified. The route is for virtual exploration, not a real-world navigation claim.
* 2,530 official IGN RGE ALTI bare-earth samples on a 25 m grid, plus 289 further 5 m terrace samples and 59 independent route-point elevation samples. A 2048 × 1707 open IGN BD ORTHO image textures the sampled terrain; roofs and acquisition shadows in aerial imagery are not accurate ground-level appearance. Original 25 m interpolation at the viewpoint was 4.27 m low; the detail grid corrects the **actual terrain ray clearance to 1.649996 m** for the test camera.
* 670 source-mapped footprint polygons, 248 mapped surface areas including the Seine and Warsaw Fountain, 1,957 street/path lines and 4,278 mapped tree positions. Only 47 of the building objects have actual OSM height tags; 420 use inferred heights based on tagged floors, 203 use an explicitly provisional height. Tree shapes and untagged heights are inferred. Buildings' façade colour, windows and material patterns are generic placeholders. The palace wings and river banks use actual map geometry, but exact sculptural and architectural detail requires better source material.
* Landmark geometry uses a 330 m tall, nominal 125 m square lattice tower with major platforms at 57/115/276 m, measured public facts. The shape follows a manually interpreted public-domain 1887 elevation; lattice spacing, decorative arches, modern platforms and spire are approximations, not surveyed engineering geometry. The 156.39 m bridge axis comes from mapped lanes; its 35 m width comes from the City of Paris, and visual arch/pier profiles and deck grade are provisional.
* Rendered in Blender 4.3.2 with Cycles at 640 × 360, ten adaptive samples, one CPU thread, 8.90 s reported render and 106.94 MB peak reported scene memory. No denoising, composition layer, reference photo overlay or background plate. This is a technical starting point, not a final-quality result.

See [scene audit](proof/scene_audit.json) and [source and license register](SOURCES.md). The data layers remain separate: OpenStreetMap database under ODbL 1.0, IGN data under Licence Ouverte 2.0. Preserve attribution for any renders/interactive derivative. No copyrighted music, imported unlicensed tower photography, or proprietary nighttime illumination is used.

## Reproduce

The pinned data files are self-contained. With Python (standard library), verify the data and the raw preview:

```bash
python src/validate.py
```

Build the static scene and an actual raw test output in Blender 4.3.2 or compatible:

```bash
blender -b -t 1 -P src/build_scene.py -- --render --camera trocadero --resolution 640 --samples 10
```

The generator saves the packed `proof/paris_pilot_static.blend` (not versioned; reconstruct using the above command), audit JSON and raw PNG. Alternate cameras: `bridge`, `tower_approach` are defined but not rendered in this checkpoint. `data/osm_extract_odbl.json.gz` is the public ODbL-derived geographic database; original raw OSM metadata isn't redistributed. See [data notes](data/README.md).

## Next high-impact quality gates

1. Recover the actual terrace parapet, stair/grade transitions, fountain pool stepped levels, bridge side elevation and stone piers through more detailed open elevation/visual sources. Audit a connected walk and geometry clearance at normal eye height from at least three translated views.
2. Refine the tower's outer/inner leg lattice, riveted iron, curved arch, first/second observation-floor structures and modern cap using independently licensed daytime reference photos and measured public geometry. Compare silhouettes against two withheld actual photos, not just a close angle.
3. Replace generic near-field buildings and trees with source-matched palace façades, paving, physical foliage and water. Keep aerial imagery for far terrain only, not pasted façades or close-up surfaces.
4. Establish day/night lighting and atmospheric perspective with independent reference views. The Tower's actual protected nighttime illumination needs rights clearance before reproduction; use notional unlit twilight/ambient city appearance in interim builds, explicitly labeled.
5. Only after higher-fidelity physical visuals are validated, optimize the static scene into a continuous interactive experience (same metric coordinates, camera eye height, source-layer provenance), keeping UI minimal and testing memory/frame rates on actual GPU hardware.
