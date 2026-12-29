# CP0004 grade-cell candidate (unrendered)

The tested CP0003 stair mesh removes all tread center intersections but the actual lower reverse view exposes unacceptable triangular ground banks. This candidate replaces selected physical terrain cells and mapped retaining edges, preserving CP2 selected main. No claim of quality or walking pass.

- Obtain 3,149 additional IGN RGE ALTI source elevations in a 2m axial station/cross grid (`data/terrain_grade_cp4_ign_open.json`, Licence Ouverte 2.0). The original 5m source coordinates remain a separate evaluation set. The plane fitting takes place only inside mapped polygon or explicitly inferred lower-apron rectangle, rejecting boundary/stair proximity.
- Independent median elevation residuals 0.101 m, 0.026 m and 0.030 m on three mapped lower/flank areas (5, 12 and 3 reserved sample counts), and 0.043 m on a bounded inferred lower walking apron (54 reserved, all within 0.35m). Whole upper polygon and both smaller upper front candidates are rejected from source gate, maintaining fixed camera terrain instead of inventing a level upper terrace. Source mask and fit coefficients are in `proof/terrace_grade_candidates_cp4.json`; no actual height survey.
- Ear clipping and convex polygon subtraction preserve all outside terrain triangles. The selected cell surface replaces the intersected physical triangles with their independently fitted plane. Synthetic concave-cell area test passes. Remove CP3's artificial stair-edge terrain depressions; retain exact stair footprint cuts and solid inferred landings.
- Three mapped retaining boundaries `way/1501601915`, `way/549724587`, and `way/549724589` receive source-side transition strips and continuous masonry face/caps using median samples 3.5/4.5/5.5 m away from crest, rather than misleading bare-earth crest interpolation. This is inferred visible architecture and not a structural survey. Adjacent known planes supplied where available; blended 4m side strips retain local grade. Pure source test generated 52 candidate wall segments; actual geometry must verify. Source cap height/profile is estimated and any wall segments crossing modeled stairs are excluded.
- Selected plane junctions snap up to 0.8 m from previous direct stair endpoint sample only where within 0.10 m of a fitted polygon and the known-count riser remains between 0.04 and 0.25 m. Seven fitted flights, ten endpoint adjustments in source-only checks; preserve each reported direct sampled value. This is an inferred physical fit, not a corrected survey.
- Original near-tree branch/leaf detail retained with larger coherent inner canopy volumes. No claim that current foliage matches individual Paris trees or species.

Freeze camera and render settings: actual matched Trocadéro plus the same lower-a and reverse palace views, 640×360, 10 samples, 1 CPU thread.

```bash
python src/fit_terrace_grade_cp4.py
python src/terrace_cells_cp4.py
blender -b -t 1 -P src/build_scene_cp4.py -- --render --camera trocadero --resolution 640 --samples 10 --render-additional lower_a,palace_reverse
```

Select only if actual lower-view grade banks become visually coherent and static clearance checks do not regress. Actual source/rights policies from CP2/CP3 unchanged and no photo pixels used.

The complete 2m source grid also passed a lightweight actual planar area-conservation test: before/after 12,144 m², numerical area difference 8.15e-10 m²; selected inferred apron 1,527.50 m². See `src/validate_terrace_cells_cp4.py` and `proof/terrace_grade_source_mesh_cp4.json`. This validates geometric clipping on real source coordinates, not the actual Blender result or visually convincing terrain.
