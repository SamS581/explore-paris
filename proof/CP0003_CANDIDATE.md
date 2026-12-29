# Experimental CP0003 (unrendered candidate)

Parent selected CP0002 remains unchanged. This branch is a durable provisional source checkpoint and should not be described as a selected render, a completed walk, or photorealistic reconstruction.

- `src/terrace_cut_cp3.py`: exact planar triangle difference against the 22 accepted stair rectangles, preserving original interpolated XYZ outside each cut; inset 1.2 cm (treads slightly overlap the cut). Synthetic test confirms the area and interpolated elevation are conserved. Removes terrain crossing above the modeled treads, but actual Blender rays and adjacent terrain-height differences must be checked before selecting.
- Replace floating stair plates with inferred solid underpinning. Sloped 0.72 m parapet and 0.12 m cap only for mapped side-aligned wall segments near accepted stairs; all cap heights, stone section and grade remain estimates. Actual route collision not yet verified.
- The map-derived two palace wings preserve the observed mapped 1.2 m pilaster rhythm with tall recessed rectangular openings, simple original window framing, shaded jambs and generic limestone. Dimensions are visual proportions, not survey or proprietary architectural drawings. No copied protected sculptural forms, inscriptions, artwork or photo pixels. The source photos' licenses do not establish commercial rights to depicted architecture or other artworks; review these separately before final distribution.
- Twenty-six mapped tree points nearest the connector are candidates for bounded original branch-and-leaf mesh details. More distant foliage uses lightweight approximations; no individual species accuracy claim.
- Fixed prior Trocadéro camera/lighting retained; additional low gaze views at deterministic fractions of actual mapped connector edges with 1.65 m eye height above physical support. Physical down-rays and 24 cm body-radius probes report actual mesh intersections. These static probes are not a fully traversable walking experience.

Rebuild when the render slot is available:

```bash
python src/terrace_cut_cp3.py
blender -b -t 1 -P src/build_scene_cp3.py -- --render --camera trocadero --resolution 640 --samples 10 --render-additional lower_a,palace_reverse
```

## Reference provenance additions

- [French Ministry of Culture, Palais de Chaillot historic record PA00086706](https://pop.culture.gouv.fr/notice/merimee/PA00086706) identifies the 1934–37 construction, architects and existing terraces. Used for factual context and limitations only, no source images copied.
- [DiscoA340, Palais de Chaillot in July 2022, CC BY-SA 4.0](https://commons.wikimedia.org/wiki/File:Palais_de_Chaillot_in_July_2022.jpg) and [Jean-François Gornet, L'escalier du Trocadero, Paris 2013, CC BY-SA 2.0](https://commons.wikimedia.org/wiki/File:L%27escalier_du_Trocadero,_Paris_2013.jpg). Open file-description pages and 1,000-pixel source display inspected for general material and architectural features (tall glazing, repeated stone piers, graded capped retaining wall). The first's tower-facing palace view informs general appearance; the second is an independent viewpoint of the real stair/architecture character. No pixels from photographs are included in rendered assets; source photo rights and depicted architecture rights are distinct. No claim of precise photo registration or masked image error.
- [Ville de Paris, Jardins du Trocadéro](https://www.paris.fr/lieux/jardins-du-trocadero-1789) describes retained mature tree-lined garden pathways. Existing OSM coordinates and known heights remain provenance for tree placement. Original procedural crown and branch geometry does not assert exact species, number of leaves or canopy extents.

No actual result until static and render tests complete.

The mapped inner-wing straight edge rhythm supports a more defensible geometry scale than CP2's generic window rows: seven east-wing segments and eight west-wing segments yield median center pitches of 5.380 m and 5.339 m. The median modeled recessed aperture widths are derived from the mapped flat spans (not surveyed apertures). Reproduce using `python src/verify_bay_spacing_cp3.py`; the source data and exact segment sample are in `proof/palace_bay_spacing_cp3.json`.
