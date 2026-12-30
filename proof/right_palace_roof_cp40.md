# CP0040 – source-constrained right Palais pavilion roof
Baseline CP41 48cc12aec3b77635a8426a5015eee01062a5ef7d.
The older selected BD TOPO model saves right pavilion eave 50.32m above
the scene tower datum. Existing verified IGN 2023-03-03 LiDAR class6
contains substantial separate 55.4–56.5m and 61.1–61.9m roof tiers.
The full two-pavilion range acquisition was interrupted twice at 17.87MB
of validated cached responses and subsequently the cloud reset. No completed
new crop claimed; no repeated full-tile retrieval and no left-side symmetry.
The earlier verified CP5 0.5m cropped point file is the sole source of
elevation fitting. Its diagonal boundary truncates the high roof footprint.

Two bounded IGN open aerial crops (2016–20 and current) are archived
individually, Licence Ouverte 2.0; exact URLs/hashes and relief displacement
warning in right_palace_ortho_cp40.json. The older source shows the full
rectangular right cap and aligns its observed western/front edge much more
closely to measured LiDAR than the current displaced aerial. Manual
documentary apparent widths are only coarse bounds, not roof-survey geometry.
The three observed high-roof plan edges are fitted from spatially separated
training rim points. The far cross edge uses the conservative old apparent
12.3m cap width; current aerial corroborates the rectangular form but has
13.6m apparent width. The older lower mass apparent width 19.6m constrains
the inferred far side of the wider plinth, clipped to its official actual
BD TOPO roof footprint. The visible cap/base horizontal width ratio is
0.628; wholly separate CC BY 2017 photographs have manually annotated
approximate ratios 0.636 and 0.619, not calibrated pixel reprojection.
No source photograph texture or artwork copied into scene.

Height levels are independently fitted to explicitly selected source bands:
upper roof deck p90 held 7.45cm; observed perimeter rim 6.72cm;
lower side terrace 5.13cm; lower front band 20.23cm (more complex source
geometry). Upper 145 held-point outline coverage 100%, lower 370 held
coverage 99.46%; only 47.8% of upper footprint and 44.4% of lower footprint
lie within 0.85m of sampled training point extent as source is cropped.
Far portions and original mass/roof/wall shapes are explicitly inferred,
not direct measurements. No left pavilion version, exact ornament,
flag, access or copied relief. Original plain source-supported roof mass
steps only, prior physical materials retained. Only three observed sides
receive modeled raised rim; far side remains roof deck.

135 frozen held roof-coordinate targets physically tested in actual Blender
after build (40 deck, 15 rim, 40 side, 40 front); exact ray support and
model interpolation separate from held source residual. Predeclared
actual paired normal-eye view on mapped route segment 6→7 at .13, plus
2m translation, eye 1.65m/24cm clearance, gaze right roof. Baseline is
exact CP41 geometry with only eight CP40 objects hidden in actual Cycles
render at identical position/lens/light. Actual accepted CP41 terrain
support remains 924 + 315, 10 earlier source edge knots, 417/418 connector.
Candidate is unrendered/unselected until actual paired and translated
visual checks. CP2 main remains unchanged.
