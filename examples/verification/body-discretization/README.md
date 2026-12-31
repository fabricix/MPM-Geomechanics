# Body Discretization Bounds & Multilevel Refinement Verification

Visual before/after verification figures comparing `main` (`2eb3f409`), the initial branch commit (`05431015`), and the audited branch (`d70a4421`) across 6 discretization scenarios covered by [`qa/test_body_discretization.cpp`](../../../qa/test_body_discretization.cpp).

## Scenarios

| # | Figure | Summary |
| :-: | :--- | :--- |
| 1 | [01-cuboid-non-multiple-bounds.png](01-cuboid-non-multiple-bounds.png) | Cuboid `[0, 1]³` on `dx = 0.4 m` cells: `main` produces 91/216 OOB particles; fixed branch clips strictly to half-open `[0, 1)` (125 pts, 0 OOB). |
| 2 | [02-cuboid-multilevel-refined.png](02-cuboid-multilevel-refined.png) | Multilevel refined cuboid (`L0 + L1`): `main` ignores refinement (64 coarse pts, rejected by `MPM::createModel`); branch seeds 256 fine + 32 coarse = 288 pts with GIMP PoU = 1.0. |
| 3 | [03-sphere-multilevel-refined.png](03-sphere-multilevel-refined.png) | Multilevel refined sphere (`d = 0.8 m`, `L0 + L1`): `main` seeds 20 coarse pts only; branch seeds 68 fine + 4 coarse = 72 pts with scaled tolerance & GIMP PoU = 1.0. |
| 4 | [04-adjacent-refined-utm-interface.png](04-adjacent-refined-utm-interface.png) | Adjacent refined cuboids sharing `Δy = 0.75 m` at UTM coordinates (`y₀ = 7.4×10⁶ m`): `05431015` double-seeds 4 coincident particles; `d70a4421` uses half-open `[min, max)` + scaled tolerance → 0 duplicates. |
| 5 | [05-polygon-extrusion-clipping.png](05-polygon-extrusion-clipping.png) | Unrefined extruded polygon (`y ∈ [0, 1] m`, `dy = 0.4 m`): `main` produces 25/150 OOB particles at `y = 1.1 m`; branch clips cleanly to half-open `[extStart, extEnd)` (125 pts, 0 OOB). |
| 6 | [06-block-fragmentation-body0.png](06-block-fragmentation-body0.png) | Existing `examples/applications/block-fragmentation/block-fragmentation.json` Body 0 (`[9.5, 10]² × [0, 2] m`, `dx = 0.75 m`): `main` places 19/24 particles OOB; branch keeps 5/5 in-bounds particles. |
