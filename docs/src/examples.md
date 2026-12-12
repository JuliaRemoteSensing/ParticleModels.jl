# Examples

Runnable Milestone 1 examples:

- `examples/example_01_basic_shapes.jl`
- `examples/example_02_gaussian_random_sphere.jl`
- `examples/example_05_transitionmatrices_export.jl`
- `examples/example_06_voxel_random_medium.jl`
- `examples/example_07_feature_gallery.jl`
- `examples/example_08_3d_particle_gallery.jl`
- `examples/example_09_shape_medium_combinations.jl`
- `examples/example_10_more_random_showcase.jl`
- `examples/example_11_mixing_rough_aggregate_gallery.jl`
- `examples/example_12_extended_models_gallery.jl`

The extended gallery writes shaded 3D SVGs for square pyramids, pyramid stacks,
bullet rosettes, sector snowflakes, dendrites, and Voronoi aggregates, plus
mixing sweeps for Polder-van Santen, Sihvola, Hanai, Rayleigh, and
self-consistent models.

`examples/example_13_mixed_phase_precipitation.jl` builds a dry and
partially melted dendrite, directionally rimed snow, and water-coated hail.
It writes 3D SVG previews and ADDA geometries and evaluates the FDTD material
fields. Pass `--iitm` to run a lattice scattering smoke case and compare
the coated hail against layered-sphere Mie with TransitionMatrices installed.
See [the model guide](precipitation_models.md).
