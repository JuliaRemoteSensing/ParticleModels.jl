# Program Summary

**Program title:** ParticleModels.jl

**CPC Library link to program files:** To be assigned after acceptance.

**Developer's repository link:** https://github.com/JuliaRemoteSensing/ParticleModels.jl

**Code Ocean capsule:** Not applicable at the draft stage.

**Licensing provisions:** MIT License.

**Programming language:** Julia 1.10 or later.

**Nature of problem:** Electromagnetic scattering solvers for atmospheric and
remote-sensing applications require reproducible particle geometries,
dielectric media, effective-medium mixtures, and solver-specific input data.
Preparing these inputs is error-prone when particle morphology, material
composition, mesh export, voxelization, and T-matrix preprocessing are handled
by separate scripts.

**Solution method:** ParticleModels.jl provides a unified Julia interface for
particle shapes, dielectric models, spatial media, effective-medium mixing,
mesh and voxel representations, visualization, and solver adapters. The package
implements analytic particles, stochastic rough particles, fractal particles,
snow aggregates, melting snowflakes, bullet rosettes, sector and dendritic
snowflakes, pyramid stacks, and Voronoi irregular aggregates. Effective
permittivity models include Maxwell-Garnett, Bruggeman, Looyenga,
Polder-van Santen, Sihvola, Hanai, Rayleigh, and self-consistent variants. The
package exports dependency-light solver inputs and an optional
TransitionMatrices.jl extension for supported analytic shapes.

**Additional comments including restrictions and unusual features:** The current
TransitionMatrices.jl extension maps homogeneous spheres, spheroids, cylinders,
and hexagonal prisms to concrete upstream shape objects. Complex mesh-based
particles are exported as meshes or structured named tuples pending a complete
IITM arbitrary-shape bridge. Some aggregate meshes preserve overlapping monomer
faces rather than performing Boolean union.

**Running time:** Typical geometry generation, mesh export, and validation
benchmarks complete in seconds on a desktop machine for the resolutions used in
the examples. Large Voronoi aggregates, high-generation Koch particles, and
high-resolution voxel grids scale with mesh face count or voxel count.
