#pragma once

// Arm selector for the 2x2 geometry axis (see s2ising_impl_plan_claude.md):
//   Uniform   -> the geodesic/equal-parameter placement already built by
//                RefinedIcosahedron's constructor (FillVerticesSimpleRefinement).
//   Optimized -> Rohan Misra's optimized barycentric placement, injected by
//                RefinedIcosahedron::FillVerticesFromBarycentric (base points)
//                followed by Orbits::RefreshOrbits (group-fill the sphere).
//
// Injection couples the lattice and the group, so this lives as a free helper
// included AFTER lattices_claude.h and groups.h. Call BEFORE building the dual,
// so all derived geometry (RefinedIcosahedronDual, connection) recomputes from
// the chosen vertices.

enum class GeomArm { Uniform, Optimized };

inline void set_geometry_arm( RefinedIcosahedron& lattice,
                              Orbits& orbits,
                              const GeomArm arm,
                              const std::string& xivec_file = "" ){
  if( arm==GeomArm::Optimized ){
    lattice.FillVerticesFromBarycentric( xivec_file );
    orbits.RefreshOrbits();
  }
  // GeomArm::Uniform: ctor already ran FillVerticesSimpleRefinement(); nothing to do.
}
