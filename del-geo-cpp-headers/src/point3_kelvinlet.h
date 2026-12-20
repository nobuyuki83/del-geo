#pragma once
#include <cuda/std/array>

#include "vec3.h"

/// Unregularized 3D Kelvinlet of a point force, with an optional dipole correction.
/// CUDA port of `del_geo_core::point3_kelvinlet` (float only).
///
/// Kernel: `K(r) = 1 / (16 pi mu (1 - nu)) ((3 - 4 nu) I / |r| + r r^T / |r|^3)`.
namespace point3_kelvinlet {

/// Displacement at `xyz` from a force distribution summarized at `center` by
/// its zeroth moment `force = \int f(y) dA` and
/// its first moment `dipole[j*3+l] = \int f_j(y) (y - center)_l dA` (row-major 3x3).
///
/// `u_i = K_ij(r) F_j - d K_ij(r) / d r_l D_jl` where `r = xyz - center`.
/// `xyz` must not coincide with `center`.
__device__ auto eval_lhs_point_kelvinlet_with_dipole(
    const float *center,
    const float *force,
    const float *dipole,
    const float *xyz,
    float mu,
    float nu) -> cuda::std::array<float, 3>
{
  const float coeff = 1.f / (16.f * 3.14159265358979f * mu * (1.f - nu));
  const float c34 = 3.f - 4.f * nu;
  const auto r = vec3::sub(xyz, center);
  const float r2 = vec3::dot(r.data(), r.data());
  const float r1 = sqrtf(r2);
  const float r3 = r2 * r1;
  // monopole: K(r) F = C ((3 - 4 nu) F / |r| + r (r.F) / |r|^3)
  const float rf = vec3::dot(r.data(), force);
  // dipole: C / |r|^3 ((3 - 4 nu) D r - D^T r - tr(D) r + 3 r (r.D r) / |r|^2)
  const float *d = dipole;
  float dr[3];
  float dtr[3];
  for (int i = 0; i < 3; ++i) {
    dr[i] = d[i * 3 + 0] * r[0] + d[i * 3 + 1] * r[1] + d[i * 3 + 2] * r[2];
    dtr[i] = d[0 * 3 + i] * r[0] + d[1 * 3 + i] * r[1] + d[2 * 3 + i] * r[2];
  }
  const float trd = d[0] + d[4] + d[8];
  const float rdr = vec3::dot(r.data(), dr);
  cuda::std::array<float, 3> lhs;
  for (int i = 0; i < 3; ++i) {
    const float mono = c34 * force[i] / r1 + r[i] * rf / r3;
    const float dipo = (c34 * dr[i] - dtr[i] - trd * r[i] + 3.f * r[i] * rdr / r2) / r3;
    lhs[i] = coeff * (mono + dipo);
  }
  return lhs;
}

}  // namespace point3_kelvinlet
