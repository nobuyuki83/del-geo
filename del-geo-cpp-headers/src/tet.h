#pragma once
#include <cuda/std/array>

#include "mat3_col_major.h"
#include "vec3.h"

namespace tet {

// -------------------------------------------------------
// Tet (4 nodes): barycentric coordinates
// p0..p3 already shifted: pi = vi - query
// -------------------------------------------------------
__device__ static float tet_vol6(const float a[3], const float b[3],
                                 const float c[3], const float d[3]) {
  float ab[3] = {b[0] - a[0], b[1] - a[1], b[2] - a[2]};
  float ac[3] = {c[0] - a[0], c[1] - a[1], c[2] - a[2]};
  float ad[3] = {d[0] - a[0], d[1] - a[1], d[2] - a[2]};
  return ab[0] * (ac[1] * ad[2] - ac[2] * ad[1]) -
         ab[1] * (ac[0] * ad[2] - ac[2] * ad[0]) +
         ab[2] * (ac[0] * ad[1] - ac[1] * ad[0]);
}

__device__ static bool tet_parametric(float bc[3], const float p0[3],
                                      const float p1[3], const float p2[3],
                                      const float p3[3]) {
  const float z[3] = {0, 0, 0};
  float total = tet_vol6(p0, p1, p2, p3);
  if (fabsf(total) < 1e-30f) return false;
  float r0 = tet_vol6(z, p1, p2, p3) / total;
  float r1 = tet_vol6(p0, z, p2, p3) / total;
  float r2 = tet_vol6(p0, p1, z, p3) / total;
  float r3 = 1.f - r0 - r1 - r2;
  if (r0 < 0 || r1 < 0 || r2 < 0 || r3 < 0) return false;
  bc[0] = r0;
  bc[1] = r1;
  bc[2] = r2;
  return true;
}

/// deformation gradient (column-major 3x3 matrix)
/// * `dndx` - gradient of the shape functions `dndx[i_node * 3 + i_dim]`
/// * `p0..p3` - deformed positions
__device__ auto deformation_gradient(const float *dndx, const float *p0,
                                     const float *p1, const float *p2,
                                     const float *p3)
    -> cuda::std::array<float, 9> {
  cuda::std::array<float, 9> f;
  for (int j = 0; j < 3; ++j) {
    for (int i = 0; i < 3; ++i) {
      f[i + j * 3] = p0[i] * dndx[j] + p1[i] * dndx[3 + j] +
                     p2[i] * dndx[6 + j] + p3[i] * dndx[9 + j];
    }
  }
  return f;
}

/// Add the derivatives of the energy of the fixed corotated model w.r.t. the position of a node.
/// See `del_geo_core::tet::wdwddw_corotated_wrt_node`
/// * `dndx` - gradient of the shape function of the node
/// * `volume` - undeformed volume
__device__ void add_dwddw_corotated_wrt_node(float *dw, float *ddw,
                                             const float *f, const float *rot,
                                             const float *dndx, float lambda,
                                             float myu, float volume) {
  const auto c0 = vec3::cross(f + 3, f + 6);
  const auto c1 = vec3::cross(f + 6, f);
  const auto c2 = vec3::cross(f, f + 3);
  const float coeff_vol = lambda * volume * (vec3::dot(f, c0.data()) - 1.f);
  const float coeff_rot = 2.f * myu * volume;
  float dj[3];
  for (int i = 0; i < 3; ++i) {
    dj[i] = c0[i] * dndx[0] + c1[i] * dndx[1] + c2[i] * dndx[2];
    const float v = (f[i] - rot[i]) * dndx[0] +
                    (f[i + 3] - rot[i + 3]) * dndx[1] +
                    (f[i + 6] - rot[i + 6]) * dndx[2];
    dw[i] += coeff_rot * v + coeff_vol * dj[i];
    ddw[i * 4] += coeff_rot * vec3::dot(dndx, dndx);
  }
  mat3_col_major::add_in_place_scaled_outer_product(ddw, lambda * volume, dj,
                                                    dj);
}

}  // namespace tet
