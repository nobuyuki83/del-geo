#pragma once
#include <cuda/std/array>

#include "vec3.h"

/// Methods for sampling directions on the unit hemisphere
namespace hemisphere {

/// cosine-weighted sampling of the unit hemisphere around `n`.
/// See `del_geo_core::hemisphere::sample_cos_weighted`
/// * `n` - unit normal vector
/// * `r0`, `r1` - uniform random numbers in [0, 1)
__device__ auto sample_cos_weighted(const float *n, float r0, float r1)
    -> cuda::std::array<float, 3> {
  const float z = sqrtf(r0);
  const float r = sqrtf(1.f - r0);
  const float phi = 2.f * 3.14159265358979f * r1;
  const float x = r * cosf(phi);
  const float y = r * sinf(phi);
  const float t[3] = {fabsf(n[0]) > 0.1f ? 0.f : 1.f,
                      fabsf(n[0]) > 0.1f ? 1.f : 0.f, 0.f};
  const auto u0 = vec3::cross(t, n);
  const auto u = vec3::scale(u0.data(), 1.f / vec3::norm(u0.data()));
  const auto v = vec3::cross(n, u.data());
  return {
      x * u[0] + y * v[0] + z * n[0],
      x * u[1] + y * v[1] + z * n[1],
      x * u[2] + y * v[2] + z * n[2],
  };
}

/// pdf (w.r.t. the solid angle) of `sample_cos_weighted`
/// * `cos_theta` - cosine of the angle between the normal and the direction
__device__ auto pdf_cos_weighted(float cos_theta) -> float {
  return cos_theta > 0.f ? cos_theta / 3.14159265358979f : 0.f;
}

}  // namespace hemisphere
