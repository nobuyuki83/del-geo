#pragma once

#include <cuda/std/optional>
#include <cuda/std/tuple>

#include "vec3.h"
//

namespace edge3 {

__device__ float length(const float *ps, const float *pe) {
  float x = pe[0] - ps[0];
  float y = pe[1] - ps[1];
  float z = pe[2] - ps[2];
  return sqrt(x * x + y * y + z * z);
}

/// Ratios `{ra, rb}` of the nearest points `a0 + ra * (a1 - a0)` and `b0 + rb * (b1 - b0)`.
/// See `del_geo_core::edge3::nearest_to_edge3_accurate`
__device__ auto nearest_to_edge3(const float *a0, const float *a1,
                                 const float *b0, const float *b1)
    -> cuda::std::array<float, 2> {
  const auto clamp_unit = [](float v) {
    return v > 0.f ? (v < 1.f ? v : 1.f) : 0.f;
  };
  const auto va = vec3::sub(a1, a0);
  const auto vb = vec3::sub(b1, b0);
  const auto d = vec3::sub(a0, b0);
  const float aa = vec3::dot(va.data(), va.data());
  const float bb = vec3::dot(vb.data(), vb.data());
  const float ab = vec3::dot(va.data(), vb.data());
  const float ad = vec3::dot(va.data(), d.data());
  const float bd = vec3::dot(vb.data(), d.data());
  const float inv_aa = aa > 0.f ? 1.f / aa : 0.f;
  const float inv_bb = bb > 0.f ? 1.f / bb : 0.f;
  // |va x vb|^2 is more accurate than aa * bb - ab * ab for almost parallel edges
  const auto n = vec3::cross(va.data(), vb.data());
  const float nn = vec3::dot(n.data(), n.data());
  const float inv_nn = nn > 0.f ? 1.f / nn : 0.f;
  const auto vb_d = vec3::cross(vb.data(), d.data());
  const float ra = clamp_unit(vec3::dot(n.data(), vb_d.data()) * inv_nn);
  const float cand[5][2] = {{ra, clamp_unit((ab * ra + bd) * inv_bb)},
                            {0.f, clamp_unit(bd * inv_bb)},
                            {1.f, clamp_unit((bd + ab) * inv_bb)},
                            {clamp_unit(-ad * inv_aa), 0.f},
                            {clamp_unit((ab - ad) * inv_aa), 1.f}};
  int i_best = 0;
  float best = 0.f;
  for (int i = 0; i < 5; ++i) {
    float sqdist = 0.f;
    for (int k = 0; k < 3; ++k) {
      const float v = d[k] + cand[i][0] * va[k] - cand[i][1] * vb[k];
      sqdist += v * v;
    }
    if (i == 0 || sqdist < best) {
      i_best = i;
      best = sqdist;
    }
  }
  return {cand[i_best][0], cand[i_best][1]};
}

}  // namespace edge3
