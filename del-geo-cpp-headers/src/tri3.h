#pragma once
#include <cuda/std/optional>

#include "mat3_col_major.h"
#include "vec3.h"

namespace tri3 {

/// normal vector of a 3D triangle (coordinates given by stack-allocated arrays)
__device__ auto normal(const float *v1, const float *v2, const float *v3)
    -> cuda::std::array<float, 3> {
  return {
      (v2[1] - v1[1]) * (v3[2] - v1[2]) - (v2[2] - v1[2]) * (v3[1] - v1[1]),
      (v2[2] - v1[2]) * (v3[0] - v1[0]) - (v2[0] - v1[0]) * (v3[2] - v1[2]),
      (v2[0] - v1[0]) * (v3[1] - v1[1]) - (v2[1] - v1[1]) * (v3[0] - v1[0]),
  };
}

__device__ auto position_from_barycentric_coord(
    const float *v0, const float *v1, const float *v2,
    const float *bc) -> cuda::std::array<float, 3>
{
    return {
        v0[0] * bc[0] + v1[0] * bc[1] + v2[0] * bc[2],
        v0[1] * bc[0] + v1[1] * bc[1] + v2[1] * bc[2],
        v0[2] * bc[0] + v1[2] * bc[1] + v2[2] * bc[2],
    };
}

struct DwNormal {
  cuda::std::array<float, 9> d_p0;
  cuda::std::array<float, 9> d_p1;
  cuda::std::array<float, 9> d_p2;
};

__device__ auto dw_normal(const float *p0, const float *p1, const float *p2)
    -> DwNormal {
  using V3f = cuda::std::array<float, 3>;
  const auto v01 = vec3::sub(p1, p0);
  const auto v12 = vec3::sub(p2, p1);
  const auto v20 = vec3::sub(p0, p2);
  return DwNormal{
      mat3_col_major::from_vec3_to_skew_mat(v12.data()),
      mat3_col_major::from_vec3_to_skew_mat(v20.data()),
      mat3_col_major::from_vec3_to_skew_mat(v01.data()),
  };
}

struct RayCoeffBarycentricCoord {
  float ray_coeff;
  cuda::std::array<float, 3> barycentric_coord;
};

__device__
auto intersection_plane_of_tri3_against_line(
     const float *p0, const float *p1,
     const float *p2, const float *ray_org,
     const float *ray_dir
) -> RayCoeffBarycentricCoord {
    // Möller–Trumbore: compute barycentric coords (u, v) where
    //   ray_org + t*ray_dir = (1-u-v)*p0 + u*p1 + v*p2
    using V3f = cuda::std::array<float, 3>;
    const V3f edge1 = vec3::sub(p1, p0);
    const V3f edge2 = vec3::sub(p2, p0);
    const V3f pvec = vec3::cross(ray_dir, edge2.data());
    const float inv_det = 1.f / vec3::dot(edge1.data(), pvec.data());
    const V3f tvec = vec3::sub(ray_org, p0);
    const float u = inv_det * vec3::dot(tvec.data(), pvec.data());
    const V3f qvec = vec3::cross(tvec.data(), edge1.data());
    const float v = inv_det * vec3::dot(ray_dir, qvec.data());
    const float t = inv_det * vec3::dot(edge2.data(), qvec.data());
    return RayCoeffBarycentricCoord{t, {1.f - u - v, u, v}};
}


__device__ auto intersection_against_ray(
     const float *p0, const float *p1,
     const float *p2, const float *ray_org,
     const float *ray_dir)
    -> cuda::std::optional<RayCoeffBarycentricCoord> {
  using V3f = cuda::std::array<float, 3>;
  const V3f edge1 = vec3::sub(p1, p0);
  const V3f edge2 = vec3::sub(p2, p0);
  const V3f pvec = vec3::cross(ray_dir, edge2.data());
  const float det = vec3::dot(edge1.data(), pvec.data());
  if (det == 0.0) {
    return {};
  }
  float invdet = 1.f / det;
  const V3f tvec = vec3::sub(ray_org, p0);
  float u = invdet * vec3::dot(tvec.data(), pvec.data());
  if (u < 0.f || u > 1.f) {
    return {};
  }
  const V3f qvec = vec3::cross(tvec.data(), edge1.data());
  const float v = invdet * vec3::dot(ray_dir, qvec.data());
  if (v < 0.f || u + v > 1.f) {
    return {};
  }
  // At this stage we can compute t to find out where the intersection point is
  // on the line.
  const float t = invdet * vec3::dot(edge2.data(), qvec.data());
  return RayCoeffBarycentricCoord{t, {1.f - u - v, u, v}};
}

struct IntersectionAgainstLineBwdWrtTri {
  float t;
  float u;
  float v;
  cuda::std::array<float, 3> d_p0;
  cuda::std::array<float, 3> d_p1;
  cuda::std::array<float, 3> d_p2;
};

/// ray triangle intersection.
/// * `dir` - any nonzero vector (not necessary to be a unit vector)
/// * `t` - ratio of `dir` vector from
/// * `u` - barycentric coordinate
/// * `v` - barycentric coordinate
///
/// `org + t * dir = (1 - u - v) * p0 + u * p1 + v * p2`
__device__ auto intersection_against_line_bwd_wrt_tri(
    const float *p0, const float *p1, const float *p2, const float *org,
    const float *dir, float d_t, float d_u, float d_v)
    -> cuda::std::optional<IntersectionAgainstLineBwdWrtTri> {
  const auto e1 = vec3::sub(p0, p1);
  const auto e2 = vec3::sub(p2, p0);
  const auto n = vec3::cross(e1.data(), e2.data());
  const float n_dot_dir = vec3::dot(n.data(), dir);
  if (n_dot_dir == 0.f) {
    return {};
  }
  const float inv_det = 1.f / n_dot_dir;
  const auto c = vec3::sub(p0, org);
  const float n_dot_c = vec3::dot(n.data(), c.data());
  const float t = inv_det * n_dot_c;
  if (t < 0.f) {
    return {};
  }
  const auto r = vec3::cross(dir, c.data());
  //
  const float r_dot_e2 = vec3::dot(r.data(), e2.data());
  const float u = inv_det * r_dot_e2;
  if (u < 0.f) {
    return {};
  }
  //
  const float r_dot_e1 = vec3::dot(r.data(), e1.data());
  const float v = inv_det * r_dot_e1;
  if (v < 0.f) {
    return {};
  }
  if (u + v >= 1.f) {
    return {};
  }
  // --------------
  // below: bwd
  const float d_n_dot_c = d_t * inv_det;
  const float d_r_dot_e2 = d_u * inv_det;
  const float d_r_dot_e1 = d_v * inv_det;
  const float d_inv_det = d_t * n_dot_c + d_u * r_dot_e2 + d_v * r_dot_e1;
  //
  auto d_n = vec3::scale(c.data(), d_n_dot_c);
  auto d_c = vec3::scale(n.data(), d_n_dot_c);
  auto d_e2 = vec3::scale(r.data(), d_r_dot_e2);
  auto d_e1 = vec3::scale(r.data(), d_r_dot_e1);
  auto d_r = vec3::add(vec3::scale(e2.data(), d_r_dot_e2).data(),
                       vec3::scale(e1.data(), d_r_dot_e1).data());
  //
  const float d_n_dot_dir = -d_inv_det / n_dot_dir / n_dot_dir;
  vec3::add_inplace(d_n.data(), vec3::scale(dir, d_n_dot_dir).data());
  vec3::add_inplace(d_c.data(), vec3::cross(d_r.data(), dir).data());
  vec3::add_inplace(d_e2.data(), vec3::cross(d_n.data(), e1.data()).data());
  vec3::add_inplace(d_e1.data(), vec3::cross(e2.data(), d_n.data()).data());
  //
  const auto d_p0 =
      vec3::add(vec3::sub(d_e1.data(), d_e2.data()).data(), d_c.data());
  const auto d_p1 = vec3::scale(d_e1.data(), -1.f);
  const auto d_p2 = d_e2;
  return IntersectionAgainstLineBwdWrtTri{t, u, v, d_p0, d_p1, d_p2};
}

/// Barycentric coordinates of the point in the triangle `abc` nearest to `p`.
/// See `del_geo_core::tri3::nearest_to_point3_fast`
__device__ auto nearest_to_point3(const float *a, const float *b,
                                  const float *c, const float *p)
    -> cuda::std::array<float, 3> {
  const auto ratio = [](float num, float den) {
    return den != 0.f ? num / den : 0.f;
  };
  const auto ab = vec3::sub(b, a);
  const auto ac = vec3::sub(c, a);
  const auto ap = vec3::sub(p, a);
  const float d1 = vec3::dot(ab.data(), ap.data());
  const float d2 = vec3::dot(ac.data(), ap.data());
  if (d1 <= 0.f && d2 <= 0.f) {
    return {1.f, 0.f, 0.f};
  }
  const auto bp = vec3::sub(p, b);
  const float d3 = vec3::dot(ab.data(), bp.data());
  const float d4 = vec3::dot(ac.data(), bp.data());
  if (d3 >= 0.f && d4 <= d3) {
    return {0.f, 1.f, 0.f};
  }
  const float vc = d1 * d4 - d3 * d2;
  if (vc <= 0.f && d1 >= 0.f && d3 <= 0.f) {
    const float v = ratio(d1, d1 - d3);
    return {1.f - v, v, 0.f};
  }
  const auto cp = vec3::sub(p, c);
  const float d5 = vec3::dot(ab.data(), cp.data());
  const float d6 = vec3::dot(ac.data(), cp.data());
  if (d6 >= 0.f && d5 <= d6) {
    return {0.f, 0.f, 1.f};
  }
  const float vb = d5 * d2 - d1 * d6;
  if (vb <= 0.f && d2 >= 0.f && d6 <= 0.f) {
    const float w = ratio(d2, d2 - d6);
    return {1.f - w, 0.f, w};
  }
  const float va = d3 * d6 - d5 * d4;
  if (va <= 0.f && d4 >= d3 && d5 >= d6) {
    const float w = ratio(d4 - d3, (d4 - d3) + (d5 - d6));
    return {0.f, 1.f - w, w};
  }
  const float den = va + vb + vc;
  if (den == 0.f) {
    return {1.f, 0.f, 0.f};
  }
  const float v = vb / den;
  const float w = vc / den;
  return {1.f - v - w, v, w};
}

}  // namespace tri3
