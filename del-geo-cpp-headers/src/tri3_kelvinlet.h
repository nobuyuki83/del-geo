#pragma once
#include <cfloat>
#include <cuda/std/array>

#include "vec3.h"

/// Analytically integrated, unregularized 3D Kelvinlet on a flat triangle.
/// CUDA port of `del_geo_core::tri3_kelvinlet` (float only).
///
/// Density is scalar, interpolated linearly from its three vertex values.
/// Force per unit area is density(y) * f; displacement is kernel(x) * f.
/// Matrices are row-major: kernel[row][column].
/// Supports points on the triangle, including its edges and vertices, by analytic limits.
namespace tri3_kelvinlet {

__device__ auto asinh_scaled(float t, float q) -> float {
  const float ratio = t / q;
  if (isfinite(ratio)) {
    return asinhf(ratio);
  }
  return copysignf(1.f, t) * (logf(fabsf(t)) - logf(q) + 0.69314718056f);
}

/// Integrated elastic Green tensor of the triangle (`p0`, `p1`, `p2`) with the
/// vertex densities `density`, evaluated at `x`.
/// `mu` is the shear modulus (> 0); `nu` is Poisson's ratio (-1 < nu <= 0.5).
/// Returns false (and leaves `kernel` untouched) for a degenerate triangle or invalid inputs.
__device__ auto evaluate_kernel(
    const float *p0,
    const float *p1,
    const float *p2,
    const float density[3],
    const float *x,
    float mu,
    float nu,
    float kernel[3][3]) -> bool
{
  if (!(mu > 0.f) || !(nu > -1.f) || !(nu <= 0.5f)) {
    return false;
  }
  const auto a = vec3::sub(p1, p0);
  const auto b = vec3::sub(p2, p0);
  const auto ba = vec3::sub(b.data(), a.data());
  const float len_scale =
      fmaxf(fmaxf(vec3::norm(a.data()), vec3::norm(b.data())), vec3::norm(ba.data()));
  if (!isfinite(len_scale) || len_scale == 0.f) {
    return false;
  }
  const float inv_len = 1.f / len_scale;
  float v[3][3];
  for (int i = 0; i < 3; ++i) {
    v[0][i] = 0.f;
    v[1][i] = a[i] * inv_len;
    v[2][i] = b[i] * inv_len;
  }
  float xr[3];
  for (int i = 0; i < 3; ++i) {
    xr[i] = (x[i] - p0[i]) * inv_len;
  }
  const auto normal = vec3::cross(v[1], v[2]);
  const float area2 = vec3::norm(normal.data());
  if (area2 <= 64.f * FLT_EPSILON) {
    return false;
  }
  const auto n = vec3::scale(normal.data(), 1.f / area2);
  float g[3];
  {
    const auto c2n = vec3::cross(v[2], n.data());
    const auto nc1 = vec3::cross(n.data(), v[1]);
    for (int i = 0; i < 3; ++i) {
      g[i] = (c2n[i] * (density[1] - density[0]) + nc1[i] * (density[2] - density[0])) / area2;
    }
  }
  float h = vec3::dot(xr, n.data());
  // Snap only roundoff-sized plane distances. This is not blob regularization.
  if (fabsf(h) <= 8.f * FLT_EPSILON * (1.f + vec3::norm(xr))) {
    h = 0.f;
  }
  float p[3];
  for (int i = 0; i < 3; ++i) {
    p[i] = xr[i] - n[i] * h;
  }
  const float c = density[0] + vec3::dot(g, p);
  //
  float sum_dl = 0.f;
  float j_vec[3] = {0.f, 0.f, 0.f};
  float h_d[3] = {0.f, 0.f, 0.f};
  float h2_b[3] = {0.f, 0.f, 0.f};
  float m_mat[3][3] = {{0.f, 0.f, 0.f}, {0.f, 0.f, 0.f}, {0.f, 0.f, 0.f}};
  for (int k = 0; k < 3; ++k) {
    const float *va = v[k];
    const float *vb = v[(k + 1) % 3];
    const auto edge = vec3::sub(vb, va);
    const auto e = vec3::scale(edge.data(), 1.f / vec3::norm(edge.data()));
    const auto m = vec3::cross(e.data(), n.data());
    const auto ap = vec3::sub(va, p);
    const auto bp = vec3::sub(vb, p);
    const float d = vec3::dot(ap.data(), m.data());
    const float t0 = vec3::dot(ap.data(), e.data());
    const float t1 = vec3::dot(bp.data(), e.data());
    const float q = hypotf(h, d);
    const float q2 = q * q;
    const float r0 = hypotf(t0, q);
    const float r1 = hypotf(t1, q);
    float l = 0.f;
    float q2_l = 0.f;
    if (q != 0.f) {
      // L may diverge at q == 0, but all its coefficients vanish there.
      l = asinh_scaled(t1, q) - asinh_scaled(t0, q);
      q2_l = q2 * l;
    }
    const float a_edge = r1 - r0;
    const float e_edge = 0.5f * (t1 * r1 - t0 * r0 + q2_l);
    const float ce = c + d * vec3::dot(g, m.data());
    const float ge = vec3::dot(g, e.data());
    const float ze = ce * a_edge + ge * (e_edge - q2_l);
    const float zm = d * (ce * l + ge * a_edge);
    sum_dl += d * l;
    for (int i = 0; i < 3; ++i) {
      j_vec[i] += m[i] * e_edge;
      // Accumulate only products needed in the final tensor: no infinity*0.
      h_d[i] += m[i] * h * (ce * l + ge * a_edge);
      h2_b[i] += m[i] * h * h * l;
    }
    for (int i = 0; i < 3; ++i) {
      const float z_i = e[i] * ze + m[i] * zm;
      for (int j = 0; j < 3; ++j) {
        m_mat[i][j] += z_i * m[j];
      }
    }
  }
  // solid angle (only h * omega enters the formulas; its planar limit is zero)
  float omega = 0.f;
  if (h != 0.f) {
    const auto r0 = vec3::sub(xr, v[0]);
    const auto r1 = vec3::sub(xr, v[1]);
    const auto r2 = vec3::sub(xr, v[2]);
    const float l0 = vec3::norm(r0.data());
    const float l1 = vec3::norm(r1.data());
    const float l2 = vec3::norm(r2.data());
    const float numerator = h * area2;
    const float denominator = l0 * l1 * l2 + vec3::dot(r0.data(), r1.data()) * l2 +
                              vec3::dot(r1.data(), r2.data()) * l0 +
                              vec3::dot(r2.data(), r0.data()) * l1;
    omega = 2.f * atan2f(numerator, denominator);
  }
  const float pot0 = sum_dl - h * omega;
  const float potential = c * pot0 + vec3::dot(g, j_vec);
  float h_v[3];
  for (int i = 0; i < 3; ++i) {
    h_v[i] = g[i] * h * pot0 - h_d[i];
  }
  const float w = c * h * omega - vec3::dot(g, h2_b);
  const float coefficient = (1.f / mu) / (16.f * 3.14159265358979f * (1.f - nu));
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      const float sym =
          0.5f * (m_mat[i][j] + m_mat[j][i] - j_vec[i] * g[j] - g[i] * j_vec[j]);
      const float hij = (potential - w) * n[i] * n[j] + sym + n[i] * h_v[j] + h_v[i] * n[j];
      const float diagonal = (i == j) ? 4.f * (1.f - nu) * potential : 0.f;
      kernel[i][j] = len_scale * coefficient * (diagonal - hij);
    }
  }
  return true;
}

/// Displacement at `xyz` from the triangle (`p0`, `p1`, `p2`) whose force density
/// is linearly interpolated from the vertex values `rhs0`, `rhs1`, `rhs2`.
/// A degenerate triangle contributes zero.
__device__ auto eval_lhs_triangle_kelvinlet(
    const float *p0,
    const float *p1,
    const float *p2,
    const float *rhs0,
    const float *rhs1,
    const float *rhs2,
    const float *xyz,
    float mu,
    float nu) -> cuda::std::array<float, 3>
{
  cuda::std::array<float, 3> lhs = {0.f, 0.f, 0.f};
  const float *node2rhs[3] = {rhs0, rhs1, rhs2};
  for (int i_node = 0; i_node < 3; ++i_node) {
    float density[3] = {0.f, 0.f, 0.f};
    density[i_node] = 1.f;
    float kernel[3][3];
    if (!evaluate_kernel(p0, p1, p2, density, xyz, mu, nu, kernel)) {
      continue;
    }
    const float *rhs = node2rhs[i_node];
    for (int i = 0; i < 3; ++i) {
      lhs[i] += kernel[i][0] * rhs[0] + kernel[i][1] * rhs[1] + kernel[i][2] * rhs[2];
    }
  }
  return lhs;
}

}  // namespace tri3_kelvinlet
