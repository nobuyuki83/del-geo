#pragma once
#include <cuda/std/array>
#include <cuda/std/optional>

namespace mat3_col_major {

__device__ auto transform_homogeneous(const float *transform, const float *x)
    -> cuda::std::array<float, 2> {
  const float y0 = transform[0] * x[0] + transform[3] * x[1] + transform[6];
  const float y1 = transform[1] * x[0] + transform[4] * x[1] + transform[7];
  const float y2 = transform[2] * x[0] + transform[5] * x[1] + transform[8];
  return {y0 / y2, y1 / y2};
}

__device__ auto from_vec3_to_skew_mat(const float *v)
    -> cuda::std::array<float, 9> {
  return {0., v[2], -v[1], -v[2], 0., v[0], v[1], -v[0], 0.};
}

__device__ auto mult_mat(const float *a, const float *b)
    -> cuda::std::array<float, 9> {
  cuda::std::array<float, 9> o;
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      o[i + j * 3] = 0.;
      for (int k = 0; k < 3; ++k) {
        o[i + j * 3] += a[i + k * 3] * b[k + j * 3];
      }
    }
  }
  return o;
}

__device__ auto mult_vec(const float *a, const float *b)
    -> cuda::std::array<float, 3> {
  return {a[0] * b[0] + a[3] * b[1] + a[6] * b[2],
          a[1] * b[0] + a[4] * b[1] + a[7] * b[2],
          a[2] * b[0] + a[5] * b[1] + a[8] * b[2]};
}

__device__ auto try_inverse(const float *b)
    -> cuda::std::optional<cuda::std::array<float, 9>> {
  const float det = b[0] * b[4] * b[8] + b[3] * b[7] * b[2] +
                    b[6] * b[1] * b[5] - b[0] * b[7] * b[5] -
                    b[6] * b[4] * b[2] - b[3] * b[1] * b[8];
  if (det == 0.f) {
    return {};
  }
  float inv_det = 1.f / det;
  return cuda::std::array<float, 9>{
      inv_det * (b[4] * b[8] - b[5] * b[7]),
      inv_det * (b[2] * b[7] - b[1] * b[8]),
      inv_det * (b[1] * b[5] - b[2] * b[4]),
      inv_det * (b[5] * b[6] - b[3] * b[8]),
      inv_det * (b[0] * b[8] - b[2] * b[6]),
      inv_det * (b[2] * b[3] - b[0] * b[5]),
      inv_det * (b[3] * b[7] - b[4] * b[6]),
      inv_det * (b[1] * b[6] - b[0] * b[7]),
      inv_det * (b[0] * b[4] - b[1] * b[3]),
  };
}

/// Return a 2x3 matrix with column major storage by throwing away the last row
__device__ auto to_mat2x3_col_major_xy(const float *m)
    -> cuda::std::array<float, 6> {
  return {m[0], m[1], m[3], m[4], m[6], m[7]};
}

__device__ auto transpose(const float *b)
    -> cuda::std::array<float, 9> {
  return {
      b[0], b[3], b[6],
      b[1], b[4], b[7],
      b[2], b[5], b[8]
  };
}

/// Rotation matrix closest to the matrix `f` in Frobenius norm.
/// See `del_geo_core::mat3_col_major::closest_rotation`
__device__ auto closest_rotation(const float *f)
    -> cuda::std::array<float, 9> {
  // The quaternion is ordered as `[w, x, y, z]`
  const float wx = f[5] - f[7], wy = f[6] - f[2], wz = f[1] - f[3];
  const float xy = f[3] + f[1], xz = f[6] + f[2], yz = f[7] + f[5];
  float a[4][4] = {{f[0] + f[4] + f[8], wx, wy, wz},
                   {wx, f[0] - f[4] - f[8], xy, xz},
                   {wy, xy, f[4] - f[0] - f[8], yz},
                   {wz, xz, yz, f[8] - f[0] - f[4]}};
  // the rows are the eigenvectors
  float q[4][4] = {{1.f, 0.f, 0.f, 0.f},
                   {0.f, 1.f, 0.f, 0.f},
                   {0.f, 0.f, 1.f, 0.f},
                   {0.f, 0.f, 0.f, 1.f}};
  float sqnrm = 0.f;
  for (int i = 0; i < 4; ++i) {
    for (int j = 0; j < 4; ++j) {
      sqnrm += a[i][j] * a[i][j];
    }
  }
  constexpr float eps = 1.1920929e-7f;
  for (int i_sweep = 0; i_sweep < 10; ++i_sweep) {
    float off = 0.f;
    for (int i = 0; i < 3; ++i) {
      for (int j = i + 1; j < 4; ++j) {
        off += a[i][j] * a[i][j];
      }
    }
    if (off <= eps * eps * sqnrm) {
      break;
    }
    for (int i = 0; i < 3; ++i) {
      for (int j = i + 1; j < 4; ++j) {
        if (a[i][j] == 0.f) {
          continue;
        }
        const float theta = (a[j][j] - a[i][i]) / (2.f * a[i][j]);
        const float t =
            copysignf(1.f / (fabsf(theta) + sqrtf(theta * theta + 1.f)), theta);
        const float c = 1.f / sqrtf(t * t + 1.f);
        const float s = t * c;
        for (int k = 0; k < 4; ++k) {
          const float aki = a[k][i], akj = a[k][j];
          a[k][i] = c * aki - s * akj;
          a[k][j] = s * aki + c * akj;
        }
        for (int k = 0; k < 4; ++k) {
          const float aik = a[i][k], ajk = a[j][k];
          a[i][k] = c * aik - s * ajk;
          a[j][k] = s * aik + c * ajk;
          const float qik = q[i][k], qjk = q[j][k];
          q[i][k] = c * qik - s * qjk;
          q[j][k] = s * qik + c * qjk;
        }
      }
    }
  }
  int i = 0;
  for (int j = 1; j < 4; ++j) {
    if (a[j][j] > a[i][i]) {
      i = j;
    }
  }
  const float w = q[i][0], x = q[i][1], y = q[i][2], z = q[i][3];
  const float s = 2.f / (w * w + x * x + y * y + z * z);
  return {1.f - s * (y * y + z * z), s * (x * y + w * z), s * (x * z - w * y),
          s * (x * y - w * z), 1.f - s * (x * x + z * z), s * (y * z + w * x),
          s * (x * z + w * y), s * (y * z - w * x), 1.f - s * (x * x + y * y)};
}

/// `m += s * a * b^T`
__device__ void add_in_place_scaled_outer_product(float *m, float s,
                                                  const float *a,
                                                  const float *b) {
  for (int j = 0; j < 3; ++j) {
    for (int i = 0; i < 3; ++i) {
      m[i + j * 3] += s * a[i] * b[j];
    }
  }
}

}  // namespace mat3_col_major
