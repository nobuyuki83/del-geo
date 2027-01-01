#![allow(clippy::needless_range_loop)]
/*
vec < mat < aabb < obb <
line < ray < edge <
plane < tri < quad <
sphere < tet
*/

pub mod aabb;
pub mod aabb2;
pub mod aabb3;
pub mod range;

pub mod curve_linear_coords;
pub mod mat2x3_col_major;

pub mod mat3_array_of_rows;
pub mod mat3_col_major;
pub mod mat4_col_major;
pub mod obb3;
pub mod vec2;
pub mod vec3;
pub mod vec3_4rotsym;
pub mod vec3_axisangle;
//
pub mod barrier;
pub mod bezier_cubic;
pub mod bezier_cubic_with_radius;
pub mod bezier_quadratic;
pub mod ccd2;
pub mod ccd3;
pub mod circle2;
pub mod edge;
pub mod edge2;
pub mod edge3;
pub mod edgehinge3;
pub mod eqn_elastoplastic;
pub mod eqn_elastoplastic_shell;
pub mod eqn_navierstokes;
pub mod eqn_poisson;
pub mod eqn_solidhyper;
pub mod eqn_solidlinear;
pub mod eqn_stokes;
mod expansion;
pub mod framehinge3;
pub mod hemisphere;
pub mod hex;
pub mod line2;
pub mod mat2_col_major;
pub mod mat2_sym;
pub mod mat3_array_of_cols;
pub mod mat3_row_major;
pub mod mat3_sym;
pub mod mat3x4_array_of_cols;
pub mod mat3x4_col_major;
pub mod matn_col_major;
pub mod matn_row_major;
pub mod ndc;
pub mod obb2;
pub mod plane;
pub mod point2_contact;
pub mod point3_contact;
pub mod point3_kelvinlet;
pub mod polynomial_root;
pub mod prism;
pub mod pyramid;
pub mod quad2;
pub mod quad3;
pub mod quadrature_line;
pub mod quadrature_tri;
pub mod quadric3;
pub mod quaternion;
pub mod sphere;
pub mod spherical_harmonics;
pub mod tet;
pub mod tetq;
pub mod tri;
pub mod tri2;
pub mod tri2_dkt;
pub mod tri2_mitc;
pub mod tri2_scanline;
pub mod tri3;
pub mod tri3_cst;
pub mod tri3_dkt;
pub mod tri3_kelvinlet;
pub mod trihinge3;
pub mod unit2;
pub mod uvec3;
pub mod vec4;
pub mod vecn;
pub mod view_projection;
pub mod view_rotation;
