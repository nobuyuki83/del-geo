pub struct Headers {}

pub const HEADERS: Headers = Headers {};

impl Headers {
    pub fn get(&self, idx: usize) -> Option<(&str, &str)> {
        [
            ("aabb.h", include_str!("aabb.h")),
            ("aabb2.h", include_str!("aabb2.h")),
            ("aabb3.h", include_str!("aabb3.h")),
            ("edge2.h", include_str!("edge2.h")),
            ("edge3.h", include_str!("edge3.h")),
            ("hemisphere.h", include_str!("hemisphere.h")),
            ("hex.h", include_str!("hex.h")),
            ("mat2_sym.h", include_str!("mat2_sym.h")),
            ("mat2x3_col_major.h", include_str!("mat2x3_col_major.h")),
            ("mat3_col_major.h", include_str!("mat3_col_major.h")),
            ("mat3_array_of_rows.h", include_str!("mat3_array_of_rows.h")),
            ("mat4_col_major.h", include_str!("mat4_col_major.h")),
            ("point3_kelvinlet.h", include_str!("point3_kelvinlet.h")),
            ("prism.h", include_str!("prism.h")),
            ("pyramid.h", include_str!("pyramid.h")),
            ("quaternion.h", include_str!("quaternion.h")),
            ("tet.h", include_str!("tet.h")),
            ("tri2.h", include_str!("tri2.h")),
            ("tri3.h", include_str!("tri3.h")),
            ("tri3_kelvinlet.h", include_str!("tri3_kelvinlet.h")),
            ("vec2.h", include_str!("vec2.h")),
            ("vec3.h", include_str!("vec3.h")),
        ]
        .get(idx)
        .copied()
    }

    pub fn write_files(&self, path_out_dir: &std::path::Path) {
        for header_idx in 0.. {
            use std::io::Write;
            let Some((header_name, header_content)) = self.get(header_idx) else {
                break;
            };
            let path = path_out_dir.join(header_name);
            let mut output = std::fs::File::create(path).unwrap();
            write!(output, "{header_content}").unwrap();
        }
    }
}
