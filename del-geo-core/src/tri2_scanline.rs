/// Iterator over the pixels covered by a 2D triangle, in scanline order.
///
/// Pixel `[ix, iy]` occupies `[ix, ix+1) x [iy, iy+1)`, and it is yielded when its center
/// `(ix+0.5, iy+0.5)` lies inside the triangle (up to a small epsilon). Pixels are yielded
/// row by row (increasing `iy`), and left to right (increasing `ix`) within each row.
/// The vertex winding (CW or CCW) does not matter.
///
/// The coverage test is slightly conservative: pixels whose centers lie exactly on, or
/// within about `5e-4` of, an edge may be included. Callers that need an exact test should
/// re-check each pixel center, e.g. with `crate::tri2::is_inside`.
pub struct TriangleScanlineIter {
    v0: [f32; 2],
    v1: [f32; 2],
    v2: [f32; 2],

    // 現在の走査線
    py: i32,
    y_end: i32,

    // 現在のスキャンライン内の x 範囲
    cur_x: i32,
    x_end: i32,

    // 今のスキャンラインが有効か
    has_span: bool,
}

impl TriangleScanlineIter {
    /// Creates an iterator over the pixels covered by the triangle `(v0, v1, v2)`.
    ///
    /// The vertices are given in pixel coordinates.
    pub fn new(v0: [f32; 2], v1: [f32; 2], v2: [f32; 2]) -> Self {
        let min_y = v0[1].min(v1[1]).min(v2[1]);
        let max_y = v0[1].max(v1[1]).max(v2[1]);

        // Rows whose center `py+0.5` is in `[min_y, max_y]`: `py` goes from
        // `ceil(min_y-0.5)` to `floor(max_y-0.5)`. The range is widened by `EPS_Y` so that
        // a row whose center touches a top or bottom vertex is not lost to f32 rounding.
        // Rows with no span are skipped in `setup_span`.
        const EPS_Y: f32 = 5e-4;
        let py_start = (min_y - 0.5 - EPS_Y).ceil() as i32;
        let py_end = (max_y - 0.5 + EPS_Y).floor() as i32;

        Self {
            v0,
            v1,
            v2,
            py: py_start,
            y_end: py_end,
            cur_x: 0,
            x_end: -1,
            has_span: false,
        }
    }

    /// Returns the x-coordinate where the edge `p0`-`p1` crosses the horizontal line at
    /// height `y`, or `None` if the edge does not reach that height.
    ///
    /// A horizontal edge returns `None`. The two non-horizontal edges that meet at its
    /// endpoints already give the span.
    fn edge_intersect(p0: [f32; 2], p1: [f32; 2], y: f32) -> Option<f32> {
        if (p1[1] - p0[1]).abs() < f32::EPSILON {
            return None;
        }
        let ymin = p0[1].min(p1[1]);
        let ymax = p0[1].max(p1[1]);

        // Both ends are inclusive, and the range is widened by `EPS_E`, so a scanline that
        // passes through a vertex hits both edges meeting there. If `y` is slightly outside
        // the edge, `t` is slightly outside [0,1] and the extrapolated x stays close to
        // the vertex.
        const EPS_E: f32 = 5e-4;
        if y < ymin - EPS_E || y > ymax + EPS_E {
            return None;
        }

        let t = (y - p0[1]) / (p1[1] - p0[1]);
        Some(p0[0] + t * (p1[0] - p0[0]))
    }

    /// Moves to the first row at or after `self.py` that has a non-empty span of covered
    /// pixels, and stores that span in `cur_x..=x_end`.
    ///
    /// Sets `has_span = false` when no rows remain.
    fn setup_span(&mut self) {
        self.has_span = false;

        while self.py <= self.y_end {
            let scan_y = self.py as f32 + 0.5;
            let mut xs = [0.0f32; 3];
            let mut count = 0;

            if let Some(x) = Self::edge_intersect(self.v0, self.v1, scan_y) {
                xs[count] = x;
                count += 1;
            }
            if let Some(x) = Self::edge_intersect(self.v1, self.v2, scan_y) {
                xs[count] = x;
                count += 1;
            }
            if let Some(x) = Self::edge_intersect(self.v2, self.v0, scan_y) {
                xs[count] = x;
                count += 1;
            }

            if count >= 2 {
                xs[..count].sort_by(|a, b| a.partial_cmp(b).unwrap());

                let x_left = xs[0];
                let x_right = xs[count - 1];

                // pixel (ix, iy) is covered if its center (ix+0.5, iy+0.5) is inside the triangle.
                // A pixel ix is covered on this scanline when ix+0.5 is in [x_left, x_right],
                // i.e. ix >= ceil(x_left - 0.5) and ix <= floor(x_right - 0.5).
                // A small epsilon is added/subtracted before floor/ceil to avoid missing boundary
                // pixels when f32 rounding places the intersection just short of a .5 boundary.
                // The downstream barycentric check filters any falsely included pixels.
                const EPS: f32 = 5e-4;
                let x_start = (x_left - 0.5 - EPS).ceil() as i32;
                let x_end = (x_right - 0.5 + EPS).floor() as i32;

                if x_start <= x_end {
                    self.cur_x = x_start;
                    self.x_end = x_end;
                    self.has_span = true;
                    return;
                }
            }

            self.py += 1;
        }
    }
}

impl Iterator for TriangleScanlineIter {
    type Item = [i32; 2];

    fn next(&mut self) -> Option<Self::Item> {
        loop {
            if self.has_span && self.cur_x <= self.x_end {
                let px = self.cur_x;
                let py = self.py;
                self.cur_x += 1;
                return Some([px, py]);
            }

            // 次のスキャンラインへ
            self.py += if self.has_span { 1 } else { 0 };
            self.setup_span();

            if !self.has_span {
                return None;
            }
        }
    }
}

#[test]
fn test0() {
    let v0 = [2.0f32, 1.0];
    let v1 = [8.0f32, 3.0];
    let v2 = [4.0f32, 7.0];

    use std::collections::HashSet;
    let sign = crate::tri2::area(&v0, &v1, &v2).signum();
    let pixels_inside: HashSet<_> = TriangleScanlineIter::new(v0, v1, v2).collect();
    for p in &pixels_inside {
        let q = [p[0] as f32 + 0.5, p[1] as f32 + 0.5];
        assert!(crate::tri2::is_inside(&v0, &v1, &v2, &q, sign).is_some());
    }

    let pixels_outside: HashSet<[i32; 2]> = pixels_inside
        .iter()
        .flat_map(|p| {
            [
                [p[0] - 1, p[1]],
                [p[0] + 1, p[1]],
                [p[0], p[1] - 1],
                [p[0], p[1] + 1],
            ]
        })
        .filter(|p| !pixels_inside.contains(p))
        .collect();
    for p in &pixels_outside {
        let q = [p[0] as f32 + 0.5, p[1] as f32 + 0.5];
        assert!(
            crate::tri2::is_inside(&v0, &v1, &v2, &q, sign).is_none(),
            "adjacent pixel ({},{}) is inside the triangle",
            p[0],
            p[1]
        );
    }
}
