# CLAUDE.md

## Code organization

- `del-geo-core` is the home of primitive-wise operations: computations on a single geometric primitive such as a point, line/edge, triangle, or tetrahedron (e.g., an analytic kernel integral over a triangle, a point-source kernel evaluation).
- Name modules after the primitive and dimension, optionally followed by the topic (e.g., `tri3.rs`, `edge2.rs`, `tri3_kelvinlet.rs`, `point3_kelvinlet.rs`).
- The number after a primitive name is the spatial dimension, not the number of nodes. Use the suffix `q` for quadratic elements (e.g., the 10-node tetrahedron is `tetq.rs`, not `tet10.rs`).
- Mesh-level operations (topology, BVH, iteration over many elements) belong to `del-msh` (at `../del-msh`), which calls the functions here.
- Take plain arrays (e.g., `&[T; 3]`, `&[[T; 3]; 3]`) as arguments rather than types defined in downstream crates.
- Keep the file names and the function names in `del-geo-cpp-headers` and `del-geo-core` corresponding to each other as much as possible (e.g., `hemisphere::sample_cos_weighted` is in both `hemisphere.h` and `hemisphere.rs`).

## Committing changes

When asked to commit, follow these steps in order:

1. Run `cargo fmt`.
2. Run `cargo clippy --all-targets -- -D warnings`.
   - If it reports warnings or errors, abort and ask the user to fix automatically.
3. Stage all changes, including new and deleted files, with `git add -A`.
4. Commit with a message that summarizes the changes:
   - First line: a concise summary of about 50 characters, in English, imperative mood
     (e.g. "Add BVH refit for deformed meshes").
   - If needed, add a blank line followed by bullet points explaining what changed and why.

## Pushing changes

**Do not push unless the user explicitly says "push". Exception: the "Version up" procedure may push a tag.**

When asked to push:

1. First execute the procedure in "Committing changes".
2. Run `git push`.


## Version up

1. Check if `cargo publish` is possible by looking at the dependencies in Cargo.toml files. The dependent crate should be published in crates io.
2. Commit the change following "committing changes", abort if there is any errors
3. Check GitHub and check the CI passes or not. If CI does not succeed, abort. 
4. Increment the version for "del-geo-core" and "del-geo-cpp-headers".
5. create the tag with the version name (e.g., "v0.1.50") and push the tag
6. Check GitHub and check the CI passes or not. If CI does not succeed, abort. 
7. Generate release note in mark down format such that the user can put it on GitHub. 