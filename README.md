# delaunay-triangulation

A Delaunay triangulation builder - built entirely from scratch -
implements the Bowyer-Watson incremental algorithm: points are
added one at a time, and whenever a new point falls inside the
circumcircle of an existing triangle, that triangle (and any other
whose circumcircle also contains the new point) is removed and
re-triangulated with the new point.

## Decisions worth knowing

- **The empty-circumcircle property is checked directly, not
  approximated by angle or edge-length heuristics**: a
  triangulation is Delaunay exactly when no point lies inside any
  triangle's circumcircle - this is the literal definition, and
  `_in_circumcircle` computes that condition directly.
- **A point removes every triangle whose circumcircle contains it,
  not just the first one found**: keeping any other "bad" triangle
  would leave a point inside a circumcircle, directly violating the
  property - so every bad triangle is collected in one pass before
  any are removed and re-triangulated.
- **A surrounding super-triangle is added before any real point**:
  the incremental algorithm needs a starting triangulation to begin
  removing and replacing triangles against; its vertices are
  discarded from the final result once every real point has been
  inserted.

## Usage

```python
from delaunay_triangulation import triangulate

triangles = triangulate(points)  # list of (x, y) tuples
```

## Tests

`pytest` (3 tests, one running 15 random point-set trials) plus an
end-to-end demo: 20 random points triangulated with the Delaunay
property independently re-verified across every triangle against
every other point.

- `test_random_point_sets_satisfy_the_empty_circumcircle_property`
  is the strongest available correctness check - the Delaunay
  property is re-verified by an independently written circumcircle
  computation and brute-force point check, not by trusting the
  algorithm's own internal logic.

## Known limitations

- Collinear or duplicate points can produce degenerate (zero-area)
  circumcircles, handled by skipping them rather than attempting a
  specialized degenerate-case triangulation.
- No support for constrained edges (forcing specific edges to
  appear in the triangulation) or for incremental point insertion
  after the initial triangulation is built.
