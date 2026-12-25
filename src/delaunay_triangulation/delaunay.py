"""A Delaunay triangulation builder - built from scratch -
implements the Bowyer-Watson incremental algorithm: points are
added one at a time, and whenever a new point falls inside the
circumcircle of an existing triangle, that triangle (and any other
whose circumcircle also contains the new point) is removed and
re-triangulated with the new point, preserving the triangulation's
defining property throughout.

## Why the empty-circumcircle property is checked directly, not
approximated by angle or edge-length heuristics

A triangulation is Delaunay exactly when no point lies inside any
triangle's circumcircle - this is the literal mathematical
definition, not one of several equally valid heuristics. Checking
circumcircle containment directly, as `_in_circumcircle` does, is
therefore computing the actual defining condition rather than a
proxy for it; any triangle that fails this check is provably not
part of a valid Delaunay triangulation.

## Why a point removes every triangle whose circumcircle contains
it, not just the first one found

When a new point lands inside more than one existing triangle's
circumcircle, keeping any of those triangles would leave a point
inside a circumcircle, directly violating the Delaunay property.
`_bowyer_watson` collects every "bad" triangle in one pass over the
current triangulation before removing any of them, so the retriangulation
step that follows starts from a clean slate with no invalid triangle left behind.

## Why a surrounding super-triangle is added before any real point

The incremental algorithm needs some starting triangle to begin
removing and replacing - without one, there's nothing yet to check
new points against. A single triangle large enough to contain every
real point gives the algorithm that starting triangulation; its own
vertices are discarded from the final result once every real point
has been inserted, since they were never part of the actual point set.
"""

from __future__ import annotations

__all__ = ["triangulate"]


def _circumcircle(a, b, c):
    ax, ay = a
    bx, by = b
    cx, cy = c

    d = 2 * (ax * (by - cy) + bx * (cy - ay) + cx * (ay - by))
    if d == 0:
        return None

    ux = (
        (ax ** 2 + ay ** 2) * (by - cy)
        + (bx ** 2 + by ** 2) * (cy - ay)
        + (cx ** 2 + cy ** 2) * (ay - by)
    ) / d
    uy = (
        (ax ** 2 + ay ** 2) * (cx - bx)
        + (bx ** 2 + by ** 2) * (ax - cx)
        + (cx ** 2 + cy ** 2) * (bx - ax)
    ) / d

    radius_sq = (ax - ux) ** 2 + (ay - uy) ** 2
    return (ux, uy), radius_sq


def _in_circumcircle(point, triangle):
    circle = _circumcircle(*triangle)
    if circle is None:
        return False
    (cx, cy), radius_sq = circle
    px, py = point
    return (px - cx) ** 2 + (py - cy) ** 2 < radius_sq - 1e-9


def _super_triangle(points):
    min_x = min(p[0] for p in points)
    max_x = max(p[0] for p in points)
    min_y = min(p[1] for p in points)
    max_y = max(p[1] for p in points)
    dx, dy = max_x - min_x, max_y - min_y
    delta = max(dx, dy, 1) * 10

    return (
        (min_x - delta, min_y - delta),
        (min_x + 2 * delta + dx, min_y - delta),
        (min_x - delta, min_y + 2 * delta + dy),
    )


def _edges(triangle):
    a, b, c = triangle
    return [(a, b), (b, c), (c, a)]


def triangulate(points):
    """Returns the Delaunay triangulation of `points` (a list of
    `(x, y)` tuples) as a list of triangles, each a tuple of three
    of the input points."""
    points = list(points)
    if len(points) < 3:
        return []

    super_tri = _super_triangle(points)
    triangles = [super_tri]

    for point in points:
        bad_triangles = [t for t in triangles if _in_circumcircle(point, t)]

        edge_count = {}
        for triangle in bad_triangles:
            for edge in _edges(triangle):
                key = frozenset(edge)
                edge_count[key] = edge_count.get(key, 0) + 1
        boundary = [edge for triangle in bad_triangles for edge in _edges(triangle)
                    if edge_count[frozenset(edge)] == 1]

        triangles = [t for t in triangles if t not in bad_triangles]

        for a, b in boundary:
            triangles.append((a, b, point))

    super_vertices = set(super_tri)
    return [t for t in triangles if not (set(t) & super_vertices)]
