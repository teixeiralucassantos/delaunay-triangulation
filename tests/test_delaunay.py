import random

from delaunay_triangulation import triangulate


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


def _count_empty_circumcircle_violations(points, triangles):
    violations = 0
    for triangle in triangles:
        circle = _circumcircle(*triangle)
        if circle is None:
            continue
        (cx, cy), radius_sq = circle
        for point in points:
            if point in triangle:
                continue
            dist_sq = (point[0] - cx) ** 2 + (point[1] - cy) ** 2
            if dist_sq < radius_sq - 1e-6:
                violations += 1
    return violations


class TestTriangulate:
    def test_a_unit_square_produces_exactly_two_triangles_using_all_four_points(self):
        square = [(0, 0), (1, 0), (0, 1), (1, 1)]
        triangles = triangulate(square)
        assert len(triangles) == 2
        used = set()
        for t in triangles:
            used.update(t)
        assert used == set(square)

    def test_random_point_sets_satisfy_the_empty_circumcircle_property(self):
        """The strongest available correctness check: the Delaunay
        property (no point lies inside any triangle's
        circumcircle) is re-verified by an independently written
        circumcircle computation and brute-force point check,
        across many random point sets."""
        rng = random.Random(14)
        for _ in range(15):
            points = list(
                {(round(rng.uniform(0, 10), 2), round(rng.uniform(0, 10), 2)) for _ in range(12)}
            )
            if len(points) < 3:
                continue
            triangles = triangulate(points)
            assert _count_empty_circumcircle_violations(points, triangles) == 0
            for triangle in triangles:
                for vertex in triangle:
                    assert vertex in points

    def test_fewer_than_three_points_produces_no_triangles(self):
        assert triangulate([(0, 0), (1, 1)]) == []
