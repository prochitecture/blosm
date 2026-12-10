"""Horizontal registration for perspective images. No bpy or scene writes.

Observations are vertical wall intersections. All clicks on the same edge
count once. Neither the ground level nor the estimated roof is used.
"""
from collections import Counter
from dataclasses import dataclass
from math import atan2, cos, radians, sin
import numpy as np


@dataclass(frozen=True)
class Mark:
    building: str
    corner: str
    xy: tuple
    clicks: tuple
    confidence: float = 1.


def bearing(camera, lens, pixel):
    ray = lens.ray(*pixel)
    if ray is None:
        raise ValueError('Pixel outside invertible lens domain')
    world = camera[:2, :3] @ (ray[0], -ray[1], -1.)
    if np.linalg.norm(world) < 1e-6:
        raise ValueError('Undefined horizontal bearing')
    return atan2(world[1], world[0])


def predicted_x(camera, lens, xy, row, delta=(0., 0., 0.)):
    """Intersect the distorted image of a world vertical with an observed row.

    In undistorted pinhole coordinates its line is x = a*y + b. Substituting
    into the radial model gives a polynomial of degree at most five. Keep a
    unique, forward, usable intersection, including off-frame predictions.
    """
    dx, dy, yaw = delta
    east, north = np.subtract(xy, camera[:2, 3]) - (dx, dy)
    if np.hypot(east, north) < 1.e-6:
        return None
    # Rotate target bearing back into the original camera frame.
    x = east*cos(yaw) + north*sin(yaw)
    y = north*cos(yaw) - east*sin(yaw)
    right, up, back = np.array((y, -x)) @ camera[:2, :3]
    if abs(right) < 1.e-9:
        return None
    a, b = up/right, back/right
    cx, cy = lens.center
    row_normal = (row-cy)/lens.pixels
    r2 = np.array((b*b, 2*a*b, 1+a*a))
    poly = lens.k2 * np.convolve(r2, r2)
    poly[:3] += lens.k1 * r2
    poly[0] += 1
    roots = np.polynomial.polynomial.polyroots(np.r_[-row_normal, poly])
    hits = []
    for root in roots:
        if abs(root.imag) > 1.e-7:
            continue
        yn = root.real
        xn = a*yn + b
        world = camera[:2, :3] @ (xn, -yn, -1.)
        if np.dot((x, y), world) <= 0:
            continue
        hit = lens.project(xn, yn)
        if hit is not None and abs(hit[1]-row) < .001:
            hits.append(float(hit[0]))
    return hits[0] if len(hits) == 1 else None


def residuals(camera, lens, marks, delta):
    rows = []
    for mark in marks:
        target = np.subtract(mark.xy, camera[:2, 3]) - delta[:2]
        theta = atan2(target[1], target[0]) - delta[2]
        for u, v in mark.clicks:
            expected = predicted_x(camera, lens, mark.xy, v, delta)
            phi = theta - bearing(camera, lens, (u, v))
            rows.append(dict(building=mark.building, corner=mark.corner,
                             pixel=[u, v], expected=expected,
                             gap=None if expected is None else expected-u,
                             degrees=float(np.degrees(atan2(sin(phi), cos(phi))))))
    return rows


def fit(camera, lens, marks, translate=False):
    """Huber IRLS with analytic Jacobian in scene metres and CCW radians.

    Apply fixed guardrails before evaluating held-out buildings. Report a
    rejected estimate rather than choosing a different bound on a test photo.
    """
    invalid = lambda reason: dict(reason=reason, delta=None)
    if (not np.isfinite(camera).all() or
            any(not m.clicks or not 0 < m.confidence <= 1 or
                not np.isfinite(m.xy).all() for m in marks)):
        return invalid('invalid observation')
    counts = Counter(m.building for m in marks)
    if len(counts) < 2:
        return invalid('fewer than two fitting buildings')
    if len({m.xy for m in marks}) != len(marks):
        return invalid('repeated XY corner')
    if translate and (len(marks) < 6 or len(counts) < 3):
        return invalid('need six training corners on three buildings')
    xy = np.array([m.xy for m in marks]) - camera[:2, 3]
    observed = []
    for m in marks:
        try:
            angles = [bearing(camera, lens, p) for p in m.clicks]
        except ValueError as error:
            return invalid(str(error))
        mean = np.mean(np.exp(1j*np.array(angles)))
        if abs(mean) < 1.e-6:
            return invalid('ambiguous observed bearing')
        observed.append(np.angle(mean))
    base = np.array([m.confidence/counts[m.building] for m in marks])
    # 0.35 degree Huber transition, weak zero-centred prior (6 m, 4 degrees).
    sigma = radians(.35)
    prior = np.array((6., 6., radians(4)))
    bounds = np.array((12., 12., radians(8)))
    d = np.zeros(3)
    active = slice(0 if translate else 2, 3)
    for _ in range(50):
        u, v = (xy-d[:2]).T
        rr = u*u+v*v
        if rr.min() < 1.:
            return invalid('camera coincides with a corner')
        error = np.arctan2(v, u) - observed - d[2]
        error = np.arctan2(np.sin(error), np.cos(error))
        jac = np.column_stack((v/rr, -u/rr, -np.ones(len(marks))))[:, active]
        w = np.sqrt(base * np.minimum(1., sigma/np.maximum(1.e-12, abs(error))))
        design = w[:, None] * jac
        singular = np.linalg.svd(design * prior[active], compute_uv=False)
        if singular[-1] < 1.e-8 or singular[0]/singular[-1] > 50.:
            return invalid('ill-conditioned bearings')
        reg = sigma / prior[active]
        step = np.linalg.lstsq(np.vstack((design, np.diag(reg))),
                               -np.r_[w*error, reg*d[active]], rcond=None)[0]
        d[active] += step
        d = np.clip(d, -bounds, bounds)
        if np.max(abs(step)/prior[active]) < 1.e-6:
            break
    else:
        return invalid('bound or convergence failure')
    if np.any(abs(d) >= .999*bounds):
        return invalid('correction at search bound')
    return dict(delta=d.tolist(), singular=singular.tolist(), reason=None)
