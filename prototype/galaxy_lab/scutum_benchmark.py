"""Measure the far-side Scutum–Centaurus arm at three published distances."""
import json
from math import cos, hypot, radians, sin

from .model import SUN
from .morphology import CONTINUATIONS, FAR_SCUTUM_KNOT, ArmContinuation
from .morphology_report import maser_position


TARGETS = (
    ("G007.47+0.05", 7.47, 0.05, 20.4, (18.2, 23.2), "Maser parallax used in the fit"),
    ("G034.84−00.95", 34.84, -0.95, 18.6, (17.6, 19.6), "Independent kinematic distance"),
    ("GRB 221009A dust", 53.0, 4.3, 19.0, (18.8, 19.2), "Dust distance used in the fit"),
)


def scutum_paths():
    current = tuple(arm for arm in CONTINUATIONS if arm.name == "Far Scutum–Centaurus")
    original = ArmContinuation(current[0].name, (123, 15600, 16), FAR_SCUTUM_KNOT, 470, taper_start_deg=26)
    return {"model21": (original, current[-1]), "model22": current}


def ridge_segments(arms):
    for arm in arms:
        points = tuple((x, y) for x, y, _ in arm.path())
        yield from zip(points, points[1:])


def segment_offset(point, segment):
    (x, y), (u, v) = segment
    dx, dy = u - x, v - y
    px, py = point[0] - x, point[1] - y
    fraction = min(1, max(0, (px * dx + py * dy) / (dx * dx + dy * dy)))
    return hypot(px - fraction * dx, py - fraction * dy)


def sightline_distances(segments, longitude, latitude):
    angle = radians(longitude)
    dx, dy = -cos(angle), sin(angle)
    crossings = set()
    for (x, y), (u, v) in segments:
        across = (x - SUN[0]) * dy - y * dx
        span = (u - x) * dy - (v - y) * dx
        if span:
            t = -across / span
            if -1e-10 <= t <= 1 + 1e-10:
                distance = (x - SUN[0] + t * (u - x)) * dx + (y + t * (v - y)) * dy
                if distance > 0:
                    crossings.add(round(distance / cos(radians(latitude)), 3))
    return sorted(crossings)


def scutum_comparison():
    paths = {model: tuple(ridge_segments(arms)) for model, arms in scutum_paths().items()}
    results = []
    for name, longitude, latitude, distance, interval, evidence in TARGETS:
        point = maser_position(longitude, latitude, 1 / distance)
        results.append({"target": name, "longitude_deg": longitude, "latitude_deg": latitude,
                        "published_distance_kpc": distance, "published_interval_kpc": interval,
                        "evidence": evidence, "position_pc": point,
                        "planar_offset_pc": {model: min(segment_offset(point, s) for s in segments)
                                             for model, segments in paths.items()},
                        "sightline_crossings_pc": {model: sightline_distances(segments, longitude, latitude)
                                                  for model, segments in paths.items()}})
    return results


if __name__ == "__main__":
    print(json.dumps(scutum_comparison(), indent=2, ensure_ascii=False))
