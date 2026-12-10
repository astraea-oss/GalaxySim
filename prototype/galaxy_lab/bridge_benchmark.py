"""Check the far-side Sagittarius continuation against reserved maser positions."""
import json
from math import hypot
from statistics import NormalDist, mean, median

from .morphology import FAR_SAGITTARIUS, ArmContinuation, arm_knot, perseus, sagittarius
from .morphology_report import maser_position
from .stellar import DATA


def bridge_comparison():
    reference = json.loads((DATA / "sagittarius_bridge_reference.json").read_text(encoding="utf-8"))
    common = tuple(sagittarius.path()) + tuple(perseus.path())
    old_bridge = ArmContinuation("Model 20 bridge", arm_knot(sagittarius, 89), arm_knot(perseus, 155), 440)
    paths = {
        "model20": common + tuple((x, y) for x, y, _ in old_bridge.path()),
        "model21": common + tuple((x, y) for segment in FAR_SAGITTARIUS for x, y, _ in segment.path()),
        "no_continuation": common,
    }
    normal = NormalDist()
    offsets = [normal.inv_cdf((index + 0.5) / 25) for index in range(25)]
    combined, parallax_only = [], []
    for name, longitude, latitude, distance, error, parallax, parallax_error in reference["targets"]:
        points = [maser_position(longitude, latitude, 1 / (distance + error * offset)) for offset in offsets]
        combined.append(target_residuals(name, points, paths))
        # Retain the direct measurements with less than 20% fractional error.
        if parallax_error / parallax < 0.20:
            points = [maser_position(longitude, latitude, parallax + parallax_error * offset) for offset in offsets]
            parallax_only.append(target_residuals(name, points, paths))
    return {"source": reference["source"],
            "combined": residual_summary(combined, paths),
            "parallax_only": residual_summary(parallax_only, paths)}


def target_residuals(name, points, paths):
    return {"target": name, "expected_distance_pc": {
        key: mean(min(hypot(x - a, y - b) for a, b in ridge) for x, y in points)
        for key, ridge in paths.items()
    }}


def residual_summary(targets, paths):
    typical = {key: median(target["expected_distance_pc"][key] for target in targets) for key in paths}
    return {"targets": targets, "typical_distance_pc": typical}


if __name__ == "__main__":
    print(json.dumps(bridge_comparison(), indent=2, ensure_ascii=False))
