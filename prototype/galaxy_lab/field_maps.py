"""Phase 6.3: maps of where each ship can use the grav engine, where jumps are blocked and where bodies are.

Runs the Rust headless pilot (`target/release/gx_cli`, build with `cargo build --release -p gx_cli`) and
writes reports/field-maps.html.
"""
import json
from pathlib import Path
import subprocess

ROOT = Path(__file__).parents[2]
CLI = ROOT / "target" / "release" / "gx_cli"
AU = 149_597_870_700.0
R_EARTH = 6.3781e6
GENERATED = ROOT / "crates" / "gx_sim" / "fixtures" / "generated"
CASES = [
    ("Close to the Earth-like planet", {"scenario": "earth-departure"}, "Earth-like planet", 8 * R_EARTH, "8 Earth radii"),
    ("Earth-like planet and its Moon", {"scenario": "earth-departure"}, "Earth-like planet", 60 * R_EARTH, "60 Earth radii"),
    ("Sun-like star", {"scenario": "inner-system"}, "Sun-like star", 1.5 * AU, "1.5 au"),
    ("Two Suns 1 au apart", {"scenario": "binary-midpoint"}, "Star A", 1.5 * AU, "1.5 au"),
    ("Red dwarf C of a triple, with close planets", {"scenario": "orbit", "pack_path": str(GENERATED / "triple.json")},
     "M dwarf C", 0.3 * AU, "0.3 au"),
    ("Giant star", {"scenario": "orbit", "pack_path": str(GENERATED / "giant_star.json")}, None, 2.0 * AU, "2 au"),
]
SHIPS = ("scout", "reference", "capital")


def run(requests):
    result = subprocess.run([str(CLI), "play"], input="\n".join(json.dumps(r) for r in requests) + "\n",
                            capture_output=True, text=True, check=True)
    return [json.loads(line) for line in result.stdout.splitlines()]


def maps(size=121):
    out = []
    for title, load, centre, half, label in CASES:
        for ship in SHIPS:
            requests = [{"cmd": "load", **load, "ship": ship}]
            request = {"cmd": "field_map", "half_extent_m": half, "size": size}
            if centre:
                request["centre"] = centre
            else:
                request["centre"] = "A"
            replies = run(requests + [request])
            if not replies[-1]["ok"]:
                raise RuntimeError(replies[-1])
            out.append({"title": title, "extent": label, **replies[-1]["data"]})
    return out


def main():
    data = maps()
    template = Path(__file__).with_suffix(".html").read_text(encoding="utf-8")
    page = ROOT / "reports" / "field-maps.html"
    page.write_text(template.replace("<!-- FIELD_DATA -->", json.dumps(data)), encoding="utf-8")
    print(page)


if __name__ == "__main__":
    main()
