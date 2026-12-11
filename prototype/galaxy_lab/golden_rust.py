"""Golden vectors shared with the Rust workspace (crates/gx_core/tests/golden.json).

Rust must reproduce the Python stream keys byte for byte, the cell and sector indices, and the
counter-based stream that Rust stages use. Regenerate only deliberately:

    python3 -m prototype.galaxy_lab.golden_rust
"""
from hashlib import blake2b
import json
from math import floor
from pathlib import Path
from struct import pack

from .histories import history_key
from .model import CELL_PC
from .outer import outer_key
from .sectors import LEAF_PC
from .worlds import world_key

OUTPUT = Path(__file__).parents[2] / "crates" / "gx_core" / "tests" / "golden.json"
STREAM_PERSON = b"gx stream"


def stream_value(key, counter):
    """The Rust counter stream: first 8 bytes (big-endian u64) of blake2b(key ‖ counter)."""
    digest = blake2b(key + pack(">Q", counter), person=STREAM_PERSON, digest_size=16).digest()
    return int.from_bytes(digest[:8], "big")


def tagged(value):
    """Python value → tagged JSON the Rust test turns back into a PyValue."""
    if isinstance(value, tuple):
        return {"tuple": [tagged(v) for v in value]}
    if isinstance(value, str):
        return {"str": value}
    return {"int": value}


def golden():
    keys = []
    for seed, system_id, person in [(42, (510, 0, 1, 0, 131), b"instability"), (2**64 - 1, (-3, 7, -1, 2, -86), b"history log"),
                                    (0, (511, -1, 0, 1, 16), b"instability")]:
        keys.append({"seed": seed, "value": tagged(tuple(system_id)), "person": person.decode(),
                     "hex": history_key(seed, system_id, person).hex(), "source": "histories.history_key"})
    host = (509, -1, 0, 0, 302, "0+1")
    keys.append({"seed": 42, "value": tagged(host), "person": "cb plane", "hex": outer_key(42, host, b"cb plane").hex(),
                 "source": "outer.outer_key"})
    keys.append({"seed": 7, "value": tagged(((510, 0, 1, 0, 131), 2)), "person": "worlds",
                 "hex": world_key(7, (510, 0, 1, 0, 131), 2).hex(), "source": "worlds.world_key"})
    keys.append({"seed": 7, "value": tagged(((510, 0, 1, 0, 131, 1), 0)), "person": "worlds",
                 "hex": world_key(7, (510, 0, 1, 0, 131, 1), 0).hex(), "source": "worlds.world_key"})
    key = bytes.fromhex(keys[0]["hex"])
    stream = {"key": keys[0]["hex"], "values": [str(stream_value(key, counter)) for counter in range(8)]}
    points = [(8178.0, 0.0, 20.0), (-0.0, 15.999999, 16.0), (-16.0, -16.000001, -1e-9), (12090.5, -2650.25, 1500.0),
              (-21999.9, 0.0, -19999.0)]
    cells = [{"pc": list(p), "cell": [floor(a / CELL_PC) for a in p], "sector": [floor(a / LEAF_PC) for a in p]}
             for p in points]
    return {"cell_pc": CELL_PC, "sector_pc": LEAF_PC, "keys": keys, "stream": stream, "cells": cells}


def main():
    OUTPUT.write_text(json.dumps(golden(), indent=1) + "\n", encoding="utf-8")
    print(OUTPUT)


if __name__ == "__main__":
    main()
