import json
from enum import Enum
from hashlib import blake2b

import numpy as np


def stable_hash(value: object) -> int:
    """Hash a serializable invariant to a signed 64-bit integer."""
    data = json.dumps(
        value, sort_keys=True, separators=(",", ":"), default=_encode_value
    ).encode("ascii")
    return int.from_bytes(blake2b(data, digest_size=8).digest(), "little", signed=True)


def _encode_value(value: object) -> object:
    if isinstance(value, Enum):
        enum_type = type(value)
        return {
            "enum": f"{enum_type.__module__}.{enum_type.__qualname__}",
            "name": value.name,
        }
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, bytes):
        return {"bytes": value.hex()}
    if isinstance(value, frozenset):
        return {"frozenset": sorted(stable_hash(item) for item in value)}
    raise TypeError(f"Cannot encode {type(value).__name__} as a stable invariant")
