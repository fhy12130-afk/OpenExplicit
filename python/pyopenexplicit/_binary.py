"""Small shared helpers for little-endian structural databases."""

import struct

try:
    import numpy as np
except ImportError:
    np = None


def array(values, dtype=None):
    return np.asarray(values, dtype=dtype) if np is not None else list(values)


def exact(stream, length):
    data = stream.read(length)
    if len(data) != length:
        raise ValueError("Truncated binary record")
    return data


def numbers(stream, code, count, columns=None):
    width = columns if columns is not None else 1
    data = exact(stream, count * width * struct.calcsize("<" + code))
    if np is not None:
        result = np.frombuffer(data, dtype="<" + code)
        # Match C++ / Python double arithmetic for displacement and stress.
        if code == "f":
            result = result.astype("d")
        if columns is not None:
            return result.reshape((count, width))
        return result
    if columns == 0:
        return [[] for _ in range(count)]
    rows = struct.iter_unpack(f"<{width}{code}", data)
    if columns is None:
        return [row[0] for row in rows]
    return [list(row) for row in rows]
