"""Random access to little-endian, unpacked structural d3plot / d3eigv families."""

import math
import os
import struct
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

from ._binary import array, exact, np, numbers


@dataclass(frozen=True)
class D3PlotState:
    time: float
    coords: Sequence
    disp: Sequence
    velocity: Sequence
    solid_stress: Sequence
    solid_epsp: Sequence
    solid_alive: Sequence
    temperature: Sequence
    acceleration: Sequence
    global_values: Sequence
    beam_values: Sequence
    shell_values: Sequence
    beam_alive: Sequence
    shell_alive: Sequence


class D3Plot:
    """Index frame locations eagerly, loading only requested states.

    Connectivity retains the original one-based node and part indices, including
    the beam guide node and reserved slots. Coordinates are exactly as recorded.
    """

    def __init__(self, path):
        base = Path(path).resolve()
        self.path = base
        self.is_eigen = base.name.lower().startswith("d3eigv")
        self._frames = []
        self.times = []
        self.volumes = [base]
        with base.open("rb") as stream:
            header = stream.read(64 * 8)
            for size, integer, real in ((4, "i", "f"), (8, "q", "d")):
                if len(header) >= size * 64:
                    h = struct.unpack_from("<64" + integer, header)
                    if (h[11], h[15], h[17]) == (1, 4, 6):
                        break
            else:
                raise ValueError("Unsupported d3plot header")
            self.word_size = size
            self.control = h
            self._real = real
            self._integer = integer
            self.title = header[: 10 * size].rstrip(b" \0").decode("utf-8", "replace")
            self._geometry(stream)
            self._index(stream, base, stream.tell())

        number = 1
        while True:
            volume = base.with_name(f"{base.name}{number:02d}")
            if not volume.exists():
                break
            self.volumes.append(volume)
            with volume.open("rb") as stream:
                self._index(stream, volume, 0)
            number += 1
        self.times = array(self.times, float)

    def _geometry(self, stream):
        h, size, code = self.control, self.word_size, self._integer
        if (
            any(not 0 <= h[i] <= 2147483647 for i in range(15, 64) if i != 36)
            or any(h[i] for i in (37, 40, 47, 48, 49, 50, 54, 55, 57))
            or h[20] != 1
            or max(h[19], h[21], h[22]) > 1
            or -10000 <= h[36] < 0
            or max(h[27], h[30], h[33]) > 1000000
        ):
            raise ValueError("Unsupported d3plot structural layout")
        nn, ns, nb, nq, parts = h[16], h[23], h[28], h[31], h[51]
        end = 64 + 3 * nn + 9 * ns + 6 * nb + 5 * nq + h[39]
        words = os.fstat(stream.fileno()).st_size // size
        if not nn or end > words or parts > words:
            raise ValueError("Invalid d3plot geometry dimensions")
        self._stride = size * (
            1
            + h[18]
            + nn * (h[19] + 3 * sum(h[20:23]))
            + ns * h[27]
            + nb * h[30]
            + nq * h[33]
            + (ns + nb + nq if h[36] < 0 else 0)
        )
        stream.seek(64 * size)
        self.reference_coords = numbers(stream, self._real, nn, 3)
        self.solid_conn = numbers(stream, code, ns, 9)
        self.beam_conn = numbers(stream, code, nb, 6)
        self.shell_conn = numbers(stream, code, nq, 5)

        # Reject zero or out-of-range indices before graph code subtracts one.
        for cells, corners in ((self.solid_conn, 8), (self.beam_conn, 2), (self.shell_conn, 4)):
            if np is not None:
                nodes = cells[:, :corners]
                invalid = np.any((nodes < 1) | (nodes > nn))
            else:
                invalid = any(not 1 <= n <= nn for row in cells for n in row[:corners])
            if invalid:
                raise ValueError("Invalid d3plot node index in connectivity")
        arbitrary = False
        if h[39]:
            narbs = struct.unpack("<10" + code, exact(stream, size * 10))
            arbitrary = narbs[0] < 0
            length = (16 + 3 * parts if arbitrary else 10) + nn + ns + nb + nq
            if narbs[5:] != (nn, ns, nb, nq, 0) or (
                h[39] != length and (arbitrary or h[39] != length + 3 * parts)
            ):
                raise ValueError("Inconsistent d3plot NARBS counts")
            if arbitrary and struct.unpack("<6" + code, exact(stream, size * 6))[-1] != parts:
                raise ValueError("Inconsistent d3plot part count")

        def ids(count, supplied):
            if supplied:
                return numbers(stream, code, count)
            return array(range(1, count + 1), "i8")

        self.node_ids = ids(nn, h[39])
        self.solid_ids = ids(ns, h[39])
        self.beam_ids = ids(nb, h[39])
        self.shell_ids = ids(nq, h[39])
        if arbitrary:
            stream.seek(parts * size, 1)  # Skip NORDER, NSRMU maps material to PID.
        self.part_ids = ids(parts, arbitrary)
        stream.seek(end * size)

    def _index(self, stream, path, offset):
        size = os.fstat(stream.fileno()).st_size
        if size % self.word_size:
            raise ValueError(f"Partial d3plot word in {path}")
        while offset < size:
            stream.seek(offset)
            (time,) = struct.unpack("<" + self._real, exact(stream, self.word_size))
            if time == -999999.0:
                return  # Only a frame boundary can hold an EOF, unlike a stress slot.
            if offset + self._stride > size or not math.isfinite(time):
                raise ValueError(f"Invalid d3plot frame in {path} at byte {offset}")
            self.times.append(time)
            self._frames.append((path, offset))
            offset += self._stride
        if path != self.path:
            raise ValueError(f"Missing d3plot state EOF in {path}")

    def __len__(self):
        return len(self._frames)

    def read_state(self, index) -> D3PlotState:
        """Read a zero-based frame. Negative indices count from the end."""
        path, offset = self._frames[index]
        h = self.control
        nn, ns, nb, nq = h[16], h[23], h[28], h[31]
        with path.open("rb") as stream:
            if offset + self._stride > os.fstat(stream.fileno()).st_size:
                raise ValueError("Truncated d3plot frame")
            stream.seek(offset)

            def read(count, columns=None):
                return numbers(stream, self._real, count, columns)

            def flags(count):
                if h[36] < 0:
                    return array(read(count), bool) if np is not None else list(map(bool, read(count)))
                return array([True] * count, bool)

            (time,) = struct.unpack("<" + self._real, exact(stream, self.word_size))
            global_values = read(h[18])
            coords = read(nn, 3)
            temperature = read(nn * h[19])
            velocity = read(nn * h[21], 3)
            acceleration = read(nn * h[22], 3)
            solids = read(ns, h[27])
            beams = read(nb, h[30])
            shells = read(nq, h[33])
            # R12 deletion flags use a different order from the histories.
            solid_alive, shell_alive, beam_alive = flags(ns), flags(nq), flags(nb)

        if np is not None:
            disp = coords - self.reference_coords
            stress = solids[:, :6] if h[27] >= 6 else np.empty((0, 6))
            epsp = solids[:, 6] if h[27] >= 7 else np.empty(0)
        else:
            disp = [[a - b for a, b in zip(x, x0)] for x, x0 in zip(coords, self.reference_coords)]
            stress = [row[:6] for row in solids] if h[27] >= 6 else []
            epsp = [row[6] for row in solids] if h[27] >= 7 else []
        return D3PlotState(
            time,
            coords,
            disp,
            velocity,
            stress,
            epsp,
            solid_alive,
            temperature,
            acceleration,
            global_values,
            beams,
            shells,
            beam_alive,
            shell_alive,
        )
