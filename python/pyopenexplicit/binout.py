"""Indexed reader for OpenExplicit's R12 LSDA binout0000 files."""

import os
import posixpath
import re
import struct
from collections import defaultdict
from pathlib import Path

from ._binary import array, exact, numbers

_TYPES = {1: "b", 2: "h", 3: "i", 4: "q", 5: "B", 6: "H", 7: "I", 8: "Q", 9: "f", 10: "d"}
_HEADER = bytes((8, 8, 8, 1, 1, 1, 0, 0))


def _check(ok):
    if not ok:
        raise ValueError("Malformed R12 LSDA record")


def _unpack(stream, fmt):
    record = struct.Struct("<" + fmt)
    return record.unpack(exact(stream, record.size))


class Binout:
    """Follow the published symbol tables, ignoring any pending sample."""

    def __init__(self, path):
        self.path = Path(path).resolve()
        self._symbols = {}
        self._steps = defaultdict(dict)
        self._metadata = defaultdict(dict)
        with self.path.open("rb") as stream:
            self._index(stream)

        for key, symbol in self._symbols.items():
            match = re.fullmatch(r"(.+?)/(metadata|d[0-9]+)/(.+)", key)
            if not match:
                continue
            branch, step, var = match.groups()
            if step == "metadata":
                self._metadata[branch][var] = symbol
            else:
                self._steps[branch].setdefault(int(step[1:]), {})[var] = symbol

    def _index(self, stream):
        size = os.fstat(stream.fileno()).st_size
        _check(exact(stream, 8) == _HEADER)
        length, command, offset = _unpack(stream, "QBQ")
        _check((length, command) == (17, 7))
        lower = 25
        while offset:
            _check(lower <= offset <= size - 9)
            stream.seek(offset)
            length, command = _unpack(stream, "QB")
            end = offset + length
            _check(command == 5 and length >= 26 and end <= size)
            cwd = "/"
            while True:
                remaining = end - stream.tell()
                _check(remaining >= 9)
                length, command = _unpack(stream, "QB")
                _check(9 <= length <= remaining)
                if command == 6:  # END links to the next complete symbol table.
                    _check(length == 17 and length == remaining)
                    (offset,) = _unpack(stream, "Q")
                    lower = end
                    break
                if command == 2:
                    _check(length <= 65544)
                    path = exact(stream, length - 9).decode("utf-8")
                    cwd = posixpath.normpath(posixpath.join(cwd, path))
                    _check(len(cwd) <= 65535)
                    continue
                _check(command == 4 and 26 < length <= 281)
                name = exact(stream, length - 26)
                kind, at, count = _unpack(stream, "BQQ")
                _check(kind in _TYPES and at >= 25)
                data_size = 11 + len(name) + count * struct.calcsize("<" + _TYPES[kind])
                _check(at + data_size <= offset)
                key = posixpath.join(cwd, name.decode("utf-8")).strip("/")
                self._symbols[key] = (name, kind, at, count, data_size)

    def branches(self):
        return sorted(self._steps.keys() | self._metadata.keys())

    def variables(self, branch):
        """Return sampled names plus explicitly qualified metadata names."""
        branch = branch.strip("/")
        if branch not in self._steps and branch not in self._metadata:
            raise KeyError(branch)
        names = {"metadata/" + key for key in self._metadata.get(branch, {})}
        for frame in self._steps.get(branch, {}).values():
            names.update(frame)
        return sorted(names)

    @staticmethod
    def _read(stream, symbol):
        name, kind, at, count, data_size = symbol
        stream.seek(at)
        _check(_unpack(stream, "QBBB") == (data_size, 3, kind, len(name)))
        _check(exact(stream, len(name)) == name)
        if kind == 1:
            return exact(stream, count).decode("utf-8", "replace").rstrip(" \0")
        return numbers(stream, _TYPES[kind], count)

    def read(self, branch, var):
        """Read a history, or an individual variable such as metadata/ids."""
        branch, var = branch.strip("/"), var.strip("/")
        key = f"{branch}/{var}"
        with self.path.open("rb") as stream:
            if key in self._symbols:
                return self._read(stream, self._symbols[key])
            frames = self._steps.get(branch, {})
            if not any(var in frame for frame in frames.values()):
                if var in self._metadata.get(branch, {}):
                    return self._read(stream, self._metadata[branch][var])
                raise KeyError(key)
            # Never silently shift a history when the requested field is missing.
            rows = [self._read(stream, frames[i][var]) for i in sorted(frames)]
            if len({len(row) for row in rows}) != 1:
                return rows  # Eroded elements may change the entity count.
            return array([row[0] for row in rows] if len(rows[0]) == 1 else rows)
