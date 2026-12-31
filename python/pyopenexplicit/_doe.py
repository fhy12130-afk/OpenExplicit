"""Substitute numeric parameters only in the root deck, preserving includes."""

import itertools
import math
import re
from pathlib import Path


def _parameter_fields(card, abaqus):
    if abaqus:
        pairs = [item.partition("=")[::2] for item in card.split(",") if item.strip()]
    elif "," in card:
        fields = card.rstrip().rstrip(",").split(",")
        pairs = list(zip(fields[::2], fields[1::2]))
        if len(fields) % 2:
            raise ValueError(f"Missing parameter value: {card}")
    else:
        # Emit changed fixed-width cards as comma pairs to avoid truncation.
        pairs = [(card[i : i + 10], card[i + 10 : i + 20]) for i in range(0, len(card), 20)]
    for field, value in pairs:
        field = field.strip()
        if not field and not value.strip():
            continue
        kind, name = ("R", field) if abaqus else (field[:1].upper(), field[1:].strip())
        if kind not in ("R", "I") or not re.fullmatch(r"[a-zA-Z0-9_]+", name) or not value.strip():
            raise ValueError(f"Invalid parameter card: {card}")
        yield field, kind, name.upper(), value.strip()


def _absolute_include(value, parent):
    path = Path(value.strip().strip("\"'"))
    return f'"{parent / path}"'


def _template(deck, axes):
    abaqus = deck.suffix.lower() == ".inp"
    lines = deck.read_text(encoding="utf-8-sig").splitlines()
    selected = {}
    kinds = {}
    block = ""
    keyword = 0
    include_path = False
    source = enumerate(lines)
    for i, line in source:
        if not line.strip() or line.lstrip().startswith(("$", "**")):
            continue
        card, delim, comment = (line, "", "") if abaqus else line.partition("$")
        if card.lstrip().startswith("*"):
            block = re.split(r"[\s,]", card.strip())[0].upper()
            if not abaqus and block == "*END":
                break
            if block == "*KEYWORD":
                keyword = i + 1
            if not abaqus and block.startswith("*INCLUDE"):
                include_path = True
            if abaqus and block == "*INCLUDE":
                while line.rstrip().endswith(","):
                    j, continuation = next(source, (None, ""))
                    continuation = continuation.strip()
                    if j is None:
                        raise ValueError("Incomplete Abaqus *INCLUDE header")
                    if not continuation or continuation.startswith("**"):
                        continue
                    if continuation.startswith("*"):
                        raise ValueError("Incomplete Abaqus *INCLUDE header")
                    line = line.rstrip() + continuation
                    lines[j] = ""
                lines[i], count = re.subn(
                    r"""(?i)(\binput\s*=\s*)("[^"]*"|'[^']*'|[^,]+)""",
                    lambda m: m[1] + _absolute_include(m[2], deck.parent),
                    line,
                )
                if count != 1:
                    raise ValueError("Expected *INCLUDE, INPUT=...")
            continue
        if not abaqus and block in ("*INCLUDE_PATH", "*INCLUDE_PATH_RELATIVE"):
            lines[i] = _absolute_include(card, deck.parent) + delim + comment
        if block not in ("*PARAMETER", "*PARAMETER_LOCAL"):
            continue
        fields = list(_parameter_fields(card, abaqus))
        matches = [f for f in fields if f[2] in axes]
        for _, kind, name, _ in matches:
            if name in kinds:
                raise ValueError(f"Ambiguous parameter definition: {name}")
            kinds[name] = kind
        if matches:
            selected[i] = fields, delim + comment

    for name, values in axes.items():
        if name not in kinds:
            raise ValueError(f"No *PARAMETER definition for {name} in {deck}")
        if kinds[name] == "I" and any(not v.is_integer() or abs(v) >= 2**53 for v in values):
            raise ValueError(f"Expected exactly representable integers for {name}")

    def render(values):
        result = lines.copy()
        for i, (fields, comment) in selected.items():
            pairs = []
            for field, kind, name, original in fields:
                value = original
                if name in values:
                    value = str(int(values[name])) if kind == "I" else repr(values[name])
                pairs.append(field + ("=" if abaqus else ",") + value)
            result[i] = ",".join(pairs) + comment
        if include_path:
            result[keyword:keyword] = ["*INCLUDE_PATH", f'"{deck.parent}"']
        return "\n".join(result) + "\n"

    return render


def generate_cases(deck, root, grid):
    if not grid or deck.suffix.lower() not in (".k", ".key", ".dyn", ".inp"):
        raise ValueError("Expected a nonempty grid and an LS-DYNA or Abaqus deck")
    axes = {}
    for key, values in grid.items():
        name = key.upper()
        values = [float(v) for v in values]
        if name in axes or not values or not all(map(math.isfinite, values)):
            raise ValueError(f"Duplicate axis or invalid values for {key}")
        axes[name] = values
    if math.prod(map(len, axes.values())) > 100:
        raise ValueError("A sweep is limited to 100 cases")
    render = _template(deck, axes)
    cases = []
    for i, point in enumerate(itertools.product(*axes.values()), 1):
        params = dict(zip(grid, point))
        target = root / f"case_{i:03d}" / deck.name
        if target.parent.exists():
            raise FileExistsError(f"Case directory exists: {target.parent}")
        cases.append((i, params, target))
    for _, params, target in cases:
        target.parent.mkdir(parents=True)
        text = render(dict(zip(axes, params.values())))
        with target.open("x", encoding="utf-8") as output:
            output.write(text)
    return cases
