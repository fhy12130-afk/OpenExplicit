#!/usr/bin/env python3
"""Write the default OpenExplicit M3d RC column in LS-DYNA R12 SI units."""

import argparse
from pathlib import Path


def card(*values):
    """Write a standard fixed-width card. Integer IDs must stay decimal."""
    fields = []
    for value in values:
        text = str(value) if isinstance(value, int) else f"{value:.8G}"
        if len(text) > 10:
            raise ValueError(f"Value {value} exceeds the R12 field width")
        fields.append(text.rjust(10))
    return "".join(fields)


def brick_nodes(base, stride):
    # i = X, k = Z, j = Y. Preserve the same positive Hex8 orientation
    # and element ordering as make_bar in the C++ fixture.
    layer = stride * stride
    return (base, base+1, base+layer+1, base+layer,
            base+stride, base+stride+1, base+stride+layer+1, base+stride+layer)


def write_deck(out, preset):
    nodes = {}
    solids, beams, soft = [], [], []
    for j in range(12):
        for k in range(4):
            for i in range(4):
                if preset == "crater" and i >= 2 and 4 <= j < 8:
                    continue
                eid = 1 + i + 4*k + 16*j
                solids.append((eid, 1, *brick_nodes(1+i+5*k+25*j, 5)))
                if preset == "pre_damaged" and i >= 2 and 3 <= j < 9:
                    soft.append(eid)
    # Drop unconnected nodes left by the crater. Gaps in IDs are deliberate.
    for _, _, *conn in solids:
        for n in conn:
            j, rem = divmod(n-1, 25)
            k, i = divmod(rem, 5)
            nodes[n] = (.04*(i-2), .04*j, .04*(k-2))

    for j in range(13):
        for k, (x, z) in enumerate(((-.05, -.05), (.05, -.05), (.05, .05), (-.05, .05))):
            n = 10001 + 4*j + k
            nodes[n] = (x, .04*j, z)
            if j < 12:
                nodes[20001 + len(beams)] = (x+1, .04*j, z)
                beams.append((n, 4, n, n+4, 20001 + len(beams)))
    for j in range(2, 12, 2):
        for k in range(4):
            n = 10001 + 4*j + k
            x, y, z = nodes[n]
            nodes[20001 + len(beams)] = (x, y+1, z)
            beams.append((10001 + len(beams), 3, n, 10001 + 4*j + (k+1) % 4,
                          20001 + len(beams)))

    for j in range(2):
        for k in range(9):
            for i in range(9):
                n = 30001 + i + 9*k + 81*j
                nodes[n] = (.025*(i-4), .4805+.02*j, .025*(k-4))
                if j == 0 and k < 8 and i < 8:
                    solids.append((30001 + i + 8*k, 10, *brick_nodes(n, 9)))

    def emit(*lines):
        for line in lines:
            out.write(line + "\n")

    def curve(lcid, name, points):
        emit("*DEFINE_CURVE_TITLE", name, card(lcid, 0, 1, 1))
        for t, value in points:
            emit(f"{t:20.12E}{value:20.12E}")

    def node_set(sid, name, members):
        emit("*SET_NODE_LIST_TITLE", name, card(sid))
        for i in range(0, len(members), 8):
            emit(card(*members[i:i+8]))

    emit("*KEYWORD", "*TITLE", f"OpenExplicit M3d RC pushdown ({preset})",
         "*CONTROL_TERMINATION", card(.015, 100000000),
         "*CONTROL_TIMESTEP", card(0, .8, 0, 0, -1.5e-6))
    for name in ("RCFORC", "SPCFORC", "RBDOUT", "SECFORC"):
        emit("*DATABASE_" + name, card(1.e-4, 3, 0, 1))
    emit("*SECTION_SOLID_TITLE", "Concrete and loading plate", card(1, 1),
         "*HOURGLASS_TITLE", "Exact-volume FB stiffness", card(1, 5, .05, 0, 1.5, .06),
         "*MAT_CONCRETE_DAMAGE_REL3_TITLE", "40.43 MPa concrete",
         card(1, 2400, .2), card(0, -40.43e6), card(0, 0, 0, 39.3701, .000145))
    # R12 MAT_072R3 cards 4-7 use generated parameters (negative A0).
    for _ in range(4):
        emit(card(*([0]*8)))
    emit("*MAT_ADD_EROSION", "$ MID, EXCL, MXPRES, MNEPS, EFFEPS, VOLEPS, NUMFIP, NCS",
         card(1, 0, 0, 0, 0, 1.5, 1, 1), card(0, 0, 0, .8))
    for pid, name, diameter, young, sigy in ((3, "Hoops", .008, 180e9, 394e6),
                                             (4, "Longitudinal bars", .016, 160e9, 410e6)):
        emit("*SECTION_BEAM_TITLE", name, card(pid, 1, 1, 2, 1), card(diameter, diameter, 0, 0),
             "*MAT_PLASTIC_KINEMATIC_TITLE", name,
             card(pid, 7800, young, .3, sigy, 1.5e9, .5), card(0, 0, .14, 0),
             "*PART", name, card(pid, pid, pid))

    # CON1=6 locks X,Z. Use explicit zero RX and RY motions below so
    # the free RZ is independent of any CON2 bit-mask interpretation.
    emit("*MAT_RIGID_TITLE", "Steel plate", card(10, 7850, 210e9, .3),
         card(1, 6, 0), card(0, 0, 0, 0, 0, 0),
         "*PART", "Concrete", card(1, 1, 1, 0, 1),
         "*PART", "Rigid plate", card(10, 1, 10),
         "*NODE")
    for nid, (x, y, z) in sorted(nodes.items()):
        emit(f"{nid:8d}{x:16.10f}{y:16.10f}{z:16.10f}")
    emit("*ELEMENT_SOLID")
    for e in solids:
        emit("".join(f"{field:8d}" for field in e))
    emit("*ELEMENT_BEAM")
    for e in beams:
        emit("".join(f"{field:8d}" for field in (*e, 0, 0, 0, 0, 2)))

    if soft:
        emit("*INITIAL_STRESS_SOLID")
        lam = 3.5e-4
        values = [0.]*6 + [2*lam/(lam+5.6e-5)] + [0.]*5 + [lam, 0., .04**3]
        for eid in soft:
            emit(card(eid, 1, 8, 1, 1, 0, 0, 0))
            for start in range(0, 15, 5):
                emit("".join(f"{v:16.9E}" for v in values[start:start+5]))

    node_set(1, "Column base", range(1, 26))
    node_set(2, "Bar bases", range(10001, 10005))
    emit("*BOUNDARY_SPC_SET", card(1, 0, 1, 1, 1, 0, 0, 0), card(2, 0, 1, 1, 1, 1, 1, 1),
         "*SET_PART_LIST_TITLE", "Concrete", card(1), card(1),
         "*SET_PART_LIST_TITLE", "Reinforcement", card(2), card(3, 4),
         "*CONSTRAINED_BEAM_IN_SOLID_ID", f"{1:10d}Reinforcement in concrete",
         card(2, 1, 0, 0, 0, 0, 2, 0), card(0, 1.e20, 0, 0),
         "*CONTACT_AUTOMATIC_SURFACE_TO_SURFACE_ID", f"{1:10d}Plate to concrete",
         card(1, 10, 3, 3, 0, 0, 1, 1), card(.3, .3, 0, 0, 20, 0, 0, 1.e20),
         card(1, 1, 0, 0, 1, 1, 1, 1), card(1, .1))

    for psid, part in ((1, "Concrete"), (2, "Reinforcement")):
        for i, y in enumerate((.12, .24, .36), 1):
            emit("*DATABASE_CROSS_SECTION_PLANE_ID", f"{100*psid+i:10d}{part} at Y={y} m",
                 card(psid, 0, y, 0, 0, y+1, 0, .2), card(0, 0, 0, 0, 0, 0, 0, 0))
    pts_uy = [(.015*i/100, -.004*(i/100)**3*(10+(i/100)*(6*(i/100)-15))) for i in range(101)]
    pts_uy.append((.020, -.004))
    curve(1, "Plate Y displacement", pts_uy)
    curve(2, "Mass damping", [(0, 200), (.015, 200), (.020, 200)])
    curve(3, "Fixed RX and RY", [(0, 0), (.015, 0), (.020, 0)])
    emit("*DAMPING_GLOBAL", card(2, 0))
    for dof, lcid in ((5, 3), (6, 3), (2, 1)):
        emit("*BOUNDARY_PRESCRIBED_MOTION_RIGID", card(10, dof, 2, lcid, 1, 0, 1.e20, 0))
    emit("*END")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--preset", choices=("intact", "pre_damaged", "crater"), required=True)
    parser.add_argument("--out", type=Path, required=True, help="path to output .k file")
    args = parser.parse_args()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", encoding="ascii", newline="\n") as stream:
        write_deck(stream, args.preset)
    print(args.out)


if __name__ == "__main__":
    main()
