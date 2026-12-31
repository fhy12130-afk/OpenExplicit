#!/usr/bin/env python3
"""Generate the 12 OpenExplicit v1.0 validation decks used for the SCNet R12 runs.

Keep the original card precision, node numbering, element order and titles
(including the Bench1 through Bench4 labels) for direct deck comparisons.
"""

import argparse
import math
from pathlib import Path
import subprocess
import sys


def card(*vals):
    """Match the original ten-column SCNet card formatter, including rounding."""
    cols = []
    for v in vals:
        if isinstance(v, str):
            s = v
        elif isinstance(v, int):
            s = str(v)
        else:
            av = abs(v)
            s = "0.0" if av == 0.0 else (f"{v:.3E}" if (av >= 1e5 or av < 1e-2) else f"{v:.5f}")
        cols.append(s[:10].rjust(10))
    return "".join(cols)


def set_list(kw, sid, ids):
    lines = [kw, card(sid)]
    for i in range(0, len(ids), 8):
        lines.append(card(*ids[i:i + 8]))
    return lines


def smooth_curve(cid, tend, val, n=80):
    lines = ["*DEFINE_CURVE", card(cid)]
    for i in range(n + 1):
        t = tend * i / n
        s = 0.5 * (1.0 - math.cos(math.pi * i / n))
        lines.append(f"{t:20.10E}{val * s:20.10E}")
    lines.append(f"{tend * 1.5:20.10E}{val:20.10E}")
    return lines


def brick_mesh(nid0, eid0, pid, x0, x1, nx, y0, y1, ny, z0, z1, nz):
    nodes, elems, nmap = [], [], {}
    nid = nid0
    for ix in range(nx + 1):
        x = x0 + (x1 - x0) * ix / nx
        for iy in range(ny + 1):
            y = y0 + (y1 - y0) * iy / ny
            for iz in range(nz + 1):
                z = z0 + (z1 - z0) * iz / nz
                nmap[(ix, iy, iz)] = nid
                nodes.append(f"{nid:8d}{x:16.8f}{y:16.8f}{z:16.8f}")
                nid += 1
    eid = eid0
    for ix in range(nx):
        for iy in range(ny):
            for iz in range(nz):
                c = [
                    nmap[(ix, iy, iz)], nmap[(ix + 1, iy, iz)],
                    nmap[(ix + 1, iy + 1, iz)], nmap[(ix, iy + 1, iz)],
                    nmap[(ix, iy, iz + 1)], nmap[(ix + 1, iy, iz + 1)],
                    nmap[(ix + 1, iy + 1, iz + 1)], nmap[(ix, iy + 1, iz + 1)],
                ]
                elems.append("".join(f"{v:8d}" for v in [eid, pid] + c))
                eid += 1
    return nodes, elems, nmap, nid, eid


# Case 01: 1D Elastic Bar Wave Propagation with *LOAD_SEGMENT_SET + *BOUNDARY_NON_REFLECTING
def gen_case01(out_dir):
    nodes, elems, nmap, nid, _ = brick_mesh(1, 1, 1, 0.0, 1.0, 40, 0.0, 0.05, 1, 0.0, 0.05, 1)
    pulse = ["*DEFINE_CURVE", card(1)]
    for i in range(61):
        t = i * 2.0e-6
        p = 10.0e6 * math.sin(math.pi * t / 8.0e-5) if t <= 8.0e-5 else 0.0
        pulse.append(f"{t:20.10E}{p:20.10E}")
    pulse.append(f"{1.0e-2:20.10E}{0.0:20.10E}")
    left_seg = card(nmap[(0, 0, 0)], nmap[(0, 0, 1)], nmap[(0, 1, 1)], nmap[(0, 1, 0)])
    right_seg = card(nmap[(40, 0, 0)], nmap[(40, 1, 0)], nmap[(40, 1, 1)], nmap[(40, 0, 1)])
    all_nids = list(range(1, nid))
    deck = "\n".join([
        "*KEYWORD", "*TITLE", "Case01: Elastic Wave Non-Reflecting Boundary",
        "*CONTROL_TERMINATION", card(5.0e-4, 0),
        "*CONTROL_TIMESTEP", card(0.0, 0.50),
        "*SECTION_SOLID", card(1, 1),
        "*MAT_ELASTIC", card(1, 7850.0, 2.0e11, 0.0),
        "*PART", "WaveBar", card(1, 1, 1),
        "*NODE", *nodes,
        "*ELEMENT_SOLID", *elems,
        *set_list("*SET_NODE_LIST", 1, all_nids),
        "*BOUNDARY_SPC_SET", card(1, 0, 0, 1, 1, 0, 0, 0),
        *pulse,
        "*SET_SEGMENT", card(1), left_seg,
        "*SET_SEGMENT", card(2), right_seg,
        "*LOAD_SEGMENT_SET", card(1, 1, 1.0, 0.0),
        "*BOUNDARY_NON_REFLECTING", card(2, 0.0, 0.0),
        "*DATABASE_GLSTAT", card(5.0e-6, 1),
        "*DATABASE_NODOUT", card(5.0e-6, 1),
        "*DATABASE_HISTORY_NODE", card(nmap[(20, 0, 0)]),
        "*END",
    ]) + "\n"
    (out_dir / "case01_elastic_wave_nrb.k").write_bytes(deck.encode("ascii"))


# Case 02: Cyclic Mixed-Hardening J2 Bar (ELFORM=2 8-pt Hex8, beta=0.5)
def gen_case02(out_dir):
    nodes, elems, nmap, _, _ = brick_mesh(1, 1, 1, -0.02, 0.02, 2, 0.0, 0.32, 16, -0.02, 0.02, 2)
    bot = [nmap[(ix, 0, iz)] for ix in range(3) for iz in range(3)]
    top = [nmap[(ix, 16, iz)] for ix in range(3) for iz in range(3)]
    # Cyclic curve: 0 -> -2.4 mm (6 ms) -> +2.4 mm (14 ms) -> -1.2 mm (20 ms)
    cyc = ["*DEFINE_CURVE", card(1)]
    kpts = [(0.0, 0.0), (0.006, -0.0024), (0.014, +0.0024), (0.020, -0.0012)]
    for seg in range(3):
        t0, u0 = kpts[seg]
        t1, u1 = kpts[seg + 1]
        for i in range(40 if seg < 2 else 41):
            r = i / 40.0
            t = t0 + (t1 - t0) * r
            u = u0 + (u1 - u0) * 0.5 * (1.0 - math.cos(math.pi * r))
            cyc.append(f"{t:20.10E}{u:20.10E}")
    cyc.append(f"{0.025:20.10E}{-0.0012:20.10E}")
    deck = "\n".join([
        "*KEYWORD", "*TITLE", "Case02: Cyclic Mixed-Hardening J2 Bar (ELFORM=2)",
        "*CONTROL_TERMINATION", card(0.020, 0),
        "*CONTROL_TIMESTEP", card(0.0, 0.75),
        "*DAMPING_GLOBAL", card(0, 150.0),
        "*SECTION_SOLID", card(1, 2),
        "*MAT_PLASTIC_KINEMATIC",
        card(1, 7850.0, 2.00e11, 0.30, 3.00e8, 2.00e9, 0.50),
        card(0.0, 0.0, 0.0),
        "*PART", "J2Bar", card(1, 1, 1),
        "*NODE", *nodes,
        "*ELEMENT_SOLID", *elems,
        *set_list("*SET_NODE_LIST", 1, bot),
        *set_list("*SET_NODE_LIST", 2, top),
        "*BOUNDARY_SPC_SET", card(1, 0, 1, 1, 1, 0, 0, 0),
        "*BOUNDARY_SPC_SET", card(2, 0, 1, 0, 1, 0, 0, 0),
        *cyc,
        "*BOUNDARY_PRESCRIBED_MOTION_SET", card(2, 2, 2, 1, 1.0),
        "*DATABASE_GLSTAT", card(2.0e-4, 1),
        "*DATABASE_SPCFORC", card(2.0e-4, 1),
        "*END",
    ]) + "\n"
    (out_dir / "case02_j2_cyclic_bar.k").write_bytes(deck.encode("ascii"))


# Case 03: Anti-Locking Tet4 (ELFORM=13) Cantilever Large Plastic Bending (240 Tet4)
def gen_case03(out_dir):
    nx, ny, nz = 2, 10, 2
    W, L = 0.04, 0.20
    nodes, tets, nmap = [], [], {}
    nid = 1
    for j in range(ny + 1):
        for k in range(nz + 1):
            for i in range(nx + 1):
                nmap[(i, j, k)] = nid
                nodes.append(f"{nid:8d}{W*(i/nx-0.5):16.8f}{L*(j/ny):16.8f}{W*(k/nz-0.5):16.8f}")
                nid += 1
    eid = 1
    for j in range(ny):
        for k in range(nz):
            for i in range(nx):
                v = [
                    nmap[(i, j, k)], nmap[(i + 1, j, k)], nmap[(i + 1, j + 1, k)], nmap[(i, j + 1, k)],
                    nmap[(i, j, k + 1)], nmap[(i + 1, j, k + 1)], nmap[(i + 1, j + 1, k + 1)], nmap[(i, j + 1, k + 1)],
                ]
                for a, b, c, d in [(0, 1, 2, 6), (0, 2, 3, 6), (0, 3, 7, 6), (0, 7, 4, 6), (0, 4, 5, 6), (0, 5, 1, 6)]:
                    tets.append("".join(f"{x:8d}" for x in [eid, 1, v[a], v[b], v[c], v[d], v[d], v[d], v[d], v[d]]))
                    eid += 1
    bot = [nmap[(i, 0, k)] for k in range(nz + 1) for i in range(nx + 1)]
    top = [nmap[(i, ny, k)] for k in range(nz + 1) for i in range(nx + 1)]
    ramp = ["*DEFINE_CURVE", card(1)]
    for i in range(81):
        t = 0.015 * i / 80.0
        u = 0.012 * 0.5 * (1.0 - math.cos(math.pi * i / 80.0))
        ramp.append(f"{t:20.10E}{u:20.10E}")
    ramp.append(f"{0.020:20.10E}{0.012:20.10E}")
    deck = "\n".join([
        "*KEYWORD", "*TITLE", "Case03: ELFORM=13 Nodal-Pressure Tet4 Plastic Cantilever",
        "*CONTROL_TERMINATION", card(0.015, 0),
        "*CONTROL_TIMESTEP", card(0.0, 0.70),
        "*DAMPING_GLOBAL", card(0, 400.0),
        "*SECTION_SOLID", card(1, 13),
        "*MAT_PLASTIC_KINEMATIC",
        card(1, 7850.0, 2.00e11, 0.30, 3.00e8, 2.00e9, 0.50),
        card(0.0, 0.0, 0.0),
        "*PART", "Tet13Cantilever", card(1, 1, 1),
        "*NODE", *nodes,
        "*ELEMENT_SOLID", *tets,
        *set_list("*SET_NODE_LIST", 1, bot),
        *set_list("*SET_NODE_LIST", 2, top),
        "*BOUNDARY_SPC_SET", card(1, 0, 1, 1, 1, 0, 0, 0),
        *ramp,
        "*BOUNDARY_PRESCRIBED_MOTION_SET", card(2, 1, 2, 1, 1.0),
        "*DATABASE_GLSTAT", card(2.0e-4, 1),
        "*DATABASE_SPCFORC", card(2.0e-4, 1),
        "*DATABASE_NODOUT", card(2.0e-4, 1),
        "*DATABASE_HISTORY_NODE", card(nmap[(1, ny, 1)]),
        "*END",
    ]) + "\n"
    (out_dir / "case03_tet13_cantilever.k").write_bytes(deck.encode("ascii"))


# Case 04: Asymmetric L-Shaped Merged 6-DOF Rigid Body 3D Gyroscopic Torque & Force
def gen_case04(out_dir):
    n1, e1, _, nid, eid = brick_mesh(1, 1, 10, 0.0, 0.20, 2, 0.0, 0.10, 1, 0.0, 0.08, 1)
    n2, e2, _, _, _ = brick_mesh(nid, eid, 11, 0.0, 0.08, 1, 0.10, 0.26, 2, 0.0, 0.12, 1)
    deck = "\n".join([
        "*KEYWORD", "*TITLE", "Case04: Asymmetric L-Shaped 6-DOF Rigid Body 3D Spin",
        "*CONTROL_TERMINATION", card(0.012, 0),
        "*CONTROL_TIMESTEP", card(1.0e-5, 0.80),
        "*SECTION_SOLID", card(1, 1),
        "*MAT_RIGID", card(10, 7800.0, 2.0e11, 0.30), card(1.0, 0, 0), card(0, 0, 0, 0, 0, 0),
        "*MAT_RIGID", card(11, 7800.0, 2.0e11, 0.30), card(1.0, 0, 0), card(0, 0, 0, 0, 0, 0),
        "*PART", "ArmX", card(10, 1, 10),
        "*PART", "ArmY", card(11, 1, 11),
        "*NODE", *n1, *n2,
        "*ELEMENT_SOLID", *e1, *e2,
        "*CONSTRAINED_RIGID_BODIES", card(10, 11),
        "*DEFINE_CURVE", card(1),
        f"{0.000:20.10E}{1.0:20.10E}",
        f"{0.004:20.10E}{1.0:20.10E}",
        f"{0.00401:20.10E}{0.0:20.10E}",
        f"{0.020:20.10E}{0.0:20.10E}",
        "*LOAD_RIGID_BODY",
        card(10, 1, 1, 1500.0),
        card(10, 5, 1, 400.0),
        card(10, 6, 1, 250.0),
        card(10, 7, 1, 600.0),
        "*DATABASE_GLSTAT", card(2.0e-4, 1),
        "*DATABASE_RBDOUT", card(2.0e-4, 1),
        "*END",
    ]) + "\n"
    (out_dir / "case04_rigid_3d_gyro.k").write_bytes(deck.encode("ascii"))


# Case 05: ConWep Hemispherical Blast on Clamped Steel Blast Door Plate (256 BT Shells, MAT_024 Cowper-Symonds)
def gen_case05(out_dir):
    nx, ny = 16, 16
    W, thick = 0.80, 0.010
    nodes, shells, segs, nmap = [], ["*ELEMENT_SHELL"], ["*SET_SEGMENT", card(1)], {}
    nid = 1
    for iy in range(ny + 1):
        y = -0.5 * W + W * iy / ny
        for ix in range(nx + 1):
            x = -0.5 * W + W * ix / nx
            nmap[(ix, iy)] = nid
            nodes.append(f"{nid:8d}{x:16.8f}{y:16.8f}{0.0:16.8f}")
            nid += 1
    seid = 1
    for iy in range(ny):
        for ix in range(nx):
            n1, n2 = nmap[(ix, iy)], nmap[(ix + 1, iy)]
            n3, n4 = nmap[(ix + 1, iy + 1)], nmap[(ix, iy + 1)]
            shells.append(f"{seid:8d}{1:8d}{n1:8d}{n2:8d}{n3:8d}{n4:8d}")
            # Normal +Z towards charge at (0, 0, +1.60)
            segs.append(card(n1, n2, n3, n4))
            seid += 1
    rim = sorted({
        nmap[(ix, iy)]
        for ix in range(nx + 1) for iy in range(ny + 1)
        if ix in (0, nx) or iy in (0, ny)
    })
    center_nid = nmap[(nx // 2, ny // 2)]
    deck = "\n".join([
        "*KEYWORD", "*TITLE", "Case05: ConWep Hemispherical Surface Burst on Clamped Steel Shell Plate",
        "*CONTROL_TERMINATION", card(0.005, 0),
        "*CONTROL_TIMESTEP", card(0.0, 0.80),
        "*SECTION_SHELL", card(1, 2, 0.83333, 5), card(thick, thick, thick, thick),
        "*HOURGLASS", card(1, 4, 0.10),
        "*MAT_PIECEWISE_LINEAR_PLASTICITY",
        card(1, 7850.0, 2.00e11, 0.30, 3.55e8, 1.50e9, 1.0e20, 0.0),
        card(40.4, 5.0, 0, 0),
        card(0, 0, 0, 0, 0, 0, 0, 0),
        card(0, 0, 0, 0, 0, 0, 0, 0),
        "*PART", "BlastPlate", card(1, 1, 1, 0, 1),
        "*NODE", *nodes,
        *shells,
        *set_list("*SET_NODE_LIST", 1, rim),
        "*BOUNDARY_SPC_SET", card(1, 0, 1, 1, 1, 1, 1, 1),
        *segs,
        "*LOAD_BLAST_ENHANCED",
        card(1, 20.0, 0.0, 0.0, 1.60, 0.0, 2, 1),
        card(0.0, 0.0, 0.0, 0.0, 0, 0.0),
        "*LOAD_BLAST_SEGMENT_SET", card(1, 1, 0, 1.0),
        "*DATABASE_GLSTAT", card(2.0e-5, 1),
        "*DATABASE_SPCFORC", card(2.0e-5, 1),
        "*DATABASE_NODOUT", card(2.0e-5, 1),
        "*DATABASE_HISTORY_NODE", card(center_nid),
        "*END",
    ]) + "\n"
    (out_dir / "case05_conwep_hemispherical_slab.k").write_bytes(deck.encode("ascii"))


# Case 06: ConWep Airblast on CSCM Reinforced Concrete Column (1,080 Hex8 + 116 Rebar Beams)
def gen_case06(out_dir):
    nx, ny, nz = 6, 30, 6
    wx, hy, wz = 0.24, 1.20, 0.24
    nodes, elems, nmap = [], [], {}
    nid = 1
    for iy in range(ny + 1):
        y = hy * iy / ny
        for iz in range(nz + 1):
            z = -0.5 * wz + wz * iz / nz
            for ix in range(nx + 1):
                x = -0.5 * wx + wx * ix / nx
                nmap[(ix, iy, iz)] = nid
                nodes.append(f"{nid:8d}{x:16.8f}{y:16.8f}{z:16.8f}")
                nid += 1
    eid = 1
    for iy in range(ny):
        for iz in range(nz):
            for ix in range(nx):
                c = [
                    nmap[(ix, iy, iz)], nmap[(ix + 1, iy, iz)],
                    nmap[(ix + 1, iy + 1, iz)], nmap[(ix, iy + 1, iz)],
                    nmap[(ix, iy, iz + 1)], nmap[(ix + 1, iy, iz + 1)],
                    nmap[(ix + 1, iy + 1, iz + 1)], nmap[(ix, iy + 1, iz + 1)],
                ]
                elems.append("".join(f"{v:8d}" for v in [eid, 1] + c))
                eid += 1

    # On the front face (z = +0.12 m), order segments for outward normal +Z.
    segs = ["*SET_SEGMENT", card(1)]
    for iy in range(ny):
        for ix in range(nx):
            segs.append(card(
                nmap[(ix, iy, nz)], nmap[(ix + 1, iy, nz)],
                nmap[(ix + 1, iy + 1, nz)], nmap[(ix, iy + 1, nz)],
            ))

    # Rebar cage: 4 longitudinal phi16 bars at (+/-0.085, y, +/-0.085) + 5 stirrup hoops along height
    guide_x = nid
    nodes.append(f"{guide_x:8d}{10.0:16.8f}{0.60:16.8f}{0.0:16.8f}")
    nid += 1
    guide_y = nid
    nodes.append(f"{guide_y:8d}{0.0:16.8f}{10.0:16.8f}{0.0:16.8f}")
    nid += 1

    beams = []
    beid = 10001
    rebar_bot, rebar_top = [], []
    corners_xz = [(-0.085, -0.085), (0.085, -0.085), (0.085, 0.085), (-0.085, 0.085)]
    ring_nids = {}
    nb_y = 24
    for c_idx, (rx, rz) in enumerate(corners_xz):
        prev = None
        for jy in range(nb_y + 1):
            y = hy * jy / nb_y
            rn = nid
            nodes.append(f"{rn:8d}{rx:16.8f}{y:16.8f}{rz:16.8f}")
            ring_nids[(c_idx, jy)] = rn
            if jy == 0:
                rebar_bot.append(rn)
            if jy == nb_y:
                rebar_top.append(rn)
            nid += 1
            if prev is not None:
                beams.append(f"{beid:8d}{2:8d}{prev:8d}{rn:8d}{guide_x:8d}")
                beid += 1
            prev = rn

    # Stirrups at jy = 4, 8, 12, 16, 20
    for jy in (4, 8, 12, 16, 20):
        for c_idx in range(4):
            na = ring_nids[(c_idx, jy)]
            nb_node = ring_nids[((c_idx + 1) % 4, jy)]
            beams.append(f"{beid:8d}{3:8d}{na:8d}{nb_node:8d}{guide_y:8d}")
            beid += 1

    bot_solids = [nmap[(ix, 0, iz)] for iz in range(nz + 1) for ix in range(nx + 1)]
    top_solids = [nmap[(ix, ny, iz)] for iz in range(nz + 1) for ix in range(nx + 1)]
    mid_back_nid = nmap[(nx // 2, ny // 2, 0)]  # (0.0, 0.60, -0.12) back tension face!

    deck = "\n".join([
        "*KEYWORD",
        "*TITLE",
        "Bench1: ConWep Airblast on CSCM 40.43MPa RC Column",
        "*CONTROL_TERMINATION", card(0.006, 0),
        "*CONTROL_TIMESTEP", card(0.0, 0.65),
        "*SECTION_SOLID", card(1, 1),
        "*HOURGLASS", card(1, 5, 0.05, 0, 1.5, 0.06),
        "*SECTION_BEAM", card(2, 1, 0.83333, 2, 1), card(0.016, 0.016, 0.0, 0.0),
        "*SECTION_BEAM", card(3, 1, 0.83333, 2, 1), card(0.008, 0.008, 0.0, 0.0),
        "*MAT_CSCM_CONCRETE",
        card(1, 2400.0, 1, 0.0, 1, 0.0, 0.0, 0),
        card(0.0),
        card(4.043e7, 0.019, 4),
        "*DEFINE_CURVE", card(24),
        f"{0.000:20.10E}{4.20e8:20.10E}",
        f"{0.010:20.10E}{4.60e8:20.10E}",
        f"{0.080:20.10E}{5.60e8:20.10E}",
        f"{0.200:20.10E}{5.80e8:20.10E}",
        "*MAT_PIECEWISE_LINEAR_PLASTICITY",
        card(2, 7850.0, 2.00e11, 0.30, 4.20e8, 0.0, 0.18, 0.0),
        card(40.4, 5.0, 24, 0),
        card(0, 0, 0, 0, 0, 0, 0, 0),
        card(0, 0, 0, 0, 0, 0, 0, 0),
        "*PART", "Concrete_CSCM", card(1, 1, 1, 0, 1),
        "*PART", "LongRebar_MAT024", card(2, 2, 2),
        "*PART", "Stirrups_MAT024", card(3, 3, 2),
        "*NODE", *nodes,
        "*ELEMENT_SOLID", *elems,
        "*ELEMENT_BEAM", *beams,
        *set_list("*SET_NODE_LIST", 1, bot_solids + rebar_bot),
        *set_list("*SET_NODE_LIST", 2, top_solids + rebar_top),
        "*SET_PART_LIST", card(10), card(2, 3),
        "*SET_PART_LIST", card(11), card(1),
        "*CONSTRAINED_BEAM_IN_SOLID",
        card(10, 11, 0, 0, 0, 0, 2, 0),
        card(0.0, 1.0e20, 0, 0),
        "*BOUNDARY_SPC_SET", card(1, 0, 1, 1, 1, 1, 1, 1),
        "*BOUNDARY_SPC_SET", card(2, 0, 1, 0, 1, 0, 0, 0),
        *segs,
        "*LOAD_BLAST_ENHANCED",
        card(1, 15.0, 0.0, 0.60, 1.50, 0.0, 2, 2),
        card(0.0, 0.0, 0.0, 0.0, 0, 0.0),
        "*LOAD_BLAST_SEGMENT_SET", card(1, 1, 0, 1.0),
        "*DATABASE_GLSTAT", card(2.0e-5, 1),
        "*DATABASE_MATSUM", card(2.0e-5, 1),
        "*DATABASE_SPCFORC", card(2.0e-5, 1),
        "*DATABASE_NODOUT", card(2.0e-5, 1),
        "*DATABASE_HISTORY_NODE", card(mid_back_nid),
        "*END",
    ]) + "\n"
    (out_dir / "case06_cscm_rc_blast_column.k").write_bytes(deck.encode("ascii"))


# Case 07: Cratered RC column pushdown, shared with M3d.
def gen_case07(out_dir):
    subprocess.run([
        sys.executable,
        str(Path(__file__).resolve().parent / "gen_m3d_rc_column_deck.py"),
        "--preset", "crater",
        "--out", str(out_dir / "case07_rc_column_crater_pushdown.k"),
    ], check=True)


# Case 08: Prestressed Thin-Walled Box Girder (640 Belytschko-Tsay Shells + 4 MAT_071 cable elements)
def gen_case08(out_dir):
    # Each of the 41 stations has four elements per side of the box.
    nx = 40
    L, B, H, thick = 2.00, 0.24, 0.16, 0.008
    perim_yz = []
    for i in range(4):
        perim_yz.append((-0.5 * B + B * i / 4.0, 0.0))
    for i in range(4):
        perim_yz.append((+0.5 * B, H * i / 4.0))
    for i in range(4):
        perim_yz.append((+0.5 * B - B * i / 4.0, H))
    for i in range(4):
        perim_yz.append((-0.5 * B, H - H * i / 4.0))
    np_ring = len(perim_yz)  # 16

    nodes, shells, nmap = [], [], {}
    nid = 1
    for ix in range(nx + 1):
        x = L * ix / nx
        for ip, (y, z) in enumerate(perim_yz):
            nmap[(ix, ip)] = nid
            nodes.append(f"{nid:8d}{x:16.8f}{y:16.8f}{z:16.8f}")
            nid += 1

    seid = 1
    for ix in range(nx):
        for ip in range(np_ring):
            ip2 = (ip + 1) % np_ring
            n1, n2 = nmap[(ix, ip)], nmap[(ix + 1, ip)]
            n3, n4 = nmap[(ix + 1, ip2)], nmap[(ix, ip2)]
            shells.append(f"{seid:8d}{1:8d}{n1:8d}{n2:8d}{n3:8d}{n4:8d}")
            seid += 1

    # Two bottom tendons, each joined to the box at midspan and both ends.
    cables = []
    ceid = 5001
    for ip in (0, 4):
        cables.append(f"{ceid:8d}{2:8d}{nmap[(0, ip)]:8d}{nmap[(nx // 2, ip)]:8d}{0:8d}")
        ceid += 1
        cables.append(f"{ceid:8d}{2:8d}{nmap[(nx // 2, ip)]:8d}{nmap[(nx, ip)]:8d}{0:8d}")
        ceid += 1

    left_sup = [nmap[(0, ip)] for ip in range(5)]     # bottom edge at x=0
    right_sup = [nmap[(nx, ip)] for ip in range(5)]   # bottom edge at x=L
    mid_top = [nmap[(nx // 2, ip)] for ip in range(8, 13)]  # top flange at midspan x=1.0 m
    mid_bot_nid = nmap[(nx // 2, 2)]  # (1.0, 0.0, 0.0)

    deck = "\n".join([
        "*KEYWORD",
        "*TITLE",
        "Bench2: Prestressed Steel Box Girder (640 BT Shells + MAT_071 Cables)",
        "*CONTROL_TERMINATION", card(0.020, 0),
        "*CONTROL_TIMESTEP", card(0.0, 0.80),
        "*DAMPING_GLOBAL", card(0, 120.0),
        "*SECTION_SHELL",
        card(1, 2, 0.83333, 5),
        card(thick, thick, thick, thick),
        "*HOURGLASS", card(1, 4, 0.10),
        "*SECTION_BEAM",
        card(2, 6),
        card(1.4e-4, 0.0, 0, 1.4e-4),
        "*MAT_PLASTIC_KINEMATIC",
        card(1, 7850.0, 2.00e11, 0.30, 3.45e8, 1.5e9, 1.0),
        card(0.0, 0.0, 1.0e20),
        "*MAT_CABLE_DISCRETE_BEAM",
        card(2, 7850.0, 1.95e11, 0, 5.0e4, 0.0),
        "*PART", "BoxShells", card(1, 1, 1, 0, 1),
        "*PART", "PrestressTendons", card(2, 2, 2),
        "*NODE", *nodes,
        "*ELEMENT_SHELL", *shells,
        "*ELEMENT_BEAM", *cables,
        *set_list("*SET_NODE_LIST", 1, left_sup),
        *set_list("*SET_NODE_LIST", 2, right_sup),
        *set_list("*SET_NODE_LIST", 3, mid_top),
        "*BOUNDARY_SPC_SET", card(1, 0, 1, 1, 1, 0, 0, 0),
        "*BOUNDARY_SPC_SET", card(2, 0, 0, 1, 1, 0, 0, 0),
        "*CONSTRAINED_NODAL_RIGID_BODY_SPC",
        card(200, 0, 3, 0, 0, 0),
        card(0, 1, 1, 0, 1, 1, 1),
        *smooth_curve(1, 0.020, -0.012),
        "*BOUNDARY_PRESCRIBED_MOTION_RIGID", card(200, 3, 2, 1, 1.0),
        "*DATABASE_GLSTAT", card(2.0e-4, 1),
        "*DATABASE_SPCFORC", card(2.0e-4, 1),
        "*DATABASE_RBDOUT", card(2.0e-4, 1),
        "*DATABASE_NODOUT", card(2.0e-4, 1),
        "*DATABASE_ELOUT", card(2.0e-4, 1),
        "*DATABASE_HISTORY_NODE", card(mid_bot_nid),
        "*DATABASE_HISTORY_BEAM", card(5001, 5002),
        "*END",
    ]) + "\n"
    (out_dir / "case08_prestressed_box_girder.k").write_bytes(deck.encode("ascii"))


# Case 09: Drop-Hammer Impact on RC Beam (CSCM + MAT_024 Rebar + CBIS + 3D Contact)
def gen_case09(out_dir, *, refine_z=False):
    # Preserve the original contact grid, bar layout and support locations.
    # Only the M19 audit variant doubles the through-thickness resolution.
    nx, ny, nz = 24, 3, (8 if refine_z else 4)
    L, B, H = 1.20, 0.12, 0.18
    nodes, elems, nmap, nid, eid = brick_mesh(
        1, 1, 1, 0.0, L, nx, -0.5 * B, 0.5 * B, ny, 0.0, H, nz)

    # Rebar: 2 bottom phi16 at (y=+/-0.035, z=0.025) + 2 top phi12 at (y=+/-0.035, z=0.155)
    guide = nid
    nodes.append(f"{guide:8d}{0.60:16.8f}{0.0:16.8f}{10.0:16.8f}")
    nid += 1
    beams = []
    beid = 5001
    for pid, yz_list in [(2, [(-0.035, 0.025), (0.035, 0.025)]), (3, [(-0.035, 0.155), (0.035, 0.155)])]:
        for ry, rz in yz_list:
            prev = None
            for ix in range(nx + 1):
                rx = L * ix / nx
                rn = nid
                nodes.append(f"{rn:8d}{rx:16.8f}{ry:16.8f}{rz:16.8f}")
                nid += 1
                if prev is not None:
                    beams.append(f"{beid:8d}{pid:8d}{prev:8d}{rn:8d}{guide:8d}")
                    beid += 1
                prev = rn

    # A 50 kg hammer with an initial 0.5 mm clearance above the beam.
    hammer_nodes, hammer_elems, _, _, _ = brick_mesh(
        nid, eid, 4, 0.55, 0.65, 2, -0.06, 0.06, 3, 0.1805, 0.2605, 2)
    nodes.extend(hammer_nodes)
    elems.extend(hammer_elems)

    # Simple supports at ix = 1 (x = 0.05 m) and ix = nx - 1 (x = 1.15 m) along z = 0
    sup_l = [nmap[(1, iy, 0)] for iy in range(ny + 1)]
    sup_r = [nmap[(nx - 1, iy, 0)] for iy in range(ny + 1)]
    mid_bot = nmap[(nx // 2, 1, 0)]

    deck = "\n".join([
        "*KEYWORD",
        "*TITLE",
        "Bench3: 50kg Drop-Hammer Impact on CSCM RC Beam",
        "*CONTROL_TERMINATION", card(0.006, 0),
        "*CONTROL_TIMESTEP", card(0.0, 0.65),
        "*SECTION_SOLID", card(1, 1),
        "*HOURGLASS", card(1, 5, 0.05, 0, 1.5, 0.06),
        "*SECTION_BEAM", card(2, 1, 0.83333, 2, 1), card(0.016, 0.016, 0.0, 0.0),
        "*SECTION_BEAM", card(3, 1, 0.83333, 2, 1), card(0.012, 0.012, 0.0, 0.0),
        "*MAT_CSCM_CONCRETE",
        card(1, 2400.0, 1, 0.0, 1, 0.0, 0.0, 0),
        card(0.0),
        card(3.50e7, 0.019, 4),
        "*MAT_PIECEWISE_LINEAR_PLASTICITY",
        card(2, 7850.0, 2.00e11, 0.30, 4.00e8, 1.5e9, 0.18, 0.0),
        card(40.4, 5.0, 0, 0),
        card(0, 0, 0, 0, 0, 0, 0, 0),
        card(0, 0, 0, 0, 0, 0, 0, 0),
        "*MAT_RIGID",
        card(4, 52083.33, 2.00e11, 0.30),
        card(1.0, 4, 7),
        card(0.0, 0.0, 0.0, 0.0, 0.0, 0.0),
        "*PART", "ConcreteBeam", card(1, 1, 1, 0, 1),
        "*PART", "BotRebar16", card(2, 2, 2),
        "*PART", "TopRebar12", card(3, 3, 2),
        "*PART", "DropHammer50kg", card(4, 1, 4),
        "*NODE", *nodes,
        "*ELEMENT_SOLID", *elems,
        "*ELEMENT_BEAM", *beams,
        *set_list("*SET_NODE_LIST", 1, sup_l),
        *set_list("*SET_NODE_LIST", 2, sup_r),
        "*BOUNDARY_SPC_SET", card(1, 0, 1, 1, 1, 0, 0, 0),
        "*BOUNDARY_SPC_SET", card(2, 0, 0, 1, 1, 0, 0, 0),
        "*SET_PART_LIST", card(10), card(2, 3),
        "*SET_PART_LIST", card(11), card(1),
        "*CONSTRAINED_BEAM_IN_SOLID",
        card(10, 11, 0, 0, 0, 0, 2, 0),
        card(0.0, 1.0e20, 0, 0),
        "*INITIAL_VELOCITY_GENERATION",
        card(4, 2, 0.0, 0.0, 0.0, -6.0, 0),
        card(0.0, 0.0, 0.0, 0.0, 0.0, 0.0),
        "*CONTACT_AUTOMATIC_SURFACE_TO_SURFACE",
        card(1, 4, 3, 3, 0, 0, 1, 1),
        card(0.20, 0.20, 0.0, 0.0, 20.0, 0, 0.0, 1.0e20),
        card(1.0, 1.0),
        "*DATABASE_GLSTAT", card(2.0e-5, 1),
        "*DATABASE_RCFORC", card(2.0e-5, 1),
        "*DATABASE_RBDOUT", card(2.0e-5, 1),
        "*DATABASE_SPCFORC", card(2.0e-5, 1),
        "*DATABASE_NODOUT", card(2.0e-5, 1),
        "*DATABASE_HISTORY_NODE", card(mid_bot),
        "*END",
    ]) + "\n"
    name = "case09_z8.k" if refine_z else "case09_rc_beam_drop_hammer.k"
    (out_dir / name).write_bytes(deck.encode("ascii"))


# Case 10: Thin-Walled Square Steel Tube Axial Buckling (768 BT Shells + Single-Surface + dynain)
def gen_case10(out_dir):
    W, L, thick = 0.08, 0.24, 0.0025
    ns_side, nz = 8, 24
    perim = []
    for i in range(ns_side):
        perim.append((-0.5 * W + W * i / ns_side, -0.5 * W, 0))
    for i in range(ns_side):
        perim.append((+0.5 * W, -0.5 * W + W * i / ns_side, 1))
    for i in range(ns_side):
        perim.append((+0.5 * W - W * i / ns_side, +0.5 * W, 2))
    for i in range(ns_side):
        perim.append((-0.5 * W, +0.5 * W - W * i / ns_side, 3))
    np_ring = len(perim)  # 32

    nodes, shells, nmap = [], [], {}
    nid = 1
    for iz in range(nz + 1):
        z = L * iz / nz
        # Small symmetric lobe trigger (0.4 mm amplitude) to seed repeatable progressive concertina/diamond folding
        trig_z = math.sin(3.0 * math.pi * z / L)
        for ip, (x0, y0, face) in enumerate(perim):
            u_local = (ip % ns_side) / ns_side
            lobe = 0.0004 * trig_z * math.sin(math.pi * u_local)
            if face == 0:
                x, y = x0, y0 - lobe
            elif face == 2:
                x, y = x0, y0 + lobe
            elif face == 1:
                x, y = x0 + lobe, y0
            else:
                x, y = x0 - lobe, y0
            nmap[(iz, ip)] = nid
            nodes.append(f"{nid:8d}{x:16.8f}{y:16.8f}{z:16.8f}")
            nid += 1

    seid = 1
    for iz in range(nz):
        for ip in range(np_ring):
            ip2 = (ip + 1) % np_ring
            n1, n2 = nmap[(iz, ip)], nmap[(iz, ip2)]
            n3, n4 = nmap[(iz + 1, ip2)], nmap[(iz + 1, ip)]
            shells.append(f"{seid:8d}{1:8d}{n1:8d}{n2:8d}{n3:8d}{n4:8d}")
            seid += 1

    bot_ring = [nmap[(0, ip)] for ip in range(np_ring)]
    top_ring = [nmap[(nz, ip)] for ip in range(np_ring)]

    deck = "\n".join([
        "*KEYWORD",
        "*TITLE",
        "Bench4: Thin-Walled Square Steel Tube Axial Crushing + Single-Surface + dynain",
        "*CONTROL_TERMINATION", card(0.008, 0),
        "*CONTROL_TIMESTEP", card(0.0, 0.80),
        "*SECTION_SHELL",
        card(1, 2, 0.83333, 5),
        card(thick, thick, thick, thick),
        "*HOURGLASS", card(1, 4, 0.10),
        "*MAT_PIECEWISE_LINEAR_PLASTICITY",
        card(1, 7850.0, 2.00e11, 0.30, 2.50e8, 1.2e9, 1.0e20, 0.0),
        card(40.4, 5.0, 0, 0),
        card(0, 0, 0, 0, 0, 0, 0, 0),
        card(0, 0, 0, 0, 0, 0, 0, 0),
        "*PART", "SteelTube", card(1, 1, 1, 0, 1),
        "*NODE", *nodes,
        "*ELEMENT_SHELL", *shells,
        *set_list("*SET_NODE_LIST", 1, bot_ring),
        *set_list("*SET_NODE_LIST", 2, top_ring),
        "*BOUNDARY_SPC_SET", card(1, 0, 1, 1, 1, 1, 1, 1),
        "*CONSTRAINED_NODAL_RIGID_BODY_SPC",
        card(200, 0, 2, 0, 0, 0),
        card(0, 1, 1, 0, 1, 1, 1),
        *smooth_curve(1, 0.008, -0.024),
        "*BOUNDARY_PRESCRIBED_MOTION_RIGID", card(200, 3, 2, 1, 1.0),
        "*CONTACT_AUTOMATIC_SINGLE_SURFACE",
        card(0, 0, 0, 0),
        card(0.15, 0.15, 0.0, 0.0, 10.0, 0, 0.0, 1.0e20),
        card(1.0, 1.0),
        "*SET_PART_LIST", card(1), card(1),
        "*INTERFACE_SPRINGBACK_LSDYNA",
        card(1, 0),
        "*DATABASE_GLSTAT", card(5.0e-5, 1),
        "*DATABASE_SPCFORC", card(5.0e-5, 1),
        "*DATABASE_RBDOUT", card(5.0e-5, 1),
        "*END",
    ]) + "\n"
    (out_dir / "case10_steel_tube_crush_dynain.k").write_bytes(deck.encode("ascii"))


# Case 11: Base-Isolated Steel Portal Frame (CST=0 Rectangular Hughes-Liu Beams + ELFORM=3 Truss + Discrete Spring/Damper Bearings)
def gen_case11(out_dir):
    # The two columns and the girder each contain six rectangular HL beams.
    # The base sliders (1, 8) connect to ground nodes (101, 102) along X.
    nodes = [
        f"{101:8d}{-0.20:16.8f}{0.0:16.8f}{0.0:16.8f}",
        f"{102:8d}{+1.00:16.8f}{0.0:16.8f}{0.0:16.8f}",
        f"{199:8d}{0.60:16.8f}{10.0:16.8f}{0.50:16.8f}",  # beam orientation guide (+Y)
    ]
    nid = 1
    left_col, right_col, top_girder = [], [], []
    for i in range(7):
        nodes.append(f"{nid:8d}{0.0:16.8f}{0.0:16.8f}{1.0*i/6:16.8f}")
        left_col.append(nid)
        nid += 1
    for i in range(7):
        nodes.append(f"{nid:8d}{1.20:16.8f}{0.0:16.8f}{1.0*i/6:16.8f}")
        right_col.append(nid)
        nid += 1
    for i in range(1, 6):
        nodes.append(f"{nid:8d}{1.20*i/6:16.8f}{0.0:16.8f}{1.0:16.8f}")
        top_girder.append(nid)
        nid += 1
    g_chain = [left_col[-1]] + top_girder + [right_col[-1]]

    beams = []
    beid = 1
    for chain in (left_col, right_col, g_chain):
        for a, b in zip(chain[:-1], chain[1:]):
            beams.append(f"{beid:8d}{1:8d}{a:8d}{b:8d}{199:8d}")
            beid += 1
    # Diagonal ELFORM=3 trusses
    beams.append(f"{beid:8d}{2:8d}{left_col[0]:8d}{right_col[-1]:8d}{0:8d}")
    beid += 1
    beams.append(f"{beid:8d}{2:8d}{right_col[0]:8d}{left_col[-1]:8d}{0:8d}")

    frame_nids = left_col + right_col + top_girder
    top_roof_mid = top_girder[2]  # (0.60, 0, 1.0)

    deck = "\n".join([
        "*KEYWORD", "*TITLE", "Case11: Base-Isolated Steel Braced Portal Frame (Rect HL Beam + Truss + Discrete)",
        "*CONTROL_TERMINATION", card(0.040, 0),
        "*CONTROL_TIMESTEP", card(0.0, 0.80),
        "*SECTION_BEAM", card(1, 1, 0.83333, 2, 0), card(0.08, 0.08, 0.10, 0.10),
        "*SECTION_BEAM", card(2, 3), card(4.0e-4),
        "*SECTION_DISCRETE", card(3, 0, 0.0, 0.0, 0.0, 0.0), card(0.0, 0.0),
        "*MAT_PLASTIC_KINEMATIC",
        card(1, 7850.0, 2.00e11, 0.30, 3.45e8, 1.50e9, 0.50),
        card(0.0, 0.0, 1.0e20),
        "*MAT_SPRING_ELASTIC", card(3, 1.50e6),
        "*MAT_DAMPER_VISCOUS", card(4, 3.50e3),
        "*PART", "FrameRectBeams", card(1, 1, 1),
        "*PART", "DiagTrusses", card(2, 2, 1),
        "*PART", "IsoSprings", card(3, 3, 3),
        "*PART", "IsoDampers", card(4, 3, 4),
        "*NODE", *nodes,
        "*ELEMENT_BEAM", *beams,
        "*ELEMENT_DISCRETE",
        f"{101:8d}{3:8d}{101:8d}{left_col[0]:8d}",
        f"{102:8d}{3:8d}{102:8d}{right_col[0]:8d}",
        f"{103:8d}{4:8d}{101:8d}{left_col[0]:8d}",
        f"{104:8d}{4:8d}{102:8d}{right_col[0]:8d}",
        "*ELEMENT_MASS",
        f"{201:8d}{left_col[-1]:8d}{250.0:16.8f}",
        f"{202:8d}{top_roof_mid:8d}{500.0:16.8f}",
        f"{203:8d}{right_col[-1]:8d}{250.0:16.8f}",
        *set_list("*SET_NODE_LIST", 1, [101, 102]),
        *set_list("*SET_NODE_LIST", 2, [left_col[0], right_col[0]]),
        *set_list("*SET_NODE_LIST", 3, frame_nids),
        "*BOUNDARY_SPC_SET", card(1, 0, 1, 1, 1, 1, 1, 1),
        "*BOUNDARY_SPC_SET", card(2, 0, 0, 1, 1, 1, 0, 1),
        "*BOUNDARY_SPC_SET", card(3, 0, 0, 1, 0, 1, 0, 1),
        "*INITIAL_VELOCITY_GENERATION",
        card(3, 3, 0.0, 2.50, 0.0, 0.0, 0),
        card(0.0, 0.0, 0.0, 0.0, 0.0, 0.0),
        "*DATABASE_GLSTAT", card(2.0e-4, 1),
        "*DATABASE_SPCFORC", card(2.0e-4, 1),
        "*DATABASE_NODOUT", card(2.0e-4, 1),
        "*DATABASE_HISTORY_NODE", card(top_roof_mid, left_col[0]),
        "*END",
    ]) + "\n"
    (out_dir / "case11_isolated_portal_frame.k").write_bytes(deck.encode("ascii"))


# Case 12: High-Velocity Eroding Projectile Penetration (*CONTACT_ERODING_SURFACE_TO_SURFACE)
def gen_case12(out_dir):
    ns, es, _, nid, eid = brick_mesh(1, 1, 1, 0.04, 0.08, 2, 0.04, 0.08, 2, 0.0605, 0.1205, 3)
    nt, et, mt_map, _, _ = brick_mesh(nid, eid, 2, 0.0, 0.12, 6, 0.0, 0.12, 6, 0.0, 0.06, 3)
    rim = sorted({
        mt_map[(ix, iy, iz)]
        for ix in range(7) for iy in range(7) for iz in range(4)
        if ix in (0, 6) or iy in (0, 6)
    })
    deck = "\n".join([
        "*KEYWORD", "*TITLE", "Case12: Eroding Projectile Penetration into Brittle Target Slab",
        "*CONTROL_TERMINATION", card(1.0e-3, 0),
        "*CONTROL_TIMESTEP", card(0.0, 0.60),
        "*SECTION_SOLID", card(1, 1),
        "*HOURGLASS", card(1, 4, 0.05),
        "*MAT_ELASTIC", card(1, 7850.0, 2.00e11, 0.30),
        "*MAT_CSCM_CONCRETE",
        card(2, 2400.0, 1, 0.0, 1, 1.12, 0.0, 0),
        card(0.0),
        card(3.50e7, 0.019, 4),
        "*PART", "SteelProjectile", card(1, 1, 1, 0, 1),
        "*PART", "CSCMTargetSlab", card(2, 1, 2, 0, 1),
        "*NODE", *ns, *nt,
        "*ELEMENT_SOLID", *es, *et,
        *set_list("*SET_NODE_LIST", 1, rim),
        "*BOUNDARY_SPC_SET", card(1, 0, 1, 1, 1, 0, 0, 0),
        "*INITIAL_VELOCITY_GENERATION",
        card(1, 2, 0.0, 0.0, 0.0, -75.0, 0),
        card(0.0, 0.0, 0.0, 0.0, 0.0, 0.0),
        "*CONTACT_ERODING_SURFACE_TO_SURFACE",
        card(2, 1, 3, 3, 0, 0, 1, 1),
        card(0.10, 0.10, 0.0, 0.0, 0.0, 0, 0.0, 1.0e20),
        card(1.0, 1.0),
        card(1, 1, 1),
        "*DATABASE_GLSTAT", card(2.0e-5, 1),
        "*DATABASE_MATSUM", card(2.0e-5, 1),
        "*DATABASE_RCFORC", card(2.0e-5, 1),
        "*END",
    ]) + "\n"
    (out_dir / "case12_eroding_projectile_slab.k").write_bytes(deck.encode("ascii"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out-dir", type=Path, required=True, help="directory for the 12 .k decks")
    parser.add_argument("--case09-z8", action="store_true",
                        help="generate only the M19 audit variant with eight concrete layers")
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    if args.case09_z8:
        gen_case09(args.out_dir, refine_z=True)
        return
    for generate in (
        gen_case01, gen_case02, gen_case03, gen_case04, gen_case05, gen_case06,
        gen_case07, gen_case08, gen_case09, gen_case10, gen_case11, gen_case12,
    ):
        generate(args.out_dir)
    print(f"Generated 12 OpenExplicit validation decks in {args.out_dir}")


if __name__ == "__main__":
    main()
