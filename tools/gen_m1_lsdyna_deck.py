#!/usr/bin/env python3
"""Generate the SI-unit M1 compression bar for LS-DYNA R12."""

import argparse
from pathlib import Path


def write_node_set(out, sid, nodes):
    out.write(f"*SET_NODE_LIST\n{sid:10d}\n")
    for first in range(0, len(nodes), 8):
        out.write("".join(f"{node:10d}" for node in nodes[first:first + 8]) + "\n")


def write_deck(out, mesh, steps):
    # ENDTIM is mandatory even for ENDCYC runs. Allow 10 us per requested
    # cycle, more than twice the initial CFL step of the coarser mesh.
    end_time = max(0.020, steps * 1.0e-5)
    material = """*MAT_ELASTIC
$ MID, RO, E, PR
1,2400.0,3.0E10,0.2"""
    write_bar(out, mesh, stage="M1", steps=steps, end_time=f"{end_time:.3E}",
              material=material, part="Elastic bar", delta=0.001)


def write_bar(out, mesh, *, stage, steps, end_time, material, part, delta, extra_output=""):
    """Shared bar topology, support sets, 20 ms quintic and probes."""
    nx = nz = 10 if mesh == "s" else 50
    ny = 5 * nx
    row = nx + 1
    layer = row * (nz + 1)

    def nid(ix, iy, iz):
        return 1 + ix + row * iz + layer * iy

    out.write(f"""*KEYWORD
*TITLE
FHY-GPUFEM {stage} Mesh-{mesh.upper()} compression bar (m, kg, s)
*CONTROL_TERMINATION
$ ENDTIM, ENDCYC
{end_time},{steps}
*CONTROL_TIMESTEP
$ DTINIT, TSSFAC
0.0,0.80
*CONTROL_BULK_VISCOSITY
$ Q1, Q2, TYPE
1.5,0.06,1
*CONTROL_ENERGY
$ HGEN
         2
*SECTION_SOLID
$ SECID, ELFORM
1,1
*HOURGLASS
$ HGID, IHQ, QM, IBQ, Q1, Q2
1,4,0.05,0,1.5,0.06
{material}
*PART
{part}
$ PID, SECID, MID, EOSID, HGID
1,1,1,0,1
*NODE
""")
    # Mesh-S and Mesh-L have exact decimal pitches of 0.020 and 0.004 m.
    for iy in range(ny + 1):
        for iz in range(nz + 1):
            for ix in range(nx + 1):
                x, y, z = (ix - nx // 2) / ny, iy / ny, (iz - nz // 2) / ny
                out.write(f"{nid(ix, iy, iz):8d}{x:16.6f}{y:16.6f}{z:16.6f}\n")

    # x runs fastest, then z, then y. Hex8 corners follow +x, +y, +z.
    out.write("*ELEMENT_SOLID\n")
    offsets = (0, 1, layer + 1, layer, row, row + 1, row + layer + 1, row + layer)
    for iy in range(ny):
        for iz in range(nz):
            for ix in range(nx):
                eid = 1 + ix + nx * (iz + nz * iy)
                first = nid(ix, iy, iz)
                corners = "".join(f"{first + offset:8d}" for offset in offsets)
                out.write(f"{eid:8d}{1:8d}{corners}\n")

    mx, my, mz = nx // 2, ny // 2, nz // 2
    bottom = range(1, layer + 1)
    x_lock = [nid(mx, 0, iz) for iz in range(nz + 1)]
    z_lock = [nid(ix, 0, mz) for ix in range(nx + 1)]
    top = range(ny * layer + 1, (ny + 1) * layer + 1)
    for sid, nodes in enumerate((bottom, x_lock, z_lock, top), 1):
        write_node_set(out, sid, nodes)

    # R12 concatenates A80 function cards. Keep full precision for delta.
    r = "MIN(50.*TIME,1.)"
    shape = f"{r}**3*(10.-{r}*(15.-6.*{r}))"
    scale = f"{-delta}*".upper()
    if len(scale + shape) > 80:
        scale += "\n"
    out.write(f"""*BOUNDARY_SPC_SET
$ NSID, CID, DOFX, DOFY, DOFZ, DOFRX, DOFRY, DOFRZ
1,0,0,1,0,0,0,0
2,0,1,0,0,0,0,0
3,0,0,0,1,0,0,0
*DEFINE_CURVE_FUNCTION
         1
{scale}{shape}
*BOUNDARY_PRESCRIBED_MOTION_SET
$ NSID, DOF, VAD, LCID, SF
4,2,2,1,1.0
{extra_output}*DATABASE_SPCFORC
1.0E-4,1
*DATABASE_GLSTAT
1.0E-4,1
*DATABASE_NODOUT
1.0E-4,1
*DATABASE_NODFOR
1.0E-4,1
*DATABASE_NODAL_FORCE_GROUP
$ Bottom resultant
1,0
*DATABASE_NODAL_FORCE_GROUP
$ Top resultant
4,0
*DATABASE_HISTORY_NODE
$ Bottom, middle, top centers. Mid-height -x, +x, -z, +z face centers.
""")
    probes = (nid(mx, 0, mz), nid(mx, my, mz), nid(mx, ny, mz),
              nid(0, my, mz), nid(nx, my, mz), nid(mx, my, 0), nid(mx, my, nz))
    out.write("".join(f"{node:10d}" for node in probes) + "\n*END\n")
    print(f"Mesh-{mesh.upper()} nodes={layer * (ny + 1)} elements={nx * ny * nz} "
          f"bottom={len(bottom)} x_lock={len(x_lock)} z_lock={len(z_lock)} top={len(top)}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mesh", choices=("s", "l"), default="s")
    parser.add_argument("--steps", type=int, default=0, help="ENDCYC (0 runs to 20 ms)")
    parser.add_argument("--out", type=Path, required=True, help="directory for main.k")
    args = parser.parse_args()
    if not 0 <= args.steps <= 2147483647:
        parser.error("--steps must be a nonnegative signed 32-bit integer")
    args.out.mkdir(parents=True, exist_ok=True)
    path = args.out / "main.k"
    with path.open("w", encoding="ascii", newline="\n") as out:
        write_deck(out, args.mesh, args.steps)
    print(path)


if __name__ == "__main__":
    main()
