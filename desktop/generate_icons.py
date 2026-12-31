"""Render the OpenExplicit hexahedron mark and native icon containers (stdlib only)."""
from pathlib import Path
from struct import pack
from zlib import compress, crc32
from math import ceil, sqrt

OUT = Path(__file__).parent / "src-tauri/icons"
OUT.mkdir(exist_ok=True)
N = 1024
rows = [bytearray(N * 4) for _ in range(N)]


def polygon(color, *vertices):
    points = [(x * N / 128, y * N / 128) for x, y in vertices]
    for y, row in enumerate(rows):
        cuts = sorted(x1 + (y + .5 - y1) * (x2 - x1) / (y2 - y1)
                      for (x1, y1), (x2, y2) in zip(points, points[1:] + points[:1])
                      if min(y1, y2) <= y + .5 < max(y1, y2))
        for left, right in zip(cuts[::2], cuts[1::2]):
            a, b = ceil(left - .5), ceil(right - .5)
            row[4*a:4*b] = bytes.fromhex(color + "ff") * (b - a)


radius = N * .225
for y, row in enumerate(rows):
    dy = max(0, radius - min(y + .5, N - y - .5))
    pad = round(radius - sqrt(radius**2 - dy**2))
    row[4*pad:4*(N-pad)] = bytes([12, 24 + y*9//N, 46 + y*15//N, 255]) * (N - pad*2)
polygon("e3f8ff", (64, 12), (111, 37), (64, 62), (17, 37))
polygon("2698f5", (15, 42), (61, 67), (61, 117), (15, 92))
polygon("3ee1cb", (67, 67), (113, 42), (113, 92), (67, 117))
for a, b in [((39, 24), (89, 50)), ((39, 50), (89, 24)),
             ((15, 67), (63, 93)), ((65, 93), (113, 67))]:
    polygon("11243b", (a[0], a[1]-1.6), (b[0], b[1]-1.6),
            (b[0], b[1]+1.6), (a[0], a[1]+1.6))
for x in [38, 90]:
    polygon("11243b", (x-1.6, 53), (x+1.6, 53), (x+1.6, 106), (x-1.6, 106))
polygon("ffb349", (90, 22), (112, 34), (90, 46), (68, 34))


def chunk(name, data):
    return pack(">I", len(data)) + name + data + pack(">I", crc32(name + data))


def png(size):
    stride = N // size
    scan = bytearray()
    for y in range(0, N, stride):
        scan.append(0)
        line = b''.join(rows[y:y+stride])
        for x in range(0, 4*N, 4*stride):
            block = b''.join(line[i:i+4*stride] for i in range(x, len(line), 4*N))
            active = sum(block[3::4]) // 255
            for c in range(3):
                scan.append(round(sum(block[c::4]) / max(1, active)))
            scan.append(round(255*active / stride**2))
    header = pack(">IIBBBBB", size, size, 8, 6, 0, 0, 0)
    return (b'\x89PNG\r\n\x1a\n' + chunk(b'IHDR', header)
            + chunk(b'IDAT', compress(scan, 9)) + chunk(b'IEND', b''))


images = {s: png(s) for s in (16, 32, 48, 64, 128, 256, 512, 1024)}
for name, s in [('32x32', 32), ('128x128', 128), ('128x128@2x', 256), ('icon', 512)]:
    (OUT / (name + '.png')).write_bytes(images[s])
entries = b''
payload = b''
sizes = (16, 32, 48, 64, 128, 256)
for s in sizes:
    entries += pack('<BBBBHHII', s % 256, s % 256, 0, 0, 1, 32, len(images[s]),
                    6 + 16 * len(sizes) + len(payload))
    payload += images[s]
(OUT / 'icon.ico').write_bytes(pack('<HHH', 0, 1, len(sizes)) + entries + payload)
body = b''.join(name + pack('>I', 8 + len(images[s])) + images[s] for name, s in
                [(b'icp4', 16), (b'icp5', 32), (b'icp6', 64), (b'ic07', 128),
                 (b'ic08', 256), (b'ic09', 512), (b'ic10', 1024)])
(OUT / 'icon.icns').write_bytes(b'icns' + pack('>I', 8 + len(body)) + body)
