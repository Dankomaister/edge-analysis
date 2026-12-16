"""Optional vector plots for the guide. Run after the single-frame export on the reference page."""
import argparse
import math
import os
from pathlib import Path
import re
import subprocess

# Analysis::rim_atoms(0), in canonical boundary order for frame 586.
RIM = [185, 298, 304, 199, 168, 206, 302, 207, 312, 198, 162, 194, 153,
       183, 188, 154, 303, 208, 209, 150, 301, 315, 166, 305, 182, 191,
       334, 319, 296, 332, 333, 157, 211, 340]
TRACE = {tuple(sorted((u, v))) for u, v in zip(RIM, RIM[1:] + RIM[:1])}
MOTIF = ['#647988', '#3657a5', '#bb491d', '#006f68']
DEST = Path(__file__).parent


def read_xyz(f):
    count, header = int(next(f)), next(f)
    return header, [next(f).split() for _ in range(count)]


def positions(rows):
    return {i: tuple(map(float, r[1:4])) for i, r in enumerate(rows, 1)}


def pdf(name, elements, bounds):
    x, y, w, h = bounds
    svg = ('<svg xmlns="http://www.w3.org/2000/svg" width="1000" '
           f'height="{1000*h/w}" viewBox="{x} {y} {w} {h}">'
           + ''.join(elements) + '</svg>')
    subprocess.run(['rsvg-convert', '-f', 'pdf', '-o', DEST / (name + '.pdf')],
                   input=svg.encode(), check=True, env=dict(os.environ, SOURCE_DATE_EPOCH='0'))


def line(a, b, color, width, extra=''):
    return (f'<path d="M {a[0]} {a[1]} L {b[0]} {b[1]}" stroke="{color}" '
            f'stroke-width="{width}" stroke-linecap="round" {extra}/>')


def dot(p, r, color, edge='none', width=0):
    return (f'<circle cx="{p[0]}" cy="{p[1]}" r="{r}" fill="{color}" '
            f'stroke="{edge}" stroke-width="{width}"/>')


def rotate(x, y, angle):
    c, s = math.cos(angle), math.sin(angle)
    return x*c-y*s, y*c+x*s


def cover(x, y, z):
    # The long axis points to the right, tilted slightly out of the page.
    x, y = rotate(x, y, .83)
    z, x = rotate(z, x, -.31)
    z, y = rotate(z, y, .16)
    return z, -y, -x


def junction(x, y, z):
    # This azimuth separates the three attachments from the other carbon atoms.
    x, y = rotate(x, y, math.radians(-86))
    return x, -z, -y


def molecule(name, pos, bonds, view, iron=True, *, other=(), bounds=None):
    # Radial shading and depth sorting give a scalable ball-and-stick projection.
    palette = dict(iron=('#92d7ca', '#278980', '#0b474a'),
                   front=('#bacdd4', '#47677d', '#152b42'),
                   back=('#edf3f6', '#b2c4cd', '#849ba9'),
                   rim=('#ffdf9a', '#f2762a', '#ac3210'))
    if other:
        palette['outside'] = ('#ffd5da', '#b13e5c', '#72233b')
        palette['attached'] = ('#fff4c2', '#efaf26', '#98520c')
    defs = []
    for key, (light, mid, dark) in palette.items():
        defs.append(f'<radialGradient id="{key}" cx=".35" cy=".29" r=".72">'
                    f'<stop stop-color="{light}"/><stop offset=".6" stop-color="{mid}"/>'
                    f'<stop offset="1" stop-color="{dark}"/></radialGradient>')
    points = {i: view(*p) for i, p in pos.items()}
    center = sum(points[i][2] for i in RIM) / len(RIM)
    layers, extent = [], []
    for i, (x, y, z) in points.items():
        if i <= 147:
            if not iron:
                continue
            key, radius = 'iron', 1.24
        elif i in other:
            key, radius = 'outside', .33
        elif other and i in {204, 202, 324}:
            key, radius = 'attached', .35
        elif i in RIM:
            key, radius = 'rim', .395
        else:
            key, radius = ('front' if z >= center else 'back'), .26
        layers.append((z, dot((x, y), radius, f'url(#{key})')))
        extent.extend([(x-radius, y-radius), (x+radius, y+radius)])
    for i, j in bonds:
        a, b = points[i], points[j]
        z = (a[2]+b[2])/2
        if (i, j) in TRACE:
            col, w = '#ed7028', .296
        else:
            col, w = ('#486578' if z >= center else '#adbfca'), .145
        # Shorten the stick at each ball to leave the highlight visible.
        length = math.dist(a[:2], b[:2])
        r, s = (.395 if atom in RIM else .26 for atom in (i, j))
        if length > r+s:
            dx, dy = ((q-p)/length for p, q in zip(a[:2], b[:2]))
            layers.append((z-w, line((a[0]+r*.87*dx, a[1]+r*.87*dy),
                                     (b[0]-s*.87*dx, b[1]-s*.87*dy), col, w)))
    x, y = zip(*extent)
    pdf(name, defs + [s for _, s in sorted(layers)],
        bounds or (min(x)-.1, min(y)-.1, max(x)-min(x)+.2, max(y)-min(y)+.2))


def sheet(rows, bonds, width):
    pts = {int(r[4]): (float(r[1]), -float(r[3])) for r in rows if r[0] == 'C'}
    model = [(float(r[1]), -float(r[3])) for r in rows if r[0] == 'X']
    colors = {int(r[4]): MOTIF[int(r[-1])] for r in rows if r[0] == 'C'}
    wall = []
    for i, j in bonds:
        x, y = pts[i]
        u, v = pts[j]
        if abs(x-u) > width/2:
            jump = math.copysign(width, x-u)
            wall.extend([line((x, y), (u+jump, v), '#428982', .11),
                         line((x-jump, y), (u, v), '#428982', .11)])
        else:
            wall.append(line((x, y), (u, v), '#97acb7', .085))
    for i, p in pts.items():
        if colors[i] != MOTIF[0]:
            wall.append(dot(p, .32, colors[i], 'white', .05))
        else:
            wall.append(dot(p, .16, colors[i]))
    # Anchor the seam callouts to the same projected coordinates as the atoms.
    seam = []
    for atom in (194, 153):
        x, y = pts[atom]
        seam.append(dot((x, y), .43, 'none', '#a03251', .09))
        seam.append(line((x, y+.43), (x, 9.96), '#a03251', .04))
    pdf('sheet', wall + seam, (-width/2, -10.2, width, 21.6))

    # Magnify the protruding hexagon. Dashed segments are construction lines.
    detail = list(wall)
    for a, b in zip(model[19:30], model[20:31]):
        detail.append(line(a, b, '#ad3454', .045,
                           'stroke-dasharray=".1 .085"'))
    for p in model[19:31]:
        detail.append(dot(p, .112, 'white', '#ad3454', .046))
    pdf('overlay', detail, (1.0, 5.85, 8.6, 5.6))


def main(source, prefix):
    with open(source) as f:
        for _ in range(587):
            source_header, original = read_xyz(f)
    with open(prefix+'-aligned.xyz') as f:
        aligned_header, aligned = read_xyz(f)
    with open(prefix+'-unwrapped.xyz') as f:
        header, rows = read_xyz(f)
    if ('timestep=29300000 ' not in source_header
            or 'frame=586 ' not in aligned_header or 'frame=586 ' not in header
            or 'edge_words=">00100101010021101"' not in header
            or len(original) != 452 or len(aligned) != 452 or len(rows) != 280
            or any(r[0] != 'Fe' for r in aligned[:147])):
        raise ValueError('Expected the single-frame export described on the reference page')
    width = float(re.search(r'Lattice="([0-9.]+)', header)[1])
    # The unwrapped export stores neighbor indices in sheet order.
    ids = [int(r[4]) for r in rows if r[0] == 'C']
    bonds = [(i, ids[j-1]) for i, r in zip(ids, rows) for j in map(int, r[5:9])
             if j and i < ids[j-1]]
    if len(ids) != 246 or len(bonds) != 359 or not TRACE.issubset(bonds):
        raise ValueError('The sheet does not match the frame 586 carbon network')
    tube = {i: p for i, p in positions(aligned).items() if i <= 147 or i in ids}
    molecule('frame586', tube, bonds, cover)
    molecule('axial', tube, bonds, lambda x, y, z: (x, y, -z), iron=False)
    molecule('input', {i: p for i, p in positions(original).items() if i in tube},
             bonds, lambda x, y, z: (x, -y, z))
    molecule('upright', tube, bonds, lambda x, y, z: (x, -z, -y))
    # Same projection and scale with and without metal. Show the other 59
    # carbons as individual points, omitting bonds outside the tube.
    points = positions(aligned)
    other = points.keys() - tube.keys()
    for include_iron, name in [(True, 'junction'), (False, 'carbons')]:
        molecule(name, points, bonds, junction, iron=include_iron,
                 other=other, bounds=(-9, -11, 19, 34))
    sheet(rows, bonds, width)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source', help='Original (8,8) research trajectory')
    parser.add_argument('prefix', help='Output prefix of the frame 586 export')
    args = parser.parse_args()
    main(args.source, args.prefix)
