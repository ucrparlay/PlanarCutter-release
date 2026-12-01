#!/usr/bin/env python3
"""Draws root separators over the whole road network.

  plot_graph_seps.py graph.bin separators.csv out_prefix METHOD:LABEL ...
                     [--figw 3.4] [--trim 0.001] [--title T] [--attrib A]

separators.csv has the lines "method,vertex,lat,lon" written by tools/root_sep
(a header line is optional). Each METHOD:LABEL argument selects the separator
of one method and names it in the legend. Writes out_prefix.png and
out_prefix.pdf.

Every edge of the graph is rasterized as a thin gray line, shaded by density
so that dense regions read darker; the separator vertices are drawn on top as
vector markers. The figure is drawn at its print size (--figw inches wide,
font sizes in pt as printed) with the road network as a 300-dpi raster.

Projection: equirectangular, x scaled by the cosine of the mean latitude. The
extent is the [trim, 1 - trim] quantile box of all vertices, which drops
far-away islands, widened where needed to include every separator vertex.
"""
import argparse
import csv
import math

import matplotlib
matplotlib.use('Agg')
from matplotlib.backends import backend_pdf
import matplotlib.pyplot as plt
import numpy as np

plt.rcParams.update({
    'font.family': 'serif',
    'font.serif': ['cmr10'],
    'mathtext.fontset': 'cm',
    'axes.formatter.use_mathtext': True,
    'axes.unicode_minus': False,
    'pdf.fonttype': 42,
    'ps.fonttype': 42,
})

DPI = 300
# Edges are rasterized in chunks of this many to bound the memory.
EDGE_CHUNK = 20_000_000
# Longest edge, in pixel steps, that is sampled at every pixel.
MAX_STEPS = 4096

_unpack_rgb = backend_pdf.PdfFile._unpack


def _unpack_gray(self, im):
    """Stores a pure gray image as DeviceGray in the PDF instead of RGB.

    The road raster is pure gray; this makes it a third of the size.
    """
    rgb, alpha = _unpack_rgb(self, im)
    if (rgb.ndim == 3 and rgb.shape[2] == 3
            and (rgb[..., 0] == rgb[..., 1]).all()
            and (rgb[..., 1] == rgb[..., 2]).all()):
        rgb = np.ascontiguousarray(rgb[..., :1])
    return rgb, alpha


backend_pdf.PdfFile._unpack = _unpack_gray

parser = argparse.ArgumentParser()
parser.add_argument('graph')
parser.add_argument('csv')
parser.add_argument('out')
parser.add_argument('methods', nargs='+')
parser.add_argument('--figw', type=float, default=3.4,
                    help='printed width in inches')
parser.add_argument('--trim', type=float, default=0.001)
parser.add_argument('--fontsize', type=float, default=8)
parser.add_argument('--levels', type=int, default=8)
parser.add_argument('--title', default='')
parser.add_argument('--attrib', default='')
args = parser.parse_args()

# .bin layout: uint64 n, m; 8n bytes of vertex ids; float32 lat[n], lon[n];
# uint32 edge_u[m], edge_v[m], weight[m].
with open(args.graph, 'rb') as f:
    n, m = np.frombuffer(f.read(16), dtype='<u8')
    n, m = int(n), int(m)
    f.seek(16 + 8 * n)
    lat = np.frombuffer(f.read(4 * n), dtype='<f4').astype(np.float64)
    lon = np.frombuffer(f.read(4 * n), dtype='<f4').astype(np.float64)
    edge_u = np.frombuffer(f.read(4 * m), dtype='<u4')
    edge_v = np.frombuffer(f.read(4 * m), dtype='<u4')

# separators[method] = [(lat, lon), ...]
separators = {}
for row in csv.reader(open(args.csv)):
    if row[0] == 'method':
        continue
    separators.setdefault(row[0], []).append((float(row[2]), float(row[3])))
methods = [s.split(':', 1) for s in args.methods]

lat0, lat1 = np.quantile(lat, [args.trim, 1 - args.trim])
lon0, lon1 = np.quantile(lon, [args.trim, 1 - args.trim])
for method, _ in methods:
    for la, lo in separators[method]:
        lat0, lat1 = min(lat0, la), max(lat1, la)
        lon0, lon1 = min(lon0, lo), max(lon1, lo)
pad = 0.02
lat_span, lon_span = lat1 - lat0, lon1 - lon0
lat0 -= pad * lat_span
lat1 += pad * lat_span
lon0 -= pad * lon_span
lon1 += pad * lon_span
cos_lat = math.cos(math.radians((lat0 + lat1) / 2))
width = int(round(args.figw * DPI))
height = int(round(width * (lat1 - lat0) / ((lon1 - lon0) * cos_lat)))
scale_x = (width - 1) / (lon1 - lon0)
scale_y = (height - 1) / (lat1 - lat0)
px = ((lon - lon0) * scale_x).astype(np.float32)
py = ((lat1 - lat) * scale_y).astype(np.float32)
del lat, lon

# Rasterize the edges: sample each segment at steps of about one pixel and
# count the samples per pixel.
counts = np.zeros(width * height, dtype=np.uint32)
for begin in range(0, m, EDGE_CHUNK):
    u = edge_u[begin:begin + EDGE_CHUNK]
    v = edge_v[begin:begin + EDGE_CHUNK]
    x0, y0, x1, y1 = px[u], py[u], px[v], py[v]
    inside = (((x0 >= 0) & (x0 < width) & (y0 >= 0) & (y0 < height))
              | ((x1 >= 0) & (x1 < width) & (y1 >= 0) & (y1 < height)))
    x0, y0, x1, y1 = x0[inside], y0[inside], x1[inside], y1[inside]
    length = np.maximum(np.abs(x1 - x0), np.abs(y1 - y0))
    steps = np.minimum(np.ceil(length).astype(np.int64), MAX_STEPS) + 1
    # Sample j of edge i lies at fraction t = j / (steps[i] - 1).
    idx = np.repeat(np.arange(len(steps)), steps)
    first_sample = np.repeat(np.cumsum(steps) - steps, steps)
    t = ((np.arange(len(idx)) - first_sample)
         / np.maximum(1, np.repeat(steps - 1, steps)))
    xs = (x0[idx] + (x1[idx] - x0[idx]) * t).astype(np.int64)
    ys = (y0[idx] + (y1[idx] - y0[idx]) * t).astype(np.int64)
    ok = (xs >= 0) & (xs < width) & (ys >= 0) & (ys < height)
    counts += np.bincount(ys[ok] * width + xs[ok],
                          minlength=width * height).astype(np.uint32)
counts = counts.reshape(height, width).astype(np.float64)
cap = np.quantile(counts[counts > 0], 0.99) if (counts > 0).any() else 1
shade = np.clip(np.log1p(counts) / np.log1p(cap), 0, 1)
# A few gray levels compress much better and look the same at print size.
shade = np.round(shade * args.levels) / args.levels
# White background, roads from light to mid gray.
gray = 1.0 - 0.62 * shade

# The axes fill the figure exactly, so the raster maps 1:1 to output pixels;
# nearest-neighbor interpolation keeps the few gray levels.
fig = plt.figure(figsize=(args.figw, args.figw * height / width), dpi=DPI)
ax = fig.add_axes([0, 0, 1, 1])
ax.imshow(gray, cmap='gray', vmin=0, vmax=1, extent=(0, width, height, 0),
          interpolation='nearest', rasterized=True)
styles = [
    dict(marker='x', s=9, linewidths=0.7, color='#1f4fd1'),
    dict(marker='o', s=4, color='#d62728', edgecolors='none'),
]
for i, (method, label) in enumerate(methods):
    points = separators[method]
    ax.scatter([(lo - lon0) * scale_x for la, lo in points],
               [(lat1 - la) * scale_y for la, lo in points],
               label=f'{label} ({len(points)} vertices)', zorder=3 + i,
               **styles[i % 2])
ax.set_xlim(0, width)
ax.set_ylim(height, 0)
ax.set_xticks([])
ax.set_yticks([])
# The legend goes below the map: inside, it could cover separator vertices.
ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.01), ncol=len(methods),
          fontsize=args.fontsize, frameon=False, markerscale=1.6,
          handletextpad=0.2, columnspacing=1.5, borderaxespad=0.2)
if args.title:
    ax.set_title(args.title, fontsize=args.fontsize + 1)
if args.attrib:
    ax.text(0.01, 0.005, args.attrib.replace('©', r'$\copyright$'),
            transform=ax.transAxes, fontsize=args.fontsize - 2,
            color='#444444', va='bottom')
for ext in ('png', 'pdf'):
    fig.savefig(f'{args.out}.{ext}', bbox_inches='tight', dpi=DPI)
print(f'{args.out}: {width}x{height} px, {m} edges, '
      f'extent lon {lon0:.2f}..{lon1:.2f} lat {lat0:.2f}..{lat1:.2f}')
