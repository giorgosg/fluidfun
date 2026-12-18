#!/usr/bin/env python3
"""Draws performance.svg, the chart on the Performance page (performance.md), from the table there. It is transparent, for
the light plate extra.css puts behind SVG images.
Usage: python3 performance.py > performance.svg"""
import math

counts = [2000, 5000, 10000, 20000, 50000]
# ms a step, the table in performance.md
lines = [
	("LiquidFun, 1 thread", "#444444", "6 4", [0.78, 1.95, 4.08, 8.35, 22.16]),
	("fluidfun, one size, 1 worker", "#5aa0dc", "", [1.36, 3.19, 6.24, 12.41, 32.77]),
	("fluidfun, one size, 6 workers", "#174a7a", "", [0.83, 1.24, 2.01, 3.51, 8.25]),
	("fluidfun, default sizes, 1 worker", "#e8913a", "", [0.80, 1.33, 2.09, 3.32, 5.89]),
	("fluidfun, default sizes, 6 workers", "#8a4208", "", [0.65, 0.87, 1.20, 1.53, 2.39]),
]

W, H = 640, 400
left, right, top, bottom = 60, 250, 20, 50
x0, x1 = math.log10(1500), math.log10(60000)
y0, y1 = math.log10(0.5), math.log10(40)


def X(n):
	return left + (math.log10(n) - x0) / (x1 - x0) * (W - left - right)


def Y(ms):
	return H - bottom - (math.log10(ms) - y0) / (y1 - y0) * (H - top - bottom)


out = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" '
	   'font-family="sans-serif" font-size="12">']
for ms in [0.5, 1, 2, 5, 10, 20, 40]:
	y = Y(ms)
	out.append(f'<line x1="{left}" y1="{y:.1f}" x2="{W - right}" y2="{y:.1f}" stroke="#a8a8a8"/>')
	out.append(f'<text x="{left - 6}" y="{y + 4:.1f}" text-anchor="end" fill="#222">{ms:g}</text>')
for n in counts:
	x = X(n)
	out.append(f'<line x1="{x:.1f}" y1="{top}" x2="{x:.1f}" y2="{H - bottom}" stroke="#a8a8a8"/>')
	out.append(f'<text x="{x:.1f}" y="{H - bottom + 16}" text-anchor="middle" fill="#222">{n:,}</text>')
out.append(f'<text x="{(left + W - right) / 2:.0f}" y="{H - 10}" text-anchor="middle" fill="#222">particles spawned</text>')
out.append(f'<text transform="translate(16 {(top + H - bottom) / 2:.0f}) rotate(-90)" text-anchor="middle" '
		   'fill="#222">ms a step (log scale)</text>')
for k, (name, colour, dash, ms) in enumerate(lines):
	points = " ".join(f"{X(n):.1f},{Y(v):.1f}" for n, v in zip(counts, ms))
	extra = f' stroke-dasharray="{dash}"' if dash else ""
	out.append(f'<polyline points="{points}" fill="none" stroke="{colour}" stroke-width="2.5"{extra}/>')
	for n, v in zip(counts, ms):
		out.append(f'<circle cx="{X(n):.1f}" cy="{Y(v):.1f}" r="3" fill="{colour}"/>')
	ly = top + 14 + 22 * k
	lx = W - right + 16
	out.append(f'<line x1="{lx}" y1="{ly - 4}" x2="{lx + 24}" y2="{ly - 4}" stroke="{colour}" stroke-width="2.5"{extra}/>')
	out.append(f'<text x="{lx + 30}" y="{ly}" fill="#222">{name}</text>')
out.append("</svg>")
print("\n".join(out))
