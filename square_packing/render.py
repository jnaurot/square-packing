"""Minimal SVG rendering of a packing (no dependencies)."""
from __future__ import annotations

import math
from pathlib import Path
from typing import Sequence


def svg_text(s: float, squares: Sequence[Sequence[float]], size: int = 900,
             margin: float = 24.0, title: str = "") -> str:
    span = size - 2.0 * margin
    scale = span / s
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{size}" height="{size}" '
        f'viewBox="0 0 {size} {size}">',
        f'<rect width="{size}" height="{size}" fill="#ffffff"/>',
    ]
    if title:
        parts.append(f'<text x="{margin}" y="{margin * 0.65}" font-family="sans-serif" '
                     f'font-size="15" fill="#222">{title}</text>')
    ox, oy = margin, margin + (0 if not title else 6)

    def px(x: float) -> float:
        return ox + x * scale

    def py(y: float) -> float:
        return oy + (s - y) * scale

    parts.append(
        f'<rect x="{px(0):.3f}" y="{py(s):.3f}" width="{s * scale:.3f}" height="{s * scale:.3f}" '
        f'fill="#f6f7f9" stroke="#111" stroke-width="1.5"/>'
    )
    for x, y, t in squares:
        c, sn = math.cos(t), math.sin(t)
        ex, ey = 0.5 * c, 0.5 * sn
        fx, fy = -0.5 * sn, 0.5 * c
        pts = []
        for dx, dy in ((ex + fx, ey + fy), (-ex + fx, -ey + fy), (-ex - fx, -ey - fy), (ex - fx, ey - fy)):
            pts.append(f"{px(x + dx):.3f},{py(y + dy):.3f}")
        parts.append(
            f'<polygon points="{" ".join(pts)}" fill="#8fb8e8" fill-opacity="0.72" '
            f'stroke="#1f3b5c" stroke-width="0.7"/>'
        )
    parts.append("</svg>")
    return "\n".join(parts) + "\n"


def save_svg(path: str | Path, s: float, squares: Sequence[Sequence[float]],
             size: int = 900, title: str = "") -> None:
    Path(path).write_text(svg_text(s, squares, size=size, title=title), encoding="utf-8")
