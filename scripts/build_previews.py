#!/usr/bin/env python3
import html
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / "methods.js"
WIDTH = 1200
HEIGHT = 760
YAW = -0.67
PITCH = -0.42


def load_data():
    text = DATA.read_text(encoding="utf-8")
    return json.loads(text.removeprefix("window.CORPUS_DATA = ").removesuffix(";\n"))


def build_standalone():
    page = (ROOT / "index.html").read_text(encoding="utf-8")
    styles = (ROOT / "styles.css").read_text(encoding="utf-8")
    methods = DATA.read_text(encoding="utf-8")
    app = (ROOT / "app.js").read_text(encoding="utf-8")
    page = page.replace('  <link rel="stylesheet" href="styles.css">', f"  <style>\n{styles}\n  </style>")
    page = page.replace('  <script src="data/methods.js" defer></script>\n', "")
    page = page.replace('  <script src="app.js" defer></script>\n', "")
    page = page.replace("</body>", f"  <script>\n{methods}\n  </script>\n  <script>\n{app}\n  </script>\n</body>")
    output = ROOT / "method-atlas.html"
    output.write_text(page, encoding="utf-8")
    return output


def positions(methods):
    groups = {}
    for index, method in enumerate(methods):
        key = (method["x"], method["y"], method["z"])
        groups.setdefault(key, []).append(index)
    result = [None] * len(methods)
    for indices in groups.values():
        for local_index, index in enumerate(indices):
            method = methods[index]
            if len(indices) == 1:
                result[index] = (method["x"], method["y"], method["z"])
                continue
            angle = local_index * 2.399963 + 0.35
            radius = 0.23 * math.sqrt((local_index + 0.5) / len(indices))
            result[index] = (
                method["x"] + math.cos(angle) * radius,
                method["y"] + math.sin(angle) * radius,
                method["z"] + ((local_index % 3) - 1) * 0.1,
            )
    return result


def project(point):
    x, y, z = point
    rotated_x = x * math.cos(YAW) - z * math.sin(YAW)
    rotated_z = x * math.sin(YAW) + z * math.cos(YAW)
    rotated_y = y * math.cos(PITCH) - rotated_z * math.sin(PITCH)
    depth = y * math.sin(PITCH) + rotated_z * math.cos(PITCH)
    perspective = 5.2 / (5.2 + depth)
    scale = min(WIDTH / 4.9, HEIGHT / 4.6) * perspective
    return WIDTH / 2 + rotated_x * scale, HEIGHT * 0.5 - rotated_y * scale, depth, perspective


def line(start, end, color="#294139", width=1):
    x1, y1, _, _ = project(start)
    x2, y2, _, _ = project(end)
    return f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" y2="{y2:.2f}" stroke="{color}" stroke-width="{width}" />'


def text(value, point, dx=0, dy=0, anchor="middle", css_class="axis-label"):
    x, y, _, _ = project(point)
    width = len(value) * (7.2 if css_class == "axis-label" else 6.5)
    if anchor == "middle":
        x = min(max(x + dx, width / 2 + 12), WIDTH - width / 2 - 12)
    elif anchor == "end":
        x = min(max(x + dx, width + 12), WIDTH - 12)
    else:
        x = min(max(x + dx, 12), WIDTH - width - 12)
    y = min(max(y + dy, 20), HEIGHT - 14)
    return f'<text x="{x:.2f}" y="{y:.2f}" text-anchor="{anchor}" class="{css_class}">{html.escape(value)}</text>'


def overlaps(a, b):
    return a[0] < b[0] + b[2] and a[0] + a[2] > b[0] and a[1] < b[1] + b[3] and a[1] + a[3] > b[1]


def build_svg(methods):
    parts = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1200" height="760" viewBox="0 0 1200 760" role="img" aria-labelledby="atlas-title atlas-description">',
        '<title id="atlas-title">Tensor4All three-dimensional method atlas</title>',
        '<desc id="atlas-description">Twenty method corpora arranged by relativity, periodicity, and ERI factorization. Teal circles or diamonds are periodic methods; amber shapes are molecular methods. Diamonds represent non-factored ERIs and circles represent factored ERIs.</desc>',
        '<defs><radialGradient id="background" cx="50%" cy="44%" r="72%"><stop offset="0" stop-color="#14251f"/><stop offset="1" stop-color="#07110f"/></radialGradient></defs>',
        '<rect width="1200" height="760" fill="url(#background)" />',
        '<style>.heading{font:700 25px system-ui,sans-serif;fill:#eef7f2;letter-spacing:-.4px}.subheading{font:12px ui-monospace,monospace;fill:#93a9a0;letter-spacing:1.5px}.axis-label{font:12px ui-monospace,monospace;fill:#a2b8ae}.axis-title{font:11px ui-monospace,monospace;fill:#77e6c3;letter-spacing:1px}.method-label{font:12px system-ui,sans-serif;fill:#d5e3dc}.legend{font:12px system-ui,sans-serif;fill:#bfd3ca}</style>',
        '<text x="36" y="43" class="heading">Tensor4All · 3D method atlas</text>',
        '<text x="36" y="67" class="subheading">20 METHODS · 340 CASES · 6 OCCUPIED REGIONS</text>',
        '<circle cx="906" cy="39" r="6" fill="#54d8d0"/><text x="919" y="44" class="legend">Periodic</text>',
        '<circle cx="1000" cy="39" r="6" fill="#f3bd63"/><text x="1013" y="44" class="legend">Molecular</text>',
        '<path d="M1100 33 L1106 39 L1100 45 L1094 39 Z" fill="none" stroke="#eef7f2" stroke-width="1.5"/><text x="1113" y="44" class="legend">Non-factored</text>',
    ]
    bound = 1.27
    corners = [
        (-bound, -bound, -bound), (bound, -bound, -bound),
        (bound, bound, -bound), (-bound, bound, -bound),
        (-bound, -bound, bound), (bound, -bound, bound),
        (bound, bound, bound), (-bound, bound, bound),
    ]
    edges = [(0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6), (6, 7), (7, 4), (0, 4), (1, 5), (2, 6), (3, 7)]
    for a, b in edges:
        parts.append(line(corners[a], corners[b]))
    parts.extend([
        line((-bound, -1.36, -1.36), (bound, -1.36, -1.36), "#77e6c3", 1.4),
        line((-1.36, -bound, -1.36), (-1.36, bound, -1.36), "#77e6c3", 1.4),
        line((1.36, -1.36, -bound), (1.36, -1.36, bound), "#77e6c3", 1.4),
        text("Non-relativistic", (-1.08, -1.39, -1.39), dy=22),
        text("Relativistic", (1.08, -1.39, -1.39), dy=22),
        text("RELATIVITY", (0, -1.39, -1.39), dy=42, css_class="axis-title"),
        text("Molecular", (-1.39, -1.08, -1.39), dx=-15, anchor="end"),
        text("Periodic (PBC)", (-1.39, 1.08, -1.39), dx=-15, anchor="end"),
        text("PERIODICITY", (-1.39, 0, -1.39), dx=-25, anchor="end", css_class="axis-title"),
        text("Non-factored ERIs", (1.39, -1.39, -1.08), dx=18, dy=14, anchor="start"),
        text("Factored ERIs", (1.39, -1.39, 1.08), dx=18, dy=14, anchor="start"),
        text("ERI FACTORIZATION", (1.39, -1.39, 0), dx=24, dy=-10, anchor="start", css_class="axis-title"),
    ])

    method_positions = positions(methods)
    points = []
    for index, method in enumerate(methods):
        x, y, depth, perspective = project(method_positions[index])
        radius = (6 + math.sqrt(method["cases"]) * 1.05) * perspective
        points.append({"index": index, "x": x, "y": y, "depth": depth, "radius": radius})
    for point in sorted(points, key=lambda item: item["depth"], reverse=True):
        method = methods[point["index"]]
        color = "#54d8d0" if method["periodicity"] == "periodic" else "#f3bd63"
        title = html.escape(f'{method["method"]}: {method["cases"]} cases; {method["relativityLabel"]}; {method["periodicityLabel"]}; {method["eriLabel"]}')
        if method["eri"] == "non-factored":
            x, y, r = point["x"], point["y"], point["radius"]
            parts.append(f'<path d="M{x:.2f} {y-r:.2f} L{x+r:.2f} {y:.2f} L{x:.2f} {y+r:.2f} L{x-r:.2f} {y:.2f} Z" fill="{color}" stroke="#07110f" stroke-width="1.3"><title>{title}</title></path>')
        else:
            parts.append(f'<circle cx="{point["x"]:.2f}" cy="{point["y"]:.2f}" r="{point["radius"]:.2f}" fill="{color}" stroke="#07110f" stroke-width="1.3"><title>{title}</title></circle>')

    occupied = []
    for point in sorted(points, key=lambda item: item["depth"]):
        method = methods[point["index"]]
        label = method["method"]
        label_width = len(label) * 6.5
        r = point["radius"]
        candidates = [
            (r + 8, -5), (-label_width - r - 8, -5),
            (r + 8, -r - 15), (-label_width - r - 8, -r - 15),
            (r + 8, r + 12), (-label_width - r - 8, r + 12),
            (-label_width / 2, -r - 20), (-label_width / 2, r + 17),
        ]
        for dx, dy in candidates:
            rect = (point["x"] + dx - 3, point["y"] + dy - 10, label_width + 6, 18)
            inside = rect[0] > 8 and rect[0] + rect[2] < WIDTH - 8 and rect[1] > 82 and rect[1] + rect[3] < HEIGHT - 8
            if inside and not any(overlaps(rect, other) for other in occupied):
                occupied.append(rect)
                label_x = point["x"] + dx
                label_y = point["y"] + dy
                connector_x = label_x + (label_width if dx < 0 else 0)
                parts.append(f'<line x1="{point["x"]:.2f}" y1="{point["y"]:.2f}" x2="{connector_x:.2f}" y2="{label_y:.2f}" stroke="#51675e" stroke-width=".6" />')
                parts.append(f'<text x="{label_x:.2f}" y="{label_y:.2f}" class="method-label">{html.escape(label)}</text>')
                break
    parts.append("</svg>")
    output = ROOT / "assets" / "method-atlas.svg"
    output.write_text("\n".join(parts) + "\n", encoding="utf-8")
    return output


def main():
    data = load_data()
    standalone = build_standalone()
    svg = build_svg(data["methods"])
    print(f"Wrote self-contained viewer: {standalone.name}")
    print(f"Wrote vector preview: {svg.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
