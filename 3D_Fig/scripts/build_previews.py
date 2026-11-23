#!/usr/bin/env python3
import html
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SITE = ROOT
DATA = ROOT / "data" / "methods.js"
WIDTH = 1200
HEIGHT = 760
YAW = -0.67
PITCH = -0.42


def load_data():
    text = DATA.read_text(encoding="utf-8")
    return json.loads(text.removeprefix("window.CORPUS_DATA = ").removesuffix(";\n"))


def build_standalone():
    page = (SITE / "index.html").read_text(encoding="utf-8")
    styles = (SITE / "styles.css").read_text(encoding="utf-8")
    methods = DATA.read_text(encoding="utf-8")
    app = (SITE / "app.js").read_text(encoding="utf-8")
    page = page.replace('  <link rel="stylesheet" href="styles.css">', f"  <style>\n{styles}\n  </style>")
    page = page.replace('  <script src="data/methods.js" defer></script>\n', "")
    page = page.replace('  <script src="app.js" defer></script>\n', "")
    page = page.replace("</body>", f"  <script>\n{methods}\n  </script>\n  <script>\n{app}\n  </script>\n</body>")
    output = SITE / "method-atlas.html"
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


def line(start, end, color="#65786e", width=1.8):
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


def build_svg(data):
    methods = data["methods"]
    method_count = data.get("methodCount", len(methods))
    case_count = data.get("caseCount", sum(int(m["cases"]) for m in methods))
    region_count = data.get("occupiedCellCount", len({(m["x"], m["y"], m["z"]) for m in methods}))
    parts = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1200" height="760" viewBox="0 0 1200 760" role="img" aria-labelledby="atlas-title atlas-description">',
        '<title id="atlas-title">tcontract-rs three-dimensional method atlas</title>',
        f'<desc id="atlas-description">{len(methods)} method corpora arranged by relativity, periodicity, and ERI factorization. Blue shapes use real f64 orbitals; orange shapes use complex c64 orbitals. Diamonds represent non-factored ERIs and circles represent factored ERIs. Method names include restricted r, periodic k, and factorization route labels.</desc>',
        '<rect width="1200" height="760" fill="#ffffff" />',
        '<style>.heading{font:700 25px system-ui,sans-serif;fill:#15221c;letter-spacing:-.4px}.subheading{font:12px ui-monospace,monospace;fill:#53665d;letter-spacing:1.5px}.axis-label{font:12px ui-monospace,monospace;fill:#3f5148}.axis-title{font:600 11px ui-monospace,monospace;fill:#08775a;letter-spacing:1px}.method-label{font:12px system-ui,sans-serif;fill:#25352d}.legend{font:12px system-ui,sans-serif;fill:#3f554a}</style>',
        '<text x="36" y="43" class="heading">tcontract-rs · 3D method atlas</text>',
        f'<text x="36" y="67" class="subheading">{method_count} METHODS · {case_count} CASES · {region_count} OCCUPIED REGIONS</text>',
        '<circle cx="790" cy="39" r="6" fill="#2563eb"/><text x="803" y="44" class="legend">Real orbitals (f64)</text>',
        '<circle cx="930" cy="39" r="6" fill="#d97706"/><text x="943" y="44" class="legend">Complex orbitals (c64)</text>',
        '<path d="M1090 33 L1096 39 L1090 45 L1084 39 Z" fill="none" stroke="#15221c" stroke-width="1.8"/><text x="1103" y="44" class="legend">Non-factored</text>',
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
        line((-bound, -1.36, -1.36), (bound, -1.36, -1.36), "#08775a", 2.6),
        line((-1.36, -bound, -1.36), (-1.36, bound, -1.36), "#08775a", 2.6),
        line((1.36, -1.36, -bound), (1.36, -1.36, bound), "#08775a", 2.6),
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
        color = "#d97706" if method["dtype"] == "c64" else "#2563eb"
        title = html.escape(f'{method["displayName"]}: {method["cases"]} cases; {method["orbitalLabel"]}; {method["relativityLabel"]}; {method["periodicityLabel"]}; {method["eriLabel"]}')
        if method["eri"] == "non-factored":
            x, y, r = point["x"], point["y"], point["radius"]
            parts.append(f'<path d="M{x:.2f} {y-r:.2f} L{x+r:.2f} {y:.2f} L{x:.2f} {y+r:.2f} L{x-r:.2f} {y:.2f} Z" fill="{color}" stroke="#ffffff" stroke-width="1.5"><title>{title}</title></path>')
        else:
            parts.append(f'<circle cx="{point["x"]:.2f}" cy="{point["y"]:.2f}" r="{point["radius"]:.2f}" fill="{color}" stroke="#ffffff" stroke-width="1.5"><title>{title}</title></circle>')

    occupied = []
    for point in sorted(points, key=lambda item: item["depth"]):
        method = methods[point["index"]]
        label = method["displayName"]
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
                parts.append(f'<line x1="{point["x"]:.2f}" y1="{point["y"]:.2f}" x2="{connector_x:.2f}" y2="{label_y:.2f}" stroke="#65786e" stroke-width=".9" />')
                parts.append(f'<text x="{label_x:.2f}" y="{label_y:.2f}" class="method-label">{html.escape(label)}</text>')
                break
    parts.append("</svg>")
    output = ROOT / "assets" / "method-atlas.svg"
    output.write_text("\n".join(parts) + "\n", encoding="utf-8")
    return output


def main():
    data = load_data()
    standalone = build_standalone()
    svg = build_svg(data)
    print(f"Wrote self-contained viewer: {standalone.name}")
    print(f"Wrote vector preview: {svg.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
