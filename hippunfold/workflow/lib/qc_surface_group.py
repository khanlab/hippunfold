"""
Group summary of surface topology and quality: every subject's surface QC
results (see lib/qc_surface.py) in one page, for spotting subjects whose
surfaces are unusual, with links to each subject's report; and the same
numbers as TSV files.

Outliers are values far above the rest of the group for the same label
(above Q3 + 3 IQR, and above 0), computed separately for hipp and dentate
since their meshes differ in size.
"""

import csv
import html
import re

import numpy as np
from lib.qc import overall_status, verify
from lib.qc_report import SERIES, QCReport, status_chip
from lib.qc_surface_report import fmt_topology, self_intersecting

LABEL_ORDER = ("hipp", "dentate")

# per-surface metrics summed (count) or maxed over the midthickness, inner and
# outer surfaces
PLOT_METRICS = [
    ("defects", "Defects", "Connected clusters of defective faces", "count"),
    (
        "self_intersecting",
        "Self-intersecting faces",
        "Faces crossing another face, summed over midthickness, inner and outer",
        "count",
    ),
    (
        "sliver",
        "Sliver faces",
        "Faces with a min angle below the sliver threshold, summed over surfaces",
        "count",
    ),
    (
        "unfold_distorted_fraction",
        "Distorted fraction",
        "Fraction of faces whose area share changes > 4× when unfolded",
        "fraction",
    ),
    (
        "min_angle_p1",
        "Min angle, 1st pct (°)",
        "1st percentile of the triangle min angle of the midthickness; low is worse",
        "low",
    ),
    ("surface_area", "Area (mm²)", "Area of the midthickness surface", "both"),
]


def metric_value(result, name):
    m = result.metrics
    if name == "self_intersecting":
        return float(self_intersecting(result))
    if name == "sliver":
        return float(
            sum(v["value"] for k, v in m.items() if k.startswith("sliver_faces"))
        )
    v = m.get(name, {}).get("value")
    return float(v) if isinstance(v, (int, float)) and not isinstance(v, bool) else None


def outlier_limits(values, direction):
    """(low, high) limits outside which values are outliers (Q1/Q3 -/+ 3 IQR)"""
    values = np.asarray([v for v in values if v is not None], float)
    if len(values) < 4:
        return (-np.inf, np.inf)
    q1, q3 = np.percentile(values, [25, 75])
    iqr = q3 - q1
    low = q1 - 3 * iqr if direction in ("low", "both") else -np.inf
    high = q3 + 3 * iqr if direction in ("count", "fraction", "both") else np.inf
    return (low, high)


def is_outlier(value, limits, direction):
    if value is None:
        return False
    low, high = limits
    if direction in ("count", "fraction") and value <= 0:
        return False
    return value < low or value > high


def _anchor(text):
    return re.sub(r"[^a-z0-9]+", "-", text.lower()).strip("-")


def strip_plot(entries, name, title, desc, direction, labels, limits):
    """
    SVG strip plot of one metric: one row per label, one dot per surface,
    with a tooltip and a link to the subject's report. Outliers are ringed.
    """
    w, row_h, left, right, top, bottom = 300, 30, 58, 12, 6, 24
    h = top + row_h * len(labels) + bottom
    vals = [metric_value(e["result"], name) for e in entries]
    vals = [v for v in vals if v is not None]
    if not vals:
        return ""
    lo, hi = min(vals), max(vals)
    if direction in ("count", "fraction"):
        lo = 0.0
    if hi == lo:
        hi = lo + 1.0
    span = hi - lo

    def x(v):
        return left + (w - left - right) * (v - lo) / span

    parts = []
    # axis: baseline and 3 ticks
    base_y = top + row_h * len(labels)
    parts.append(
        f'<line x1="{left}" x2="{w - right}" y1="{base_y}" y2="{base_y}" '
        f'stroke="var(--grid)" stroke-width="1"/>'
    )
    for t in np.linspace(lo, hi, 3):
        tx = x(t)
        txt = f"{t:.0f}" if span >= 10 else f"{t:.3g}"
        parts.append(
            f'<line x1="{tx:.1f}" x2="{tx:.1f}" y1="{top}" y2="{base_y}" '
            f'stroke="var(--grid)" stroke-width="1" stroke-dasharray="2 3"/>'
            f'<text x="{tx:.1f}" y="{base_y + 16}" text-anchor="middle" '
            f'font-size="11" fill="var(--text-muted)">{txt}</text>'
        )
    rng = np.random.default_rng(0)
    for k, label in enumerate(labels):
        cy = top + row_h * k + row_h / 2
        color = f"var(--series-{k % len(SERIES) + 1})"
        parts.append(
            f'<text x="{left - 8}" y="{cy + 4:.1f}" text-anchor="end" font-size="12" '
            f'fill="var(--text-primary)">{html.escape(label)}</text>'
        )
        for e in entries:
            r = e["result"]
            if r.entities.get("label") != label:
                continue
            v = metric_value(r, name)
            if v is None:
                continue
            jitter = rng.uniform(-row_h * 0.28, row_h * 0.28)
            out = is_outlier(v, limits[(name, label)], direction)
            tip = html.escape(
                f"{e['subject']} hemi-{r.entities.get('hemi')} label-{label}: "
                f"{title} = {v:.4g}" + (" (outlier)" if out else "")
            )
            ring = (
                f'<circle cx="{x(v):.1f}" cy="{cy + jitter:.1f}" r="8" fill="none" '
                f'stroke="var(--text-primary)" stroke-width="1.5"/>'
                if out
                else ""
            )
            parts.append(
                f'<a href="{html.escape(e["href"])}"><g class="dot"><title>{tip}</title>'
                f"{ring}"
                f'<circle cx="{x(v):.1f}" cy="{cy + jitter:.1f}" r="4.5" fill="{color}" '
                f'fill-opacity="0.85" stroke="var(--surface-2)" stroke-width="2"/>'
                f'<circle cx="{x(v):.1f}" cy="{cy + jitter:.1f}" r="10" fill="transparent"/>'
                "</g></a>"
            )
    return (
        f'<div class="panel"><h4>{html.escape(title)}</h4>'
        f'<p class="muted" style="font-size:11px;margin:0 0 4px">{html.escape(desc)}</p>'
        f'<svg viewBox="0 0 {w} {h}" width="100%" role="img" '
        f'aria-label="{html.escape(title)} per surface">{"".join(parts)}</svg></div>'
    )


def check_bars(entries, labels):
    """SVG bar chart: surfaces failing each check, per label"""
    checks = list(dict.fromkeys(c["name"] for e in entries for c in e["result"].checks))
    counts = {
        (c, label): sum(
            1
            for e in entries
            if e["result"].entities.get("label") == label
            for chk in e["result"].checks
            if chk["name"] == c and not chk["passed"]
        )
        for c in checks
        for label in labels
    }
    totals = {
        label: sum(1 for e in entries if e["result"].entities.get("label") == label)
        for label in labels
    }
    bar_h, gap, left, w = 9, 2, 150, 520
    group_h = len(labels) * (bar_h + gap) + 10
    h = group_h * len(checks) + 24
    vmax = max([1] + list(totals.values()))
    parts = []
    for i, c in enumerate(checks):
        y0 = i * group_h
        parts.append(
            f'<text x="{left - 8}" y="{y0 + group_h / 2 + 2:.1f}" text-anchor="end" '
            f'font-size="12" fill="var(--text-primary)">{html.escape(c)}</text>'
        )
        for k, label in enumerate(labels):
            n = counts[(c, label)]
            bw = (w - left - 60) * n / vmax
            y = y0 + k * (bar_h + gap)
            tip = html.escape(f"{c}, {label}: {n} of {totals[label]} surfaces fail")
            parts.append(
                f"<g><title>{tip}</title>"
                f'<rect x="{left}" y="{y}" width="{w - left - 60}" height="{bar_h}" '
                'fill="transparent"/>'
                + (
                    f'<rect x="{left}" y="{y}" width="{max(bw, 0):.1f}" height="{bar_h}" '
                    f'rx="2" fill="var(--series-{k % len(SERIES) + 1})"/>'
                    if n
                    else ""
                )
                + f'<text x="{left + bw + 4:.1f}" y="{y + bar_h - 1}" font-size="10" '
                f'fill="var(--text-muted)">{n}</text></g>'
            )
    parts.append(
        f'<text x="{left}" y="{h - 6}" font-size="11" fill="var(--text-muted)">'
        "surfaces failing (of "
        + ", ".join(f"{totals[label]} {label}" for label in labels)
        + ")</text>"
    )
    return (
        f'<svg viewBox="0 0 {w} {h}" width="100%" style="max-width:{w}px" role="img" '
        f'aria-label="Surfaces failing each check">{"".join(parts)}</svg>'
    )


def legend_html(labels):
    return (
        '<div class="legend" style="display:flex;gap:16px;font-size:12px;margin:6px 0">'
        + "".join(
            f'<span><span style="display:inline-block;width:10px;height:10px;'
            f'border-radius:50%;background:var(--series-{k % len(SERIES) + 1});margin-right:5px">'
            f"</span>{html.escape(label)}</span>"
            for k, label in enumerate(labels)
        )
        + '<span><span style="display:inline-block;width:12px;height:12px;'
        "border-radius:50%;border:1.5px solid var(--text-primary);margin-right:5px;"
        'vertical-align:-2px"></span>outlier</span></div>'
    )


def build_group_report(
    entries,
    title="Group surface topology and quality",
    entities=None,
    description="",
    notes_html="",
):
    """
    QCReport over subjects. entries is a list of dicts with subject (e.g.
    'sub-01'), result (a QCResult of one hemi and label) and href (link to
    the subject's report, relative to the group report).
    """
    labels = sorted(
        dict.fromkeys(e["result"].entities.get("label") for e in entries),
        key=lambda label: (
            LABEL_ORDER.index(label) if label in LABEL_ORDER else 99,
            label,
        ),
    )
    results = [e["result"] for e in entries]
    limits = {}
    for name, _, _, direction in PLOT_METRICS:
        for label in labels:
            limits[(name, label)] = outlier_limits(
                [
                    metric_value(e["result"], name)
                    for e in entries
                    if e["result"].entities.get("label") == label
                ],
                direction,
            )

    report = QCReport(title, entities=entities, description=description)
    subjects = list(dict.fromkeys(e["subject"] for e in entries))
    by_status = {
        s: sum(
            1
            for subj in subjects
            if overall_status([e["result"] for e in entries if e["subject"] == subj])
            == s
        )
        for s in ("pass", "warn", "fail")
    }
    n_out = {
        subj: [
            title_
            for e in entries
            if e["subject"] == subj
            for name, title_, _, direction in PLOT_METRICS
            if is_outlier(
                metric_value(e["result"], name),
                limits[(name, e["result"].entities.get("label"))],
                direction,
            )
        ]
        for subj in subjects
    }
    tiles = [
        ("Overall", status_chip(overall_status(results))),
        ("Subjects", f'<span class="tile-value">{len(subjects)}</span>'),
        ("Surfaces", f'<span class="tile-value">{len(results)}</span>'),
        (
            "Subjects pass / warn / fail",
            (
                f'<span class="tile-value">{by_status["pass"]} / {by_status["warn"]} / '
                f"{by_status['fail']}</span>"
            ),
        ),
        (
            "Subjects with outliers",
            f'<span class="tile-value">{sum(1 for v in n_out.values() if v)}</span>',
        ),
    ]
    report.summary = (
        '<div class="tiles">'
        + "".join(
            f'<div class="tile"><span class="tile-label">{label}</span>{value}</div>'
            for label, value in tiles
        )
        + "</div>"
        + notes_html
    )

    # charts
    section = report.add_section("Overview")
    section.add_heading("Checks failed")
    section.add_html(legend_html(labels) + check_bars(entries, labels))
    section.add_heading("Metrics across subjects")
    section.add_html(
        '<p class="muted" style="font-size:12px">One dot per surface (each subject '
        "and hemisphere); hover for details, click to open the subject's report. "
        "Ringed: outliers for that label (beyond 3 IQR from the quartiles).</p>"
        + legend_html(labels)
        + '<div style="display:grid;gap:12px;'
        'grid-template-columns:repeat(auto-fill,minmax(340px,1fr))">'
        + "".join(
            strip_plot(entries, name, t, d, direction, labels, limits)
            for name, t, d, direction in PLOT_METRICS
        )
        + "</div>"
    )

    # table of every surface, worst first
    order = {"fail": 0, "warn": 1, "pass": 2}
    cols = [
        ("χ / g / b", fmt_topology),
        ("Defects", lambda r: r.metrics["defects"]["value"]),
        ("Self-int.", lambda r: int(metric_value(r, "self_intersecting"))),
        ("Slivers", lambda r: int(metric_value(r, "sliver"))),
        (
            "Distorted",
            lambda r: (
                "–"
                if metric_value(r, "unfold_distorted_fraction") is None
                else f"{metric_value(r, 'unfold_distorted_fraction'):.1%}"
            ),
        ),
        ("Min angle p1", lambda r: f"{metric_value(r, 'min_angle_p1'):.1f}°"),
    ]
    col_metric = {
        "Defects": "defects",
        "Self-int.": "self_intersecting",
        "Slivers": "sliver",
        "Distorted": "unfold_distorted_fraction",
        "Min angle p1": "min_angle_p1",
    }
    directions = {name: d for name, _, _, d in PLOT_METRICS}
    rows = ""
    for e in sorted(
        entries,
        key=lambda e: (
            order[e["result"].status],
            -e["result"].metrics["defects"]["value"],
            e["subject"],
        ),
    ):
        r = e["result"]
        label = r.entities.get("label")
        cells = ""
        for col, fn in cols:
            name = col_metric.get(col)
            out = name and is_outlier(
                metric_value(r, name), limits[(name, label)], directions[name]
            )
            style = ' style="font-weight:700;color:var(--critical)"' if out else ""
            mark = " ▲" if out else ""
            cells += f'<td class="num"{style}>{html.escape(str(fn(r)))}{mark}</td>'
        failed = ", ".join(c["name"] for c in r.checks if not c["passed"]) or "–"
        rows += (
            f'<tr><td><a href="{html.escape(e["href"])}">{html.escape(e["subject"])}</a>'
            f"</td><td>{html.escape(str(r.entities.get('hemi')))}</td>"
            f"<td>{html.escape(str(label))}</td><td>{status_chip(r.status)}</td>"
            f'{cells}<td class="muted" style="font-size:12px">{html.escape(failed)}</td></tr>'
        )
    head = "".join(f'<th class="num">{html.escape(c)}</th>' for c, _ in cols)
    table = report.add_section("All surfaces")
    table.add_html(
        '<p class="muted" style="font-size:12px">Worst first. ▲ marks an outlier for '
        "that label. Self-int. and Slivers are summed over the midthickness, inner and "
        "outer surfaces.</p>"
        '<div class="table-wrap"><table class="summary-table"><thead><tr>'
        f"<th>Subject</th><th>Hemi</th><th>Label</th><th>Status</th>{head}"
        f"<th>Failed checks</th></tr></thead><tbody>{rows}</tbody></table></div>"
    )

    flagged = {s: v for s, v in n_out.items() if v}
    if flagged:
        out = report.add_section("Subjects with outliers")
        out.add_html(
            "<ul>"
            + "".join(
                f'<li><a href="{html.escape(next(e["href"] for e in entries if e["subject"] == s))}">'
                f"{html.escape(s)}</a>: {html.escape(', '.join(dict.fromkeys(v)))}</li>"
                for s, v in flagged.items()
            )
            + "</ul>"
        )
    return report


def scalar_metrics(result):
    return {
        k: v["value"]
        for k, v in result.metrics.items()
        if isinstance(v["value"], (int, float, bool))
    }


def write_group_tsvs(entries, metrics_tsv, checks_tsv, extra=None):
    """
    Wide TSV of the scalar metrics (one row per surface) and long TSV of the
    checks. extra(entry) gives more leading columns for a row, e.g. density.
    """
    rows = []
    for e in entries:
        r = e["result"]
        rows.append(
            {
                "subject": e["subject"],
                **(extra(e) if extra else {}),
                **r.entities,
                "status": r.status,
                "failed_checks": ",".join(
                    c["name"] for c in r.checks if not c["passed"]
                ),
                **scalar_metrics(r),
            }
        )
    fields = list(dict.fromkeys(k for row in rows for k in row))
    with open(metrics_tsv, "w", newline="") as f:
        w = csv.DictWriter(f, fields, delimiter="\t", restval="n/a")
        w.writeheader()
        w.writerows(rows)

    check_rows = []
    for e in entries:
        for row in verify([e["result"]], warn_only=True):
            check_rows.append(
                {"subject": e["subject"], **(extra(e) if extra else {}), **row}
            )
    fields = list(dict.fromkeys(k for row in check_rows for k in row))
    with open(checks_tsv, "w", newline="") as f:
        w = csv.DictWriter(f, fields, delimiter="\t", restval="n/a")
        w.writeheader()
        w.writerows(check_rows)
