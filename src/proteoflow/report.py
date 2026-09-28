"""Rendu du rapport HTML client (gabarit Jinja2, figures intégrées en base64)."""
from __future__ import annotations

from pathlib import Path

import jinja2
import pandas as pd


def table_html(df: pd.DataFrame, index=False, status_col=None) -> str:
    html = df.to_html(index=index, float_format=lambda x: f"{x:.3g}", border=0)
    if status_col:
        for s in ("vert", "orange", "rouge"):
            html = html.replace(f"<td>{s}</td>", f'<td class="{s}">{s}</td>')
    return html


def render_report(ctx: dict, out_path) -> Path:
    env = jinja2.Environment(loader=jinja2.PackageLoader("proteoflow", "templates"), autoescape=False)
    out = Path(out_path)
    out.write_text(env.get_template("report.html.j2").render(**ctx), encoding="utf-8")
    return out
