"""Single-file, offline HTML report for SideroScope annotations. User-supplied text is always escaped."""
from __future__ import annotations

from html import escape
from math import ceil
from statistics import fmean, median

METRICS = {"D": "ΔD", "Hs": "ΔH synthesis", "Hu": "ΔH uptake", "L": "ΔL", "overlap": "ΔOverlap"}
STATUS = ("unique", "ambiguous", "graph_only", "excluded", "unmatched")
ACTIVE_ROLES = {"biosynthesis", "modification", "export", "specific_uptake"}


def text(value) -> str:
    return escape(str(value), quote=True) if value not in ("", None) else "—"


def signed(v, digits: int = 3) -> str:
    if v is None:
        return "NA"
    return (f"{v:+.{digits}f}" if v != 0 else f"{v:.{digits}f}").replace("-", "−")


def metric(label: str, value: str, detail: str) -> str:
    return f'<div class="metric"><small>{label}</small><strong>{value}</strong><span>{detail}</span></div>'


def section(identifier: str, name: str, detail: str, body: str) -> str:
    return (
        f'<section id="{identifier}"><div class="section-head"><div><h2>{name}</h2><p>{detail}</p>'
        f"</div></div>{body}</section>"
    )


def genomes_section(info: dict, tables: dict) -> str:
    gsum = info["summary"]["genomes"]
    tiers = ", ".join(gsum["inference_tiers"])
    dbs = ", ".join(gsum["databases_used"])
    detail = (
        f'{gsum["genomes"]:,} inputs · {gsum["total_cds"]:,} CDS/proteins evaluated · '
        f'tier <code>{text(tiers)}</code> · database <code>{text(dbs)}</code> · '
        '<a href="qc.tsv" download>QC ↘</a> &nbsp; '
        '<a href="genes.tsv" download>Genes ↘</a> &nbsp; '
        '<a href="clusters.tsv" download>Clusters ↘</a> &nbsp; '
        '<a href="compounds.tsv" download>Compounds ↘</a> &nbsp; '
        '<a href="systems.tsv" download>Systems ↘</a> &nbsp; '
        '<a href="siderophore_genes.faa" download>FASTA ↘</a> &nbsp; '
        '<a href="siderophore_genes.gff3" download>GFF3 ↘</a>'
    )
    cards = "".join([
        metric("Inputs", f'{gsum["genomes"]:,}', f'{gsum["positive_genomes"]:,} positive'),
        metric("Siderophore genes", f'{gsum["siderophore_genes"]:,}', f'of {gsum["total_cds"]:,} CDS'),
        metric("Gene clusters", f'{gsum["clusters"]:,}', f'{gsum["truncated_clusters"]:,} edge-truncated'),
        metric("Predicted compounds", f'{gsum["compounds"]:,}', f'{gsum["distinct_compounds"]:,} distinct structures'),
    ])

    qc_rows = []
    roles_by_g: dict[str, list[dict]] = {}
    for r in tables.get("systems", []):
        if r["corrected_role"] != "absent" or r["naive_role"] != "absent":
            roles_by_g.setdefault(r["genome_id"], []).append(r)
    for q in tables["qc"]:
        gid = q["genome_id"]
        calls = roles_by_g.get(gid, [])
        if calls:
            call_badges = " ".join(
                f'<span class="tag {"ambiguous" if "unknown" in c["corrected_role"] else "unique"}">'
                f'{text(c["family"])}: {text(c["corrected_role"])}</span>'
                for c in calls[:6]
            )
        else:
            call_badges = f'<span class="tag">{text(q["status"])}</span>'
        n50_s = f'{q["n50_bp"]:,} bp' if q["n50_bp"] else "protein-only"
        qc_rows.append(
            f'<tr><td><b>{text(gid)}</b><small>{text(q["input_name"])}</small></td>'
            f'<td><code>{n50_s}</code><small>{q["n_contigs"]:,} contigs · {q["estimated_completeness"]:.0%} comp.</small></td>'
            f'<td>{q["n_siderophore_genes"]:,} / {q["n_cds"]:,}</td>'
            f'<td>{q["n_clusters"]:,}</td>'
            f'<td>{q["n_compounds"]:,}</td>'
            f'<td>{call_badges}</td></tr>'
        )
    qc_table = (
        '<article><div class="panel-head"><h3>Input QC &amp; calibrated organism roles</h3>'
        '<a href="systems.tsv" download>Systems ↘</a></div>'
        '<div class="scroll"><table><thead><tr><th>Input ID</th><th>Assembly N50 / completeness</th>'
        '<th>Active / CDS</th><th>Clusters</th><th>Compounds</th><th>Calibrated system roles (M3+)</th></tr></thead>'
        f'<tbody>{"".join(qc_rows)}</tbody></table></div></article>'
    )

    clusters_list = tables.get("clusters", [])
    if clusters_list:
        l_rows = []
        for lp in clusters_list[:200]:
            comp = lp["completeness"]
            cls_tag = "unique" if comp == "complete" else ("ambiguous" if "truncated" in comp or "fragment" in comp else "")
            coord = (
                "unpositioned protein"
                if str(lp["contig_id"]).startswith("ISOLATED_")
                else f'{text(lp["contig_id"])}:{lp["start"]:,}..{lp["end"]:,}'
            )
            cmp_label = text(lp.get("predicted_compound_name"))
            cmp_id = lp.get("predicted_compound_id")
            cmp_cell = f'<b>{cmp_label}</b>' + (f'<small><code>{text(cmp_id)}</code></small>' if cmp_id else "")
            l_rows.append(
                f'<tr><td><b>{text(lp["locus_id"])}</b><small>{text(lp["genome_id"])}</small></td>'
                f'<td><code>{coord}</code></td>'
                f'<td>{text(lp["system_class"])}</td>'
                f'<td><b>{text(lp["predicted_family"])}</b><small>conf {lp["family_confidence"]:.2f}</small></td>'
                f'<td>{cmp_cell}</td>'
                f'<td><span class="tag {cls_tag}">{text(comp.replace("_", " "))}</span></td>'
                f'<td>{lp["n_biosynthesis"]}/{lp["n_modification"]}/{lp["n_export"]}/{lp["n_specific_uptake"]}</td></tr>'
            )
        clusters_block = (
            '<article style="margin-top:16px"><div class="panel-head"><h3>Siderophore gene clusters &amp; uptake loci</h3>'
            '<a href="clusters.tsv" download>Clusters ↘</a></div>'
            '<div class="scroll"><table><thead><tr><th>Cluster ID</th><th>Coordinates</th><th>Class</th>'
            '<th>Family</th><th>Candidate compound</th><th>Completeness</th><th>Syn/Mod/Exp/Upt</th></tr></thead>'
            f'<tbody>{"".join(l_rows)}</tbody></table></div></article>'
        )
    else:
        clusters_block = ""

    return section("genomes", "Genomes & gene clusters", detail, f'<div class="metrics">{cards}</div>{qc_table}{clusters_block}')


def compounds_section(rows: list[dict]) -> str:
    detail = f'{len(rows):,} predicted organism × compound associations · <a href="compounds.tsv" download>Compounds ↘</a>'
    if not rows:
        body = '<article><p class="detail">No active siderophore systems or candidate compounds detected in the supplied inputs.</p></article>'
        return section("compounds", "Predicted siderophore compounds", detail, body)

    body_rows = []
    for r in rows[:300]:
        act = str(r["biological_activity"])
        tag_cls = "unique" if "biosynthesis" in act and "uncertain" not in act else "ambiguous"
        mw = f'{float(r["average_mass"]):.2f} Da' if r["average_mass"] not in ("", None) else "—"
        body_rows.append(
            f'<tr><td><b>{text(r["genome_id"])}</b><small>{text(r["cluster_ids"])}</small></td>'
            f'<td><b>{text(r["compound_name"])}</b><small><code>{text(r["compound_id"])}</code> · {text(r["family"])}</small></td>'
            f'<td><span class="tag {tag_cls}">{text(act.replace("_", " "))}</span></td>'
            f'<td>{text(r["chelator_class"])}<small>{text(r["biosynthetic_route"])}</small></td>'
            f'<td><code>{text(r["molecular_formula"])}</code><small>{mw}</small></td>'
            f'<td><code>{text(r["inchikey"])}</code></td>'
            f'<td><code>{text(r["supporting_genes"])}</code></td></tr>'
        )
    table = (
        '<article><div class="scroll"><table id="compounds-tbl"><thead><tr>'
        '<th>Input / Cluster</th><th>Compound / SideroDB ID</th><th>Predicted activity</th>'
        '<th>Chelator / Route</th><th>Formula / Mass</th><th>InChIKey</th><th>Supporting genes</th>'
        f'</tr></thead><tbody>{"".join(body_rows)}</tbody></table></div>'
        '<p class="detail">Canonical structures and molecular descriptors map to SideroDB v2. '
        'Pass <code>--all-congeners</code> to expand all curated family congeners.</p></article>'
    )
    return section("compounds", "Predicted siderophore compounds", detail, table)


def genes_section(rows: list[dict]) -> str:
    active = [r for r in rows if r["predicted_role"] in ACTIVE_ROLES]
    detail = (
        f'{len(active):,} active siderophore genes shown · '
        '<a href="genes.tsv" download>All genes TSV ↘</a> &nbsp; '
        '<a href="siderophore_genes.faa" download>Protein FASTA ↘</a>'
    )
    if not active:
        body = '<article><p class="detail">No active siderophore genes passed the confidence threshold.</p></article>'
        return section("genes", "Siderophore genes", detail, body)

    g_rows = []
    for g in active[:400]:
        strand = "−" if int(g.get("strand") or 1) < 0 else "+"
        coord = (
            "protein-only"
            if str(g["contig_id"]).startswith("ISOLATED_")
            else f'{text(g["contig_id"])}:{g["start"]:,}..{g["end"]:,} ({strand})'
        )
        ref = (
            f'<code>{text(g["ref_protein_id"])}</code> ({float(g["ref_identity"]):.0%})'
            if g.get("ref_protein_id")
            else "—"
        )
        g_rows.append(
            f'<tr><td><b>{text(g["gene_id"])}</b><small>{text(g["genome_id"])} · {text(g.get("locus_id"))}</small></td>'
            f'<td><b>{text(g.get("gene_name"))}</b><small>{text(g.get("product"))}</small></td>'
            f'<td><span class="tag unique">{text(g["predicted_role"])}</span></td>'
            f'<td><b>{text(g["predicted_family"])}</b><small>conf {g["role_confidence"]:.2f}</small></td>'
            f'<td><code>{coord}</code><small>{g["aa_length"]:,} aa · Fur {g["fur_box_score"]:.2f}</small></td>'
            f'<td>{ref}</td></tr>'
        )
    table = (
        '<article><div class="scroll"><table><thead><tr>'
        '<th>Gene ID / Cluster</th><th>Symbol / Product</th><th>Role</th>'
        '<th>Family / Conf.</th><th>Location / Fur-box</th><th>SideroDB match</th>'
        f'</tr></thead><tbody>{"".join(g_rows)}</tbody></table></div></article>'
    )
    return section("genes", "Siderophore genes", detail, table)


def paired_chart(rows: list[dict], field: str) -> str:
    valid = sorted((r for r in rows if r[field] is not None), key=lambda r: r[field])
    if not valid:
        return '<p class="note">No pair has a jointly eligible system. Pair metrics are undefined.</p>'
    n = len(valid)
    values = [p[field] for p in valid]
    mean = fmean(values)
    span = max(0.02, ceil(max(abs(v) for v in values) * 5) / 5)
    mid, height, width = 143, 119, 666

    def y(v):
        return mid - v * height / span

    parts = [
        f'<svg viewBox="0 0 742 303" class="plot" role="img" aria-label="Ranked {METRICS[field]} for '
        f'{n} evaluable pairs. Mean {signed(mean)}."><title>{METRICS[field]} by rank</title>'
    ]
    for j in range(-2, 3):
        val = span * j / 2
        pos = y(val)
        parts.append(
            f'<line x1="55" x2="724" y1="{pos:.2f}" y2="{pos:.2f}" class="{"axis" if j == 0 else "grid"}"/>'
            f'<text x="43" y="{pos + 4:.2f}" text-anchor="end">{signed(val, 2)}</text>'
        )
    ranks = range(n) if n <= 220 else [round(i * (n - 1) / 219) for i in range(220)]
    unit = width / len(ranks)
    for i, rank in enumerate(ranks):
        v = values[rank]
        x = 56 + (i + 0.5) * unit
        label = f'{text(valid[rank]["pair_id"])} · {METRICS[field]} {signed(v)}'
        parts.append(
            f'<g class="mark {"neg" if v < 0 else "pos"}"><title>{label}</title>'
            f'<rect x="{x - unit / 2:.2f}" y="21" width="{unit:.2f}" height="244" fill="transparent"/>'
            f'<path d="M{x:.2f} {mid}V{y(v):.2f}" stroke-width="{min(8, unit * 0.58):.2f}"/>'
            f'<circle cx="{x:.2f}" cy="{y(v):.2f}" r="{min(4, unit * 0.37):.2f}"/></g>'
        )
    parts.append(f'<path d="M55 {y(mean):.2f}H724" class="mean"/>')
    if n > 1:
        parts.append(f'<text x="56" y="289">1</text><text x="722" y="289" text-anchor="end">{n:,}</text>')
    parts.append('<text x="390" y="289" text-anchor="middle">Pair rank</text></svg>')
    below = sum(v < 0 for v in values)
    parts.append(
        f'<div class="legend"><span><i class="neg"></i>{below:,} below zero</span>'
        f'<span><i class="pos"></i>{n - below:,} at or above</span><span><i class="dash"></i>'
        f'Mean {signed(mean)}</span><span>Median {signed(median(values))}</span></div>'
    )
    return "".join(parts)


def paired_panel(rows: list[dict]) -> str:
    buttons = "".join(
        f'<button type="button" aria-pressed="{str(k == "D").lower()}" data-key="{k}" '
        f'aria-controls="plot-{k}">{label}</button>'
        for k, label in METRICS.items()
    )
    panels = "".join(
        f'<div id="plot-{k}" class="chart" {"" if k == "D" else "hidden"}>{paired_chart(rows, k)}</div>'
        for k in METRICS
    )
    return (
        '<article><div class="panel-head"><h3>Paired differences</h3>'
        '<a href="pairs.tsv" download>Pairs ↘</a></div><div class="switch" role="group" aria-label="Metric">'
        f"{buttons}</div>{panels}</article>"
    )


def system_panel(systems: list[dict], paired: bool, first: str, second: str) -> str:
    labels = (
        (("both", "Both"), ("first_only", first + " only"), ("second_only", second + " only"), ("neither", "Neither"))
        if paired
        else (("eligible", "Eligible"), ("missing", "Undefined"))
    )
    rows = []
    for row in systems[:24]:
        flags = {**row, "missing": row["total"] - row["eligible"]}
        total = max(1, sum(flags[k] for k, _ in labels))
        parts = "".join(f'<span class="{k}" style="width:{100 * flags[k] / total:.5f}%"></span>' for k, _ in labels)
        tooltip = " · ".join(f"{title} {flags[k]:,}" for k, title in labels)
        rows.append(
            f'<div class="sys" title="{tooltip}"><code>{text(row["system"])}</code>'
            f'<div class="stack" role="img" aria-label="{tooltip}">{parts}</div>'
            f"<b>{flags[labels[0][0]]:,}</b></div>"
        )
    legend = "".join(f'<span><i class="{k}"></i>{title}</span>' for k, title in labels)
    caption = "Pairs with both roles measurable at both sites" if paired else "Samples with both roles measurable"
    return (
        '<article><div class="panel-head"><h3>System coverage</h3>'
        f'<a href="community_systems.tsv" download>Coverage ↘</a></div><p>{caption}</p><div class="systems">'
        f'<div class="sys labels"><span>System</span><span>Share of {"pairs" if paired else "samples"}</span>'
        f'<span>{labels[0][1]}</span></div>{"".join(rows)}</div>'
        f'<div class="legend">{legend}</div></article>'
    )


def community(info: dict, tables: dict) -> str:
    summary = info["summary"]
    c = summary["community"]
    params = info["parameters"]
    first, second = "First", "Second"
    paired = "pairs" in tables
    coverage = system_panel(tables["community_systems"], paired, first, second)
    if paired:
        p = summary["pairs"]
        values = [
            metric("Mean ΔD", signed(p["mean_D"]), f"{first} − {second.lower()}"),
            metric("Evaluable pairs", f'{p["eligible"]:,}<em> / {p["pairs"]:,}</em>', "≥1 shared system"),
            metric("One shared system", f'{p["single_system"]:,}', "Single-system pairs"),
            metric(
                "Median mapped abundance",
                f'{p["median_first_matched"]:.1%}<em> / </em>{p["median_second_matched"]:.1%}',
                f"{first} / {second}",
            ),
        ]
        plots = f'<div class="twocol">{paired_panel(tables["pairs"])}{coverage}</div>'
    else:
        values = [
            metric("Samples", f'{c["samples"]:,}', "Supplied profiles"),
            metric("Systems", f'{c["systems"]:,}', "Evaluated systems"),
            metric("Eligible", f'{c["eligible"]:,}<em> / {c["total"]:,}</em>', "Sample × system rows"),
            metric("Median mapped abundance", f'{c["median_matched"]:.1%}', f'{c["no_match"]:,} unmatched samples'),
        ]
        plots = coverage
    method = (
        "<strong>Division-of-labor index D</strong> &nbsp; D = H<sub>uptake</sub> − H<sub>synthesis</sub>, where "
        "H = 1 − Σp² and p is each species’ share of role potential. Positive D indicates more dispersed uptake potential."
    )
    detail = (
        f'{c["samples"]:,} samples · {c["systems"]:,} systems · minimum weight {params["min_score"]:g} · '
        f'minimum contribution {params["min_contribution"]:g} · <a href="samples.tsv" download>Sample table ↘</a>'
    )
    return section("community", "Community projection", detail, f'<div class="metrics">{"".join(values)}</div>{plots}<div class="note">{method}</div>')


def chemistry(info: dict, rows: list[dict]) -> str:
    by_status = info["summary"]["chemistry"]["by_status"]
    n = info["summary"]["chemistry"]["queries"]
    db = info["catalog"]
    detail = (
        f'{n:,} queries · {len(rows):,} output rows · SideroDB {text(db["release"]["release"])} · '
        '<a href="matches.tsv" download>Matches ↘</a>'
    )
    options = "".join(
        f'<option value="{status}">{status.replace("_", " ").title()} ({by_status[status]})</option>'
        for status in STATUS
        if status in by_status
    )
    limit = 1000
    filters = (
        '<div class="filters"><input id="query" type="search" placeholder="Find a name, query or ID" '
        'aria-label="Search the displayed chemical records"><select id="status" aria-label="Filter by status">'
        f'<option value="">All queries ({n:,})</option>{options}</select>'
        f'<span id="hits" aria-live="polite">{min(len(rows), limit):,} rows</span></div>'
    )
    body = []
    for r in rows[:limit]:
        key = r["compound_id"] or r["excluded_ids"]
        origin = f' · {text(r["source"])}' if r["source"] else ""
        body.append(
            f'<tr data-status="{r["status"]}"><td><b>{text(r["query_id"])}</b><small>{text(r["kind"])}{origin}</small></td>'
            f'<td>{text(r["query"])}<small>{text(r["basis"])}</small></td><td><span class="tag {r["status"]}">'
            f'{r["status"].replace("_", " ")}</span></td><td>{text(r["preferred_name"])}'
            f'<small><code>{text(key)}</code></small></td><td>{text(r["entry_ids"])}</td>'
            f'<td>{text(r["n_reports"])}</td><td>{text(r["n_products"])}</td></tr>'
        )
    table = (
        '<div class="scroll"><table id="chem"><thead><tr><th>Query ID</th><th>Input / basis</th>'
        "<th>Resolution</th><th>Candidate / key</th><th>Source entries</th><th>Reports</th>"
        f'<th>Products</th></tr></thead><tbody>{"".join(body)}</tbody></table></div>'
    )
    return section("chemistry", "Chemical query matches", detail, f"<article>{filters}{table}</article>")


def provenance(info: dict) -> str:
    rows = "".join(
        f'<tr><td>{text(role)}</td><td>{text(v["name"])}</td><td>{v["bytes"]:,}</td>'
        f'<td><code>{v["sha256"]}</code></td></tr>'
        for role, v in info["inputs"].items()
    )
    versions = " · ".join(f"{k} {text(v)}" for k, v in info["runtime"].items())
    links = '<a href="run.json" download>Run metadata ↘</a> &nbsp; <a href="SHA256SUMS" download>SHA-256 ↘</a>'
    body = (
        '<article><div class="scroll"><table id="sources"><thead><tr><th>Input</th><th>File</th><th>Bytes</th>'
        f"<th>SHA-256</th></tr></thead><tbody>{rows}</tbody></table></div>"
        f'<p class="detail">{versions} · {links}</p></article>'
    )
    return section("provenance", "Run record", f'Generated locally · {text(info["started_utc"])}', body)


def render(info: dict, tables: dict) -> str:
    sections = []
    if "qc" in tables:
        sections.append(("genomes", "Clusters", genomes_section(info, tables)))
        sections.append(("compounds", "Compounds", compounds_section(tables.get("compounds", []))))
        sections.append(("genes", "Genes", genes_section(tables.get("genes", []))))
    if "samples" in tables:
        sections.append(("community", "Community", community(info, tables)))
    if "matches" in tables:
        sections.append(("chemistry", "Chemistry", chemistry(info, tables["matches"])))
    sections.append(("provenance", "Run record", provenance(info)))

    nav = "".join(f'<a href="#{k}">{label}</a>' for k, label, _ in sections)
    content = "".join(body for _, _, body in sections)
    title = text(info["title"])
    if "qc" in tables:
        gsum = info["summary"]["genomes"]
        label = "Biological-to-chemical siderophore annotation"
        description = (
            "Siderophore genes, biosynthetic/uptake gene clusters, M3+ completeness-calibrated organism roles, "
            "and candidate SideroDB chemical structures."
        )
        flag = f'{gsum["genomes"]:,} inputs · {gsum["compounds"]:,} compound calls'
    elif "samples" in tables:
        label = "Community division-of-labor projection"
        description = "Within-sample and paired community synthesis vs. specific uptake dispersion."
        flag = f'{info["summary"]["community"]["samples"]:,} samples'
    else:
        label = "SideroDB chemical resolution"
        description = "Exact chemical identifier, name, and structure crosswalk against SideroDB v2."
        flag = f'{info["summary"]["chemistry"]["queries"]:,} queries'
    version = text(info["runtime"]["sideroscope"])
    return f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'; script-src 'unsafe-inline'; base-uri 'none'; form-action 'none'">
<title>{title} · SideroScope</title>
<style>{CSS}</style></head>
<body><header><div class="wrap head">
<a class="brand" href="#top" aria-label="SideroScope, top of report">
<svg viewBox="0 0 38 38" width="35" height="35" aria-hidden="true">
<path d="M19 3L33 11V27L19 35L5 27V11Z M19 19L19 3M19 19L33 27M19 19L5 27" stroke="#96d8c4" stroke-width="1.8" fill="none"/>
<circle cx="19" cy="19" r="5.3" fill="#efb478"/><circle cx="19" cy="3" r="2.8" fill="#f6f7f3"/>
<circle cx="33" cy="27" r="2.8" fill="#f6f7f3"/><circle cx="5" cy="27" r="2.8" fill="#f6f7f3"/>
</svg>SideroScope <small>v{version}</small></a><nav>{nav}</nav><button class="print" type="button">Print / PDF</button></div></header>
<main class="wrap" id="top"><div class="intro"><div class="eyebrow">{label}</div>
<h1>{title}</h1><p>{description}</p><span class="flag">{flag}</span></div>
{content}</main><footer class="wrap">SideroScope {version} &nbsp; / &nbsp; Offline report &nbsp; · &nbsp; Share the complete folder to preserve TSV, FASTA, and GFF3 downloads.</footer>
<script>{JS}</script></body></html>
"""


JS = """
document.querySelector('.print').addEventListener('click', () => window.print());
document.querySelectorAll('[data-key]').forEach(b => b.addEventListener('click', () => {
  document.querySelectorAll('[data-key]').forEach(t => t.setAttribute('aria-pressed', String(b === t)));
  document.querySelectorAll('.chart').forEach(t => {t.hidden = t.id !== b.getAttribute('aria-controls')});
}));
const q = document.querySelector('#query');
const s = document.querySelector('#status');
if (q && s) {
  const rows = [...document.querySelectorAll('#chem tbody tr')];
  function filter() {
    let shown = 0;
    const needle = q.value.trim().toLowerCase();
    for (const r of rows) {
      r.hidden = (s.value && r.dataset.status !== s.value) || !r.textContent.toLowerCase().includes(needle);
      if (!r.hidden) shown++;
    }
    document.querySelector('#hits').textContent = shown.toLocaleString() + (shown === 1 ? ' row' : ' rows');
  }
  q.addEventListener('input', filter);
  s.addEventListener('change', filter);
}
"""

CSS = """
:root{--ink:#142e35;--muted:#52696e;--accent:#006d68;--line:#d6dfdc;--paper:#f5f7f4;--pale:#e1f2ec;--orange:#a04b16;--nav:#12353b;--teal:#037872;--rust:#bf612d;--mono:ui-monospace,Menlo,Consolas,monospace}
*{box-sizing:border-box}
body{margin:0;background:var(--paper);color:var(--ink);font:15px/1.48 -apple-system,BlinkMacSystemFont,"Segoe UI",Arial,sans-serif;font-variant-numeric:tabular-nums}
a{color:var(--accent);text-decoration:none;font-weight:600}
a:hover{text-decoration:underline}
:focus-visible{outline:3px solid #e4a044;outline-offset:3px}
[hidden]{display:none!important}
.wrap{width:min(1360px,92%);margin:auto}
header{background:var(--nav);color:#fff}
.head,.brand,nav,.panel-head,.filters,.legend,.legend span,.switch{display:flex;align-items:center}
.head{gap:36px;min-height:70px}
.brand{gap:11px;color:white;font-size:22px;letter-spacing:-.6px}
.brand small{font:12px var(--mono);color:#b9d7d1;letter-spacing:0}
nav{margin-left:auto;gap:26px}
nav a{color:#f3faf8;font-weight:500;font-size:14px}
button,input,select{font:inherit;color:inherit;border:1px solid var(--line);border-radius:6px;background:white;padding:9px 12px}
button,select{cursor:pointer}
.print{color:#f3faf8;border:1px solid #6e9594;background:transparent;font-size:14px;padding:7px 15px}
.print:hover{background:#244b52}
.intro{position:relative;padding:38px 0 24px}
.eyebrow,.metric small,.labels{color:var(--accent);font:600 12px/1.3 -apple-system,BlinkMacSystemFont,"Segoe UI",Arial,sans-serif;text-transform:uppercase;letter-spacing:1.45px}
h1,h2,h3,p{margin:0}
h1,h2{font-family:Georgia,"Times New Roman",serif;line-height:1.1;font-weight:400;letter-spacing:-.031em;overflow-wrap:anywhere}
h1{font-size:clamp(30px,3.8vw,50px);margin:11px 220px 12px 0}
p,.metric span{color:var(--muted)}
.flag{position:absolute;top:66px;right:0;color:var(--accent);border:1px solid #bfdbd3;background:#edf7f2;padding:8px 14px;border-radius:24px;font-size:14px;font-weight:600}
.flag:before{content:'✓';margin-right:8px}
section{scroll-margin-top:18px;margin-bottom:39px}
.metrics{display:grid;grid-template-columns:1fr 1fr 1fr 1.1fr;gap:4px;border-block:1px solid #b6ccc7;margin:2px 0 23px;padding:18px 0}
.metric{display:grid;gap:5px;padding:0 23px;border-left:1px solid var(--line);align-content:start}
.metric:first-child{border:none;padding-left:0}
.metric small{color:var(--muted);font-size:11px;letter-spacing:1px}
.metric strong{font-size:clamp(25px,2.32vw,36px);line-height:1.16;font-weight:570;letter-spacing:-.04em}
.metric:first-child strong{color:var(--accent)}
.metric em{font-style:normal;color:var(--muted);padding-inline:.18em;font-size:.7em;font-weight:400}
.metric span{font-size:14px}
.twocol{display:grid;grid-template-columns:minmax(0,1.68fr) minmax(0,1fr);gap:18px}
article{padding:24px 26px;background:white;border:1px solid var(--line);border-radius:11px;overflow:hidden;min-width:0}
.panel-head{justify-content:space-between;gap:12px;margin:0 0 8px}
.panel-head a{font-size:13px}
h3{font-weight:620;font-size:21px;letter-spacing:-.45px}
.panel-head+p,.detail{font-size:14px}
.switch{gap:4px;flex-wrap:wrap;margin:11px 0 6px}
.switch button{font-size:13px;font-weight:560;padding:6px 12px;background:#f2f5f3;color:#425d62;border:1px solid transparent}
.switch button[aria-pressed=true]{background:var(--accent);color:white}
.switch button:hover{border-color:var(--accent)}
.plot{display:block;width:100%;max-height:306px;overflow:visible}
.plot text{font:13px -apple-system,BlinkMacSystemFont,"Segoe UI",Arial,sans-serif;fill:var(--muted)}
.grid{stroke:#e4eae7}
.axis{stroke:#7d9393}
.mark{cursor:crosshair}
.neg{--color:var(--teal)}
.pos{--color:var(--rust)}
.mark path{stroke:var(--color);opacity:.70}
.mark circle{fill:var(--color)}
.mark:hover path,.mark:hover circle{opacity:1;stroke:var(--ink)}
.mean{fill:none;stroke:var(--ink);stroke-width:1.7;stroke-dasharray:6 5;pointer-events:none}
.legend{flex-wrap:wrap;gap:6px 20px;color:var(--muted);font-size:13px;margin-top:12px}
.legend span{gap:6px}
.legend i,.stack span{background:var(--color);display:inline-block}
.legend i{width:11px;height:11px;border-radius:2px}
.legend i.dash{height:0;border-top:2px dashed var(--ink);width:18px}
.systems{margin-top:16px}
.sys{display:grid;grid-template-columns:minmax(54px,17%) 1fr 47px;gap:10px;align-items:center;min-height:26px;font-size:13px}
.sys.labels{letter-spacing:.25px;font-size:10px;font-weight:600;text-transform:uppercase;color:var(--muted)}
.sys>*:last-child{text-align:right}
.sys code{overflow-wrap:anywhere}
.sys:hover .stack{outline:1px solid var(--ink)}
.stack,.bar{display:flex;height:13px;background:#e6ebe9;border-radius:3px;overflow:hidden}
.both,.eligible{--color:var(--teal)}
.first_only{--color:#ce7647}
.second_only{--color:#7e99bb}
.neither,.missing{--color:#e4eae7}
.note{border-left:3px solid var(--accent);padding:13px 19px;background:#e8f2ed;color:#2b504e;margin-top:18px;font-size:14px}
.detail{margin-top:13px}
h2{font-size:32px;margin:0 0 8px}
.section-head{margin-bottom:14px}
.filters{gap:13px;margin-bottom:16px;flex-wrap:wrap}
.filters input{min-width:min(100%,340px)}
#hits{margin-left:auto;color:var(--muted)}
.scroll{overflow:auto}
table{width:100%;border-collapse:collapse;font-size:14px;text-align:left}
th,td{padding:11px 12px;border-bottom:1px solid #e0e8e4;vertical-align:middle;overflow-wrap:anywhere}
th{color:var(--muted);background:#f5f8f6;font-weight:600;white-space:nowrap;font-size:13px}
tbody tr:hover{background:#f3faf7}
td small{color:var(--muted);margin-top:3px;display:block;font-size:12px}
code{font:12px/1.3 var(--mono)}
.warn{color:var(--orange)}
.tag{background:#edf1f1;padding:4px 8px;border-radius:5px;font-size:12px;font-weight:600;white-space:nowrap}
.unique{color:#005a54;background:var(--pale)}
.ambiguous,.graph_only{color:var(--orange);background:#fff1d9}
.excluded{color:#89463b;background:#f9e8e5}
#sources code{overflow-wrap:anywhere}
footer{padding:25px 0 38px;border-top:1px solid var(--line);font-size:13px;color:var(--muted)}
@media(max-width:1050px){
.twocol{grid-template-columns:1fr}
.metric{padding:0 14px}
.head{gap:20px}nav{gap:18px}
}
@media(max-width:840px){
.head{flex-wrap:wrap;padding:13px 0;gap:14px}
nav{order:3;margin-left:0;width:100%;gap:0;justify-content:space-between}
.print{margin-left:auto}
.intro{padding:25px 0 20px}
h1{margin-right:0}
.flag{display:inline-block;position:static;margin-top:14px}
.metrics{grid-template-columns:1fr 1fr;row-gap:21px}
.metric:nth-child(odd){border:none;padding-left:0}
.metric{padding-right:0}
article{padding:17px}
}
@media print{
body{color:black;background:white;font-size:10pt;print-color-adjust:exact;-webkit-print-color-adjust:exact}
.wrap{width:100%}
nav,.print,.switch,.filters,.panel-head a{display:none}
.metrics{grid-template-columns:repeat(4,1fr)}
.twocol{display:block}
article{overflow:visible;padding:12px}
.scroll{overflow:visible}
th,td,td small,code,.tag{font-size:8pt;white-space:normal;padding:4px}
}
"""
