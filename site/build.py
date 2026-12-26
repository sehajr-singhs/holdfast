"""Build site/index.html from site/template.html and the repo's result files.

  python site/build.py                     # write index.html (and numbers_used.json, the audit list)
  python site/build.py --refresh-upstream  # first refresh data/upstream.json with `gh` (titles and states)

Placeholders in the template:
  {{key}}            a scalar from hfnumbers.load().N
  {{T:name}}         a table from hfnumbers.load().T
  {{B:name}}         a generated block (diagram, limits, upstream, pending sections)
Unknown placeholders stop the build. After writing, the build lists every digit that appears in the template
outside placeholders, so hand-typed numbers are easy to spot (the allowlist below is names and standards, not results).
"""
import html, json, pathlib, re, subprocess, sys, datetime
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import hfnumbers as hn

SITE = pathlib.Path(__file__).resolve().parent
ROOT = SITE.parent
REPO = "https://github.com/sehajr-singhs/holdfast"
BLOB = REPO + "/blob/main/"

UPSTREAM = [("HeronPower/OpenIBR", "pr", 22), ("HeronPower/OpenIBR", "pr", 25), ("HeronPower/OpenIBR", "pr", 26),
            ("HeronPower/OpenIBR", "issue", 24),
            ("PowerGridModel/power-grid-model", "pr", 1780), ("PowerGridModel/power-grid-model", "pr", 1784),
            ("PowerGridModel/power-grid-model", "issue", 1782)]


def refresh_upstream():
    out = []
    for repo, kind, n in UPSTREAM:
        r = subprocess.run(["gh", kind, "view", str(n), "-R", repo, "--json", "number,title,state,url"],
                           capture_output=True, text=True, check=True)
        d = json.loads(r.stdout); d.update(repo=repo, kind=kind); out.append(d)
    data = {"fetched": datetime.date.today().isoformat(), "items": out}
    (SITE / "data").mkdir(exist_ok=True)
    (SITE / "data" / "upstream.json").write_text(json.dumps(data, indent=1), encoding="utf-8")
    print("refreshed data/upstream.json")


# ---------- small markdown to HTML (enough for the repo's result files)
def inline(s):
    s = html.escape(s, quote=False)
    s = re.sub(r"`([^`]+)`", r"<code>\1</code>", s)
    s = re.sub(r"\*\*([^*]+)\*\*", r"<b>\1</b>", s)
    s = re.sub(r"\[([^\]]+)\]\(([^)]+)\)", lambda m: f'<a href="{m.group(2) if m.group(2).startswith("http") else BLOB + m.group(2)}">{m.group(1)}</a>', s)
    return s


def md_to_html(md, top=3):
    out, para, lines = [], [], md.splitlines()
    i = 0
    def flush():
        if para: out.append("<p>" + inline(" ".join(para)) + "</p>"); para.clear()
    while i < len(lines):
        ln = lines[i]
        if ln.startswith("```"):
            flush(); j = i + 1; code = []
            while j < len(lines) and not lines[j].startswith("```"): code.append(lines[j]); j += 1
            out.append("<pre>" + html.escape("\n".join(code)) + "</pre>"); i = j + 1; continue
        m = re.match(r"^(#+)\s+(.*)", ln)
        if m:
            flush(); lvl = min(6, len(m.group(1)) - 1 + top - 1)
            out.append(f"<h{max(lvl, top)}>{inline(m.group(2))}</h{max(lvl, top)}>"); i += 1; continue
        if ln.startswith("|"):
            flush(); rows = []
            while i < len(lines) and lines[i].startswith("|"):
                cells = [c.strip() for c in lines[i].strip().strip("|").split("|")]
                if not all(re.fullmatch(r":?-+:?", c) for c in cells): rows.append(cells)
                i += 1
            out.append(table_html(rows[0], rows[1:], raw=True)); continue
        if ln.startswith("- "):
            flush(); items = []
            while i < len(lines) and (lines[i].startswith("- ") or (lines[i].startswith("  ") and lines[i].strip())):
                if lines[i].startswith("- "): items.append(lines[i][2:].strip())
                else: items[-1] += " " + lines[i].strip()
                i += 1
            out.append("<ul>" + "".join(f"<li>{inline(x)}</li>" for x in items) + "</ul>"); continue
        if not ln.strip() or ln.startswith("<!--"):
            flush(); i += 1; continue
        para.append(ln.strip()); i += 1
    flush()
    return "\n".join(out)


def table_html(head, rows, raw=False, src=None, num_from=1):
    f = inline if raw else html.escape
    h = "".join(f"<th>{f(c)}</th>" for c in head)
    body = ""
    for r in rows:
        cells = []
        for j, c in enumerate(r):
            cls = ' class="n"' if j >= num_from and re.match(r"^[+\-]?[0-9.,]+", str(c)) else ""
            cells.append(f"<td{cls}>{f(str(c))}</td>")
        body += "<tr>" + "".join(cells) + "</tr>"
    cap = f'<div class="src">source: <a href="{BLOB + src}"><code>{src}</code></a></div>' if src else ""
    return f'<div class="tw"><table><thead><tr>{h}</tr></thead><tbody>{body}</tbody></table></div>{cap}'


# ---------- generated blocks
def diagram(N, have_fleet, have_joint):
    """Architecture: offline proof and code generation, runtime loop inside OpenIBR's EMT harness, scale and codes."""
    def box(x, y, w, h, title, sub, cls="", num=""):
        s = f'<g class="node {cls}"><rect x="{x}" y="{y}" width="{w}" height="{h}" rx="6"/>'
        tx = x + 16
        if num: s += f'<text class="num" x="{tx}" y="{y + 24}">{num}</text>'; tx += 22
        s += f'<text class="t" x="{tx}" y="{y + 24}">{title}</text>'
        for k, line in enumerate(sub):
            s += f'<text class="s" x="{x + 16}" y="{y + 46 + 16 * k}">{line}</text>'
        return s + "</g>"
    def arrow(x1, y1, x2, y2, cls=""):
        return f'<line class="ar {cls}" x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" marker-end="url(#ah)"/>'
    fleet_cls = "" if have_fleet else "pending"
    fleet_sub = ["multi-inverter certificate", "see results below"] if have_fleet else ["multi-inverter certificate", "pending"]
    codes_sub = [f"IEEE 2800 phase jump: certified per point",
                 "joint certificate: see results below" if have_joint else "joint certificate: pending"]
    g = []
    g.append('<text class="lane" x="0" y="20">OFFLINE, ONCE PER DESIGN</text>')
    g.append(box(0, 32, 430, 98, "Proof", ["energy (Lyapunov) certificate with basin condition", "interval branch and bound, continuous SCR cells",
                                             "certified power ceiling"], num="1"))
    g.append(box(510, 32, 250, 98, "Generated C99 guard", ["tables from the proofs", f"no heap, {N['fpRam']} bytes RAM", f"{N['fpCode']} bytes code"], num="2"))
    g.append(arrow(430, 81, 504, 81))
    g.append(f'<text class="lane" x="0" y="182">RUNTIME, EVERY {N["silStepUs"]} US, INSIDE OPENIBR\'S EMT LOOP</text>')
    g.append('<rect class="frame" x="-8" y="192" width="1016" height="190" rx="10"/>')
    g.append(box(0, 212, 180, 92, "Estimator", ["SCR interval", "from V and I"]))
    g.append(box(225, 212, 190, 92, "Tuner", ["adaptive or learned", "proposes (H, D)"], num="3"))
    g.append(box(510, 212, 250, 92, "Guard", ["admit, step to next setting,", "or return a power ceiling"], cls="accent"))
    g.append(box(805, 212, 195, 92, "OpenIBR firmware", [f"controller {N['silCtrlKhz']} kHz", f"EMT plant {N['silPlantKhz']} kHz"]))
    g.append(arrow(180, 258, 219, 258)); g.append(arrow(415, 258, 504, 258)); g.append(arrow(760, 258, 799, 258))
    g.append(arrow(635, 130, 635, 206))
    g.append('<text class="s" x="645" y="176">tables</text>')
    g.append('<polyline class="ar" points="902,304 902,340 90,340 90,310" marker-end="url(#ah)"/>')
    g.append(f'<text class="s" x="300" y="362">{N["silAdcBits"]}-bit ADC, sensor noise, {N["silDelay"]}-sample delay</text>')
    g.append('<text class="num" x="880" y="370">4</text>')
    g.append('<text class="s" x="898" y="370" font-weight="600">Virtual HIL</text>')
    g.append('<text class="lane" x="0" y="420">SCALE AND GRID CODES</text>')
    g.append(box(0, 432, 430, 82, "Fleet", fleet_sub, cls=fleet_cls, num="5"))
    g.append(box(510, 432, 490, 82, "Grid codes", codes_sub, num="6"))
    return ('<svg class="arch" viewBox="-10 0 1020 520" role="img" aria-label="Holdfast architecture: offline proof, generated guard, '
            'runtime loop inside the OpenIBR EMT harness, fleet and grid codes">'
            '<defs><marker id="ah" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse">'
            '<path d="M0,0 L10,5 L0,10 z"/></marker></defs>' + "".join(g) + "</svg>")


def limits_block():
    return "<ul class=\"limits\">" + "".join(f"<li>{inline(x)}</li>" for x in hn.readme_limits()) + "</ul>"


def upstream_block():
    d = json.loads((SITE / "data" / "upstream.json").read_text(encoding="utf-8"))
    rows = ""
    for it in d["items"]:
        kind = "PR" if it["kind"] == "pr" else "issue"
        rows += (f'<li><span class="tag">{html.escape(it["repo"])} {kind} #{it["number"]}</span>'
                 f'<a href="{it["url"]}">{html.escape(it["title"])}</a> <span class="state">{it["state"].lower()}</span></li>')
    return f'<ul class="up">{rows}</ul><p class="note">Titles and states read with <code>gh</code> on {d["fetched"]}.</p>'


def pending_block(name, section=None):
    """Render a pending part from its result file. If the file is missing, render nothing (an HTML comment only).
    section = (anchor, label) wraps it in a full page section."""
    got = hn.pending(name)
    if not got:
        return f"<!-- pending: {name} (no result file yet: {', '.join(hn.PENDING[name]['files'])}) -->"
    rel, md = got
    md = re.sub(r"^# .*\n", "", md, count=1)
    inner = (f'<h3>{html.escape(hn.PENDING[name]["title"])}</h3>'
             f'<p class="note">Rendered from <a href="{BLOB + rel}"><code>{rel}</code></a> at build time.</p>'
             f'<details><summary>Full result</summary><div class="md">{md_to_html(md, top=4)}</div></details>')
    if section:
        a, lab = section
        return f'<section class="sec" id="{a}"><div class="lab">{lab}</div><div class="body">{inner}</div></section>'
    return f'<div class="pend">{inner}</div>'


ALLOW = {"C99", "2800", "2022", "2800-2022", "1", "2", "3", "4", "5", "6", "2-D", "3-D", "#22", "#25", "#26", "#24", "#1780",
         "#1784", "#1782", "2.0", "404"}


def main():
    if "--refresh-upstream" in sys.argv: refresh_upstream()
    bk = hn.load(); N, T = bk.N, bk.T
    have_fleet, have_joint = hn.pending("fleet") is not None, hn.pending("joint") is not None
    blocks = {"diagram": diagram(N, have_fleet, have_joint), "limits": limits_block(), "upstream": upstream_block(),
              "fleet": pending_block("fleet", ("fleet", "<span>Stage 5</span>Fleet")), "joint": pending_block("joint"),
              "stageFleet": "One certificate for several inverters on a network. " + ("Results below." if have_fleet else "Pending."),
              "stageCodes": "IEEE 2800 phase jump certified per operating point. " + ("Joint certificate results below." if have_joint else "A joint certificate is pending.")}
    tpl = (SITE / "template.html").read_text(encoding="utf-8")
    used = {}

    def rep(m):
        k = m.group(1)
        if k.startswith("T:"):
            t = T[k[2:]]; return table_html(t["head"], t["rows"], src=t["src"])
        if k.startswith("B:"): return blocks[k[2:]]
        if k not in N: raise KeyError(f"unknown placeholder {k}")
        used[k] = {"value": N[k], "source": bk.SRC[k]}
        return html.escape(N[k])
    out = re.sub(r"\{\{([A-Za-z:]+)\}\}", rep, tpl)
    assert "{{" not in out, "unresolved placeholder"
    (SITE / "index.html").write_text(out, encoding="utf-8")
    (SITE / "numbers_used.json").write_text(json.dumps(used, indent=1), encoding="utf-8")
    # lint: digits typed into the template itself
    text = re.sub(r"\{\{[^}]+\}\}", " ", tpl)
    text = re.sub(r"<style>.*?</style>", " ", text, flags=re.S)
    text = re.sub(r"<[^>]+>", " ", text)
    text = re.sub(r"&#?\w+;", " ", text)
    hits = sorted({w for w in re.findall(r"[#\w.\-]*\d[\w.\-]*", text) if w.strip(".") not in ALLOW})
    print(f"wrote index.html: {len(used)} numbers from JSON, {len(T)} tables, fleet {'shown' if have_fleet else 'pending'}, "
          f"joint {'shown' if have_joint else 'pending'}")
    if hits: print("digits typed in template (check each is a name, not a result):", hits)
    # no em dashes
    assert "\u2014" not in out, "em dash in output"


if __name__ == "__main__":
    main()
