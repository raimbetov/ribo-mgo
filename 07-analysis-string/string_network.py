#!/usr/bin/env python3
"""STRING protein-protein interaction network of the MGO-glycated proteins.

    python3 07-analysis-string/string_network.py            # fetch + cluster + plot
    python3 07-analysis-string/string_network.py --dark
    python3 07-analysis-string/string_network.py --offline  # re-plot from cache

Asks whether the glycated proteins form a connected interaction network and
whether the ribosomal proteins fall out as their own module.

Everything here is implemented directly -- Louvain community detection and the
Fruchterman-Reingold layout included -- because the repo carries no graph
dependency and adding networkx for two algorithms is not worth it. Both are
seeded and iterate nodes in sorted order, so a rerun reproduces the same
communities and the same picture.

STRING scores are confidence, not evidence of direct binding: an edge at 0.9 can
rest on co-expression or text-mining rather than a measured complex. The default
cutoff here is 0.700 ("high confidence"), and `--score` changes it.

The STRING release is pinned, because results depend on it: 12.5 returns about a
quarter more edges than 12.0 for the same proteins. A run with another
`--string-version` or `--score` writes to its own, suffixed files.
"""
import argparse
import csv
import json
import math
import os
import random
import sys
from collections import defaultdict

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                                   # noqa: E402
from matplotlib.lines import Line2D                               # noqa: E402

import urllib.parse
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
SRC = os.path.join(ROOT, "04-data-merged", "mgo-glycated-proteins.tsv")
STRING_VERSION = "12.0"
CALLER = "python-script"
MIN_MODULE = 15                 # smallest module in string_modules.csv
SHORT = {"mRNA Splicing - Major Pathway": "mRNA splicing",
         "purine-containing compound metabolic process": "purine metabolism"}

THEME = {
    "light": {"surface": "#fcfcfb", "primary": "#0b0b0b", "secondary": "#52514e",
              "muted": "#898781", "grid": "#e1e0d9", "axis": "#c3c2b7",
              "cat": ["#2a78d6", "#eb6834", "#1baf7a"],
              "rest": "#d8d7d0", "edge": "#e1e0d9", "ring": "#fcfcfb"},
    "dark":  {"surface": "#1a1a19", "primary": "#ffffff", "secondary": "#c3c2b7",
              "muted": "#898781", "grid": "#2c2c2a", "axis": "#383835",
              "cat": ["#3987e5", "#d95926", "#199e70"],
              "rest": "#3a3a37", "edge": "#2c2c2a", "ring": "#1a1a19"},
}


# ----------------------------------------------------------------- STRING API
def post(endpoint, params, version=STRING_VERSION, timeout=300):
    data = urllib.parse.urlencode(params).encode()
    req = urllib.request.Request(f"https://version-{version.replace('.', '-')}"
                                 f".string-db.org/api/tsv/{endpoint}", data=data,
                                 headers={"User-Agent": CALLER})
    with urllib.request.urlopen(req, timeout=timeout) as fh:
        text = fh.read().decode()
    rows = [ln.split("\t") for ln in text.strip().split("\n") if ln.strip()]
    if not rows:
        return []
    head = rows[0]
    return [dict(zip(head, r)) for r in rows[1:]]


def fetch(accessions, score, version=STRING_VERSION):
    ids = "\r".join(accessions)
    print(f"  mapping {len(accessions)} accessions to STRING ids...")
    mapped = post("get_string_ids", {"identifiers": ids, "species": 9606,
                                     "limit": 1, "caller_identity": CALLER}, version)
    # The response links back by `queryIndex` -- the position of the identifier
    # in the request -- not by the identifier itself. Unmapped inputs simply
    # get no row, so the index is the only reliable join.
    acc2name, acc2sid = {}, {}
    for m in mapped:
        try:
            acc = accessions[int(m["queryIndex"])]
        except (KeyError, ValueError, IndexError):
            continue
        acc2name[acc] = m.get("preferredName", acc)
        acc2sid[acc] = m.get("stringId", "")
    print(f"        {len(acc2name)}/{len(accessions)} mapped")

    print(f"  fetching interactions at score >= {score / 1000:.3f} ...")
    edges = post("network", {"identifiers": ids, "species": 9606,
                             "required_score": score, "caller_identity": CALLER}, version)
    print(f"        {len(edges)} edges")

    print("  testing whether the set is more connected than chance...")
    enr = post("ppi_enrichment", {"identifiers": ids, "species": 9606,
                                  "required_score": score,
                                  "caller_identity": CALLER}, version)
    return {"string_version": version, "score": score,
            "acc2name": acc2name, "acc2sid": acc2sid,
            "edges": [{"a": e["preferredName_A"], "b": e["preferredName_B"],
                       "score": float(e["score"])} for e in edges],
            "ppi": enr[0] if enr else {}}


# ------------------------------------------------------------------- Louvain
def louvain(nodes, edges, resolution=1.0, seed=0, max_passes=12):
    """Modularity-maximising community detection (Blondel et al. 2008).

    Written out rather than imported: the repo has no graph library, and the
    two-phase algorithm is short. Nodes are visited in sorted order and the RNG
    is seeded, so communities are identical across runs -- a network figure that
    reshuffles its clusters every rebuild is not evidence of anything.
    """
    g = defaultdict(dict)
    for a, b, w in edges:
        if a == b:
            continue
        g[a][b] = g[a].get(b, 0.0) + w
        g[b][a] = g[b].get(a, 0.0) + w
    for n in nodes:
        g.setdefault(n, {})

    node_map = {n: n for n in nodes}          # original -> current super-node
    cur_nodes = sorted(g)
    cur_g = {n: dict(g[n]) for n in cur_nodes}

    for _ in range(max_passes):
        comm = {n: n for n in cur_nodes}
        k = {n: sum(cur_g[n].values()) for n in cur_nodes}
        m2 = sum(k.values())                   # 2m
        if m2 == 0:
            break
        tot = {n: k[n] for n in cur_nodes}
        rng = random.Random(seed)
        order = sorted(cur_nodes)
        rng.shuffle(order)
        improved = False
        for _sweep in range(20):
            moved = 0
            for n in order:
                cn = comm[n]
                tot[cn] -= k[n]
                links = defaultdict(float)
                for nb, w in cur_g[n].items():
                    if nb != n:
                        links[comm[nb]] += w
                best, best_gain = cn, links.get(cn, 0.0) - resolution * tot[cn] * k[n] / m2
                for c, w in links.items():
                    gain = w - resolution * tot[c] * k[n] / m2
                    if gain > best_gain + 1e-12:
                        best, best_gain = c, gain
                tot[best] += k[n]
                if best != cn:
                    comm[n] = best
                    moved += 1
            if moved == 0:
                break
            improved = True
        if not improved:
            break

        # relabel and aggregate
        labels = {c: i for i, c in enumerate(sorted(set(comm.values())))}
        comm = {n: labels[c] for n, c in comm.items()}
        node_map = {orig: comm[sup] for orig, sup in node_map.items()}
        new_g = defaultdict(lambda: defaultdict(float))
        for n in cur_nodes:
            for nb, w in cur_g[n].items():
                new_g[comm[n]][comm[nb]] += w
        if len(new_g) == len(cur_nodes):
            break
        cur_nodes = sorted(new_g)
        cur_g = {n: dict(new_g[n]) for n in cur_nodes}
    return node_map


def modularity(edges, comm):
    g = defaultdict(float)
    deg = defaultdict(float)
    m = 0.0
    for a, b, w in edges:
        if a == b:
            continue
        deg[a] += w
        deg[b] += w
        m += w
        if comm.get(a) == comm.get(b):
            g[comm[a]] += w
    if m == 0:
        return 0.0
    tot = defaultdict(float)
    for n, d in deg.items():
        tot[comm.get(n)] += d
    return sum(g[c] / m - (tot[c] / (2 * m)) ** 2 for c in tot)


# -------------------------------------------------------------------- layout
def giant_component(nodes, edges):
    """Largest connected component, plus the count left out.

    Small detached fragments have nothing pulling them toward the rest, so a
    force-directed layout flings them to the edge of the canvas; normalising
    against them then squeezes the real network into a dot. 97% of this graph
    is one component, so the fragments are reported and dropped rather than
    allowed to set the scale.
    """
    from collections import deque
    g = defaultdict(set)
    for a, b, _ in edges:
        g[a].add(b)
        g[b].add(a)
    seen, comps = set(), []
    for n in sorted(nodes):
        if n in seen or n not in g:
            continue
        q, c = deque([n]), {n}
        seen.add(n)
        while q:
            x = q.popleft()
            for y in g[x]:
                if y not in seen:
                    seen.add(y)
                    c.add(y)
                    q.append(y)
        comps.append(c)
    if not comps:
        return set(nodes), 0
    comps.sort(key=len, reverse=True)
    return comps[0], sum(len(c) for c in comps[1:])


def layout(nodes, edges, comm, iters=600, seed=1):
    """Fruchterman-Reingold with a weak same-community attraction, so modules
    read as modules instead of one hairball."""
    idx = {n: i for i, n in enumerate(sorted(nodes))}
    n = len(idx)
    rng = np.random.default_rng(seed)
    pos = rng.normal(0, 1, (n, 2))
    ei = np.array([[idx[a], idx[b]] for a, b, _ in edges
                   if a in idx and b in idx and a != b], dtype=int)
    ew = np.array([w for a, b, w in edges if a in idx and b in idx and a != b])
    if len(ei) == 0:
        return {m: pos[i] for m, i in idx.items()}
    cvec = np.array([comm.get(m, -1) for m in sorted(nodes)])
    k = math.sqrt(1.0 / n) * 2.2
    t = 0.12
    for step in range(iters):
        d = pos[:, None, :] - pos[None, :, :]
        dist2 = (d ** 2).sum(-1) + 1e-9
        rep = (k * k / dist2)[:, :, None] * d
        np.fill_diagonal(rep[:, :, 0], 0)
        np.fill_diagonal(rep[:, :, 1], 0)
        disp = rep.sum(1)
        vec = pos[ei[:, 0]] - pos[ei[:, 1]]
        dlen = np.sqrt((vec ** 2).sum(1)) + 1e-9
        f = (dlen / k)[:, None] * vec / dlen[:, None] * ew[:, None]
        np.subtract.at(disp, ei[:, 0], f)
        np.add.at(disp, ei[:, 1], f)
        # gentle pull toward each community's centroid
        for c in np.unique(cvec):
            sel = cvec == c
            if sel.sum() > 1:
                disp[sel] += (pos[sel].mean(0) - pos[sel]) * 0.045
        dl = np.sqrt((disp ** 2).sum(1)) + 1e-9
        pos += disp / dl[:, None] * np.minimum(dl, t)[:, None]
        t = max(t * 0.992, 0.003)
    pos -= np.median(pos, axis=0)
    # Scale on a high percentile, not the maximum: one stray node should not
    # decide the zoom level for the other nine hundred.
    span = np.percentile(np.abs(pos), 99) + 1e-9
    pos /= span
    return {m: pos[i] for m, i in idx.items()}


# ------------------------------------------------------------------- figures
def save(fig, stem):
    for ext in ("png", "svg"):
        p = f"{stem}.{ext}"
        fig.savefig(p, dpi=200 if ext == "png" else None,
                    facecolor=fig.get_facecolor(), bbox_inches="tight",
                    pad_inches=0.28)
        print("  wrote", os.path.relpath(p, ROOT))
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dark", action="store_true")
    ap.add_argument("--offline", action="store_true")
    ap.add_argument("--score", type=int, default=700,
                    help="STRING confidence x1000 (default 700 = high)")
    ap.add_argument("--string-version", default=STRING_VERSION,
                    help=f"STRING release (default {STRING_VERSION})")
    args = ap.parse_args()
    tag = ""
    if args.string_version != STRING_VERSION:
        tag += f"-v{args.string_version}"
    if args.score != 700:
        tag += f"-score{args.score}"
    cache = os.path.join(HERE, f"string_network{tag}.json")
    comm_path = os.path.join(HERE, f"communities{tag}.json")

    with open(SRC, newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    accs = [r["Entry"] for r in rows]

    if args.offline:
        data = json.load(open(cache, encoding="utf-8"))
        print(f"Loaded cached network from {os.path.relpath(cache, ROOT)}")
    else:
        print(f"{len(accs)} proteins")
        data = fetch(accs, args.score, args.string_version)
        with open(cache, "w", encoding="utf-8") as fh:
            json.dump(data, fh)

    name2acc = {}
    for r in rows:
        nm = data["acc2name"].get(r["Entry"])
        if nm:
            name2acc.setdefault(nm, r)
    ribo_names = {n for n, r in name2acc.items() if r["Ribosomal"] == "yes"}

    edges = [(e["a"], e["b"], e["score"]) for e in data["edges"]]
    nodes = sorted({x for e in edges for x in (e[0], e[1])})
    print(f"\nnetwork: {len(nodes)} nodes, {len(edges)} edges "
          f"(score >= {args.score / 1000:.2f})")
    ppi = data.get("ppi", {})
    if ppi:
        print(f"  STRING PPI enrichment: observed {ppi.get('number_of_edges')} edges vs "
              f"{ppi.get('expected_number_of_edges')} expected, p = {ppi.get('p_value')}")

    comm = louvain(nodes, edges)
    q = modularity(edges, comm)
    sizes = defaultdict(list)
    for n, c in comm.items():
        sizes[c].append(n)
    ranked = sorted(sizes, key=lambda c: -len(sizes[c]))
    print(f"  {len(ranked)} communities, modularity Q = {q:.3f}")
    print(f"  {len(ribo_names)} ribosomal proteins in the network")
    for c in ranked[:6]:
        members = sizes[c]
        nr = len(set(members) & ribo_names)
        print(f"    community {c}: {len(members):4d} proteins, {nr:3d} ribosomal "
              f"({100 * nr / len(members):.0f}%)")

    ribo_comm = max(ranked, key=lambda c: len(set(sizes[c]) & ribo_names))
    n_in = len(set(sizes[ribo_comm]) & ribo_names)
    print(f"  -> ribosomal proteins concentrate in community {ribo_comm}: "
          f"{n_in}/{len(ribo_names)} of them, in a module of {len(sizes[ribo_comm])}")

    shown = [c for c in ranked if len(sizes[c]) >= MIN_MODULE]
    labels = None
    if args.offline and os.path.exists(comm_path):
        old = json.load(open(comm_path, encoding="utf-8"))
        if old["communities"] == {str(k): v for k, v in sizes.items()}:
            labels = {int(k): v for k, v in old["labels"].items()}
    if labels is None:
        labels = annotate(sizes, shown, ribo_comm)
    json.dump({"communities": {str(k): v for k, v in sizes.items()},
               "modularity": q, "ribo_community": ribo_comm, "labels": labels,
               "ribosomal_in_network": sorted(ribo_names)},
              open(comm_path, "w"), indent=1)
    write_modules(os.path.join(HERE, f"string_modules{tag}.csv"), len(accs),
                  sizes, shown, labels, edges, q, ribo_comm)

    t = THEME["dark" if args.dark else "light"]
    sfx = tag + ("-dark" if args.dark else "")
    plt.rcParams.update({"font.family": "DejaVu Sans", "svg.fonttype": "none"})

    print("\n  laying out the network...")
    giant, dropped = giant_component(nodes, edges)
    if dropped:
        print(f"        {len(giant)} nodes in the giant component; "
              f"{dropped} in detached fragments, not drawn")
    nodes = sorted(giant)
    edges = [(a, b, w) for a, b, w in edges if a in giant and b in giant]
    pos = layout(nodes, edges, comm)
    fig_network(nodes, edges, comm, sizes, ranked, ribo_names, ribo_comm,
                labels, pos, data, q, dropped, args.score, t, os.path.join(HERE, f"string_network{sfx}"))

    sub = sorted(sizes[ribo_comm])
    sub_edges = [(a, b, w) for a, b, w in edges if a in set(sub) and b in set(sub)]
    subunit = {n: name2acc[n]["RP Subunit"] for n in sub if n in name2acc}
    print("  drawing the ribosomal module...")
    fig_module(sub, sub_edges, ribo_names, subunit, labels.get(ribo_comm, ""), t,
               os.path.join(HERE, f"ribosomal_module{sfx}"))
    return 0


def write_modules(path, n_proteins, sizes, shown, labels, edges, q, ribo_comm):
    """Connectivity of each module of >= MIN_MODULE proteins (fig_string_modules.R).

    The last four columns describe the whole network and repeat on every row.
    """
    out = []
    for c in shown:
        mem, n = set(sizes[c]), len(sizes[c])
        internal = sum(a in mem and b in mem for a, b, _ in edges)
        out.append([c, SHORT.get(labels[c], labels[c]), n, internal,
                    2 * internal / (n * (n - 1)), 2 * internal / n, c == ribo_comm,
                    n_proteins, len(sizes), q, len(edges)])
    out.sort(key=lambda x: -x[4])
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["module", "label", "n", "internal_edges", "density",
                    "mean_internal_degree", "is_ribo", "n_proteins", "n_modules",
                    "modularity", "total_edges"])
        w.writerows(out)
    print("  wrote", os.path.relpath(path, ROOT))


def annotate(sizes, comms, ribo_comm):
    """Name each community by its strongest enriched term (g:Profiler)."""
    print("  labelling communities by function...")
    out = {}
    for c in comms:
        members = sizes[c]
        payload = json.dumps({
            "organism": "hsapiens", "query": members,
            "sources": ["GO:BP", "GO:CC", "REAC"], "user_threshold": 0.05,
            "significance_threshold_method": "g_SCS", "no_evidences": True,
        }).encode()
        req = urllib.request.Request(
            "https://biit.cs.ut.ee/gprofiler/api/gost/profile/", data=payload,
            headers={"Content-Type": "application/json", "User-Agent": CALLER})
        # A failed lookup stops the run: a blank label would look like a module
        # without any enriched function.
        with urllib.request.urlopen(req, timeout=120) as fh:
            res = json.load(fh)["result"]
        res = [x for x in res if 5 <= x["term_size"] <= 600]
        out[c] = sorted(res, key=lambda x: x["p_value"])[0]["name"] if res else ""
        tag = " <- ribosomal" if c == ribo_comm else ""
        print(f"    community {c:>3} ({len(sizes[c]):4d}): {out[c]}{tag}")
    return out


def fig_network(nodes, edges, comm, sizes, ranked, ribo_names, ribo_comm,
                labels, pos, data, q, dropped, score, t, stem):
    from matplotlib.collections import LineCollection
    # Only three categorical hues clear the all-pairs colour gate, which is what
    # a node-link diagram needs -- every cluster sits beside every other. So the
    # ribosomal module plus the two largest others are coloured and named, and
    # everything else is one recessive neutral rather than a cycled rainbow.
    others = [c for c in ranked if c != ribo_comm][:2]
    highlight = {ribo_comm: t["cat"][0], others[0]: t["cat"][1],
                 others[1]: t["cat"][2]}

    fig, ax = plt.subplots(figsize=(13.4, 11.2), facecolor=t["surface"])
    fig.subplots_adjust(left=0.005, right=0.995, top=0.885, bottom=0.005)
    ax.set_facecolor(t["surface"])
    ax.set_aspect("equal")
    ax.axis("off")

    seg = [[pos[a], pos[b]] for a, b, _ in edges if a in pos and b in pos]
    ax.add_collection(LineCollection(seg, colors=t["edge"], linewidths=0.30,
                                     alpha=0.55, zorder=1))

    plain = [n for n in nodes if comm.get(n) not in highlight]
    ax.scatter([pos[n][0] for n in plain], [pos[n][1] for n in plain], s=13,
               color=t["rest"], lw=0, zorder=2)
    for c, colour in highlight.items():
        mem = [n for n in sizes[c] if n in pos and n not in ribo_names]
        ax.scatter([pos[n][0] for n in mem], [pos[n][1] for n in mem], s=26,
                   color=colour, lw=0, zorder=3)
    rib = [n for n in ribo_names if n in pos]
    ax.scatter([pos[n][0] for n in rib], [pos[n][1] for n in rib], s=76,
               color=t["cat"][0], lw=1.6, edgecolors=t["ring"], zorder=5)

    # Labels sit outside their cluster, pushed radially away from the centre of
    # the graph, so three boxes near a dense core do not stack on each other.
    placed = []
    for c, colour in highlight.items():
        mem = [n for n in sizes[c] if n in pos]
        if not mem:
            continue
        cx = float(np.mean([pos[n][0] for n in mem]))
        cy = float(np.mean([pos[n][1] for n in mem]))
        r = math.hypot(cx, cy) + 1e-9
        lx, ly = cx + cx / r * 0.42, cy + cy / r * 0.42
        for px, py in placed:                       # nudge apart if still close
            if math.hypot(lx - px, ly - py) < 0.52:
                ly += 0.30 if ly >= py else -0.30
        placed.append((lx, ly))
        name = labels.get(c) or f"community {c}"
        nr = len(set(sizes[c]) & ribo_names)
        txt = f"{name}\n{len(mem)} proteins" + (f", {nr} ribosomal" if nr else "")
        ax.annotate(txt, xy=(cx, cy), xytext=(lx, ly), ha="center", va="center",
                    fontsize=10.5, color=t["primary"], weight="bold", zorder=6,
                    linespacing=1.45,
                    bbox=dict(boxstyle="round,pad=0.34", fc=t["surface"],
                              ec=colour, lw=1.1, alpha=0.95),
                    arrowprops=dict(arrowstyle="-", color=colour, lw=1.0,
                                    alpha=0.8, shrinkA=2, shrinkB=6))

    # Frame on the bulk of the graph, not on its stragglers: a handful of
    # peripheral nodes otherwise leaves the network sitting in one corner.
    px = np.array([pos[n][0] for n in nodes])
    py = np.array([pos[n][1] for n in nodes])
    cx, cy = px.mean(), py.mean()
    half = max(np.percentile(np.abs(px - cx), 98),
               np.percentile(np.abs(py - cy), 98)) * 1.18
    ax.set_xlim(cx - half, cx + half)
    ax.set_ylim(cy - half, cy + half)

    ppi = data.get("ppi", {})
    p = float(ppi.get("p_value", "nan"))
    p_txt = "p < 1e-16" if p < 1e-16 else f"p = {p:.1g}"    # STRING returns 0 here
    in_mod = len(set(sizes[ribo_comm]) & ribo_names)
    where = (f"all {len(ribo_names)} cytoplasmic\nribosomal proteins fall"
             if in_mod == len(ribo_names) else
             f"{in_mod} of the {len(ribo_names)} cytoplasmic\nribosomal proteins fall")
    handles = [Line2D([], [], marker="o", ls="", ms=9, color=t["cat"][0],
                      markeredgecolor=t["ring"], markeredgewidth=1.4),
               Line2D([], [], marker="o", ls="", ms=6, color=t["rest"])]
    leg = ax.legend(handles, ["cytoplasmic ribosomal protein",
                              "protein in another module"],
                    loc="lower left", frameon=False, fontsize=10, borderpad=0)
    for tx in leg.get_texts():
        tx.set_color(t["secondary"])

    fig.text(0.005, 0.990, "The glycated proteins form one ribosomal module",
             fontsize=17, color=t["primary"], weight="bold", ha="left", va="top")
    fig.text(0.005, 0.962,
             f"STRING high-confidence interactions (score ≥ {score / 1000:g}) among the MGO-glycated proteins. "
             f"{len(nodes)} form one connected component, drawn here with their\n"
             f"{len(edges)} edges; a further {dropped} sit in small detached fragments and are left out. "
             f"The set is far denser than chance — {ppi.get('number_of_edges', '?')} edges across the whole\n"
             f"network against {ppi.get('expected_number_of_edges', '?')} expected for a random set of this size "
             f"({p_txt}). Louvain finds {len(ranked)} modules (Q = {q:.2f}); "
             f"{where} in a single one.",
             fontsize=10.2, color=t["secondary"], ha="left", va="top", linespacing=1.55)
    save(fig, stem)


def fig_module(sub, sub_edges, ribo_names, subunit, label, t, stem):
    """Circular chord layout, not force-directed.

    The ribosomal proteins are very nearly a clique, so a spring layout collapses them onto the same point and the
    labels become an unreadable stack. Placing them on a ring instead gives
    every protein its own label position, groups the 40S and 60S subunits into
    contiguous arcs, and turns the density itself into the visible signal: the
    solid bundle of chords across the middle *is* the clique.
    """
    from matplotlib.collections import LineCollection
    small = [n for n in sub if n not in ribo_names]
    deg = defaultdict(int)
    for a, b, _ in sub_edges:
        deg[a] += 1
        deg[b] += 1
    order = ([n for n in sorted(ribo_names & set(sub)) if subunit.get(n) == "40S"]
             + [n for n in sorted(ribo_names & set(sub)) if subunit.get(n) == "60S"]
             + sorted(small, key=lambda x: -deg[x]))
    n = len(order)
    ang = {m: 2 * math.pi * i / n + math.pi / 2 for i, m in enumerate(order)}
    pos = {m: np.array([math.cos(a), math.sin(a)]) for m, a in ang.items()}

    fig, ax = plt.subplots(figsize=(11.8, 11.4), facecolor=t["surface"])
    fig.subplots_adjust(left=0.02, right=0.98, top=0.865, bottom=0.02)
    ax.set_facecolor(t["surface"])
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_xlim(-1.42, 1.42)
    ax.set_ylim(-1.42, 1.42)

    def colour_of(m):
        if m not in ribo_names:
            return t["rest"]
        return t["cat"][0] if subunit.get(m) == "40S" else t["cat"][1]

    # Chords bow toward the centre so the ring stays legible.
    tt = np.linspace(0, 1, 14)[:, None]
    segs, cols = [], []
    for a, b, _w in sub_edges:
        if a not in pos or b not in pos:
            continue
        p0, p2 = pos[a], pos[b]
        p1 = (p0 + p2) * 0.22
        segs.append(((1 - tt) ** 2) * p0 + 2 * (1 - tt) * tt * p1 + (tt ** 2) * p2)
        both = a in ribo_names and b in ribo_names
        cols.append(t["cat"][0] if both else t["edge"])
    ax.add_collection(LineCollection(segs, colors=cols, linewidths=0.34,
                                     alpha=0.30, zorder=1))

    for m in order:
        p = pos[m]
        rib = m in ribo_names
        ax.scatter(p[0], p[1], s=118 if rib else 44, color=colour_of(m),
                   lw=1.4 if rib else 0, edgecolors=t["ring"], zorder=4)
        a = ang[m]
        rot = math.degrees(a)
        ha = "left"
        if 90 < rot % 360 < 270:
            rot -= 180
            ha = "right"
        ax.text(p[0] * 1.045, p[1] * 1.045, m, rotation=rot, rotation_mode="anchor",
                ha=ha, va="center", fontsize=7.4 if rib else 6.4,
                color=t["primary"] if rib else t["muted"], zorder=5)

    n40 = sum(1 for m in ribo_names & set(sub) if subunit.get(m) == "40S")
    n60 = sum(1 for m in ribo_names & set(sub) if subunit.get(m) == "60S")
    handles = [Line2D([], [], marker="o", ls="", ms=10, color=t["cat"][0],
                      markeredgecolor=t["ring"], markeredgewidth=1.3),
               Line2D([], [], marker="o", ls="", ms=10, color=t["cat"][1],
                      markeredgecolor=t["ring"], markeredgewidth=1.3),
               Line2D([], [], marker="o", ls="", ms=7, color=t["rest"])]
    leg = ax.legend(handles, [f"40S subunit ({n40})", f"60S subunit ({n60})",
                              f"other protein in the module ({len(small)})"],
                    loc="lower left", bbox_to_anchor=(-0.03, -0.02),
                    frameon=False, fontsize=10, borderpad=0)
    for tx in leg.get_texts():
        tx.set_color(t["secondary"])

    rib_in = ribo_names & set(sub)
    pairs = sum(a in rib_in and b in rib_in for a, b, _ in sub_edges)
    possible = len(rib_in) * (len(rib_in) - 1) // 2
    fig.text(0.005, 0.975, "Inside the ribosomal module",
             fontsize=17, color=t["primary"], weight="bold", ha="left", va="top")
    fig.text(0.005, 0.946,
             f"All {len(sub)} proteins of that module on a ring, with the {len(segs)} high-confidence interactions between them drawn as chords "
             f"(blue where both\nends are ribosomal). {len(ribo_names & set(sub))} are cytoplasmic ribosomal proteins, grouped by subunit; the rest are their immediate "
             f"functional neighbours —\ntranslation factors, chaperones and RNA-binding proteins. The solid block of chords across the ribosomal arc is the module's core: "
             f"{pairs:,}\nof the {possible:,} possible ribosomal pairs are linked. Top enriched term: {label or 'n/a'}.",
             fontsize=10.2, color=t["secondary"], ha="left", va="top", linespacing=1.55)
    save(fig, stem)


if __name__ == "__main__":
    sys.exit(main())
