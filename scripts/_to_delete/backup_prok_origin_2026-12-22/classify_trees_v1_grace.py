#!/usr/bin/env python3
"""classify_trees.py -- screening call for each query ORF in each KO tree (step H).
2026-12-22. No libraries needed beyond the Python standard library.

usage: classify_trees.py [phylo_dir] > /dev/null
  reads   <phylo_dir>/K*.treefile        IQ-TREE ML trees, UFBoot support as node labels
          <phylo_dir>/query_labels.tsv   q-label -> SequenceID, KO, lineage
          <phylo_dir>/tree_vs_nr.tsv     DIAMOND hits (best hit per query = first line)
  writes  <phylo_dir>/tree_calls.tsv     one row per query tip per KO tree
          <phylo_dir>/tree_calls_summary.tsv   counts of calls

Tip labels (written by prok_origin_DH.sh phylo_trees): QUERY|lineage|q00001,
Bact|name|acc, Arch|..., Euka|..., Viru|..., NA|... (NA = nr sequence with no taxid).

Method, per query tip:
  1. Trees are midpoint-rooted.
  2. Query clade = the largest clade holding the tip and no reference (nr) sequences.
  3. Neighbourhood = the smallest clade above the query clade holding >= MIN_REFS
     references; its references give the domain mix. support = UFBoot of the node
     joining the query clade to its sister.
  4. Outer = the references in the next clade up, outside the neighbourhood.
  call:
    eukaryotic            neighbourhood references >= FRAC eukaryotic
    prok_close            neighbourhood >= FRAC prokaryotic and best nr hit >= PID_CLOSE %
                          identity: symbiont / contaminant-like
    prok_sister_shared    neighbourhood prokaryotic, query clade holds >= 2 eukaryotic
                          lineages: HGT candidate shared by several lineages
    prok_sister           neighbourhood prokaryotic, one lineage, < PID_CLOSE identity:
                          HGT or divergent symbiont; inspect the tree
    mixed                 neither domain reaches FRAC
    unresolved            fewer than MIN_REFS references in the whole tree
  supported = support >= SUPPORT (UFBoot 95 is the usual cut-off).
This is a screen: look at the trees behind any call you rely on.
"""
import collections, glob, os, sys

MIN_REFS, FRAC, PID_CLOSE, SUPPORT = 3, 0.8, 90.0, 95.0
PROK = {"Bact", "Arch"}


# ---------- Newick ----------
def parse_newick(s):
    """Return (nodes, root). nodes[i] = dict(name, length, support, children, parent)."""
    s = s.strip().rstrip(";")
    nodes, i = [], 0

    def new(parent):
        nodes.append({"name": "", "length": 0.0, "support": None, "children": [], "parent": parent})
        n = len(nodes) - 1
        if parent is not None:
            nodes[parent]["children"].append(n)
        return n

    root = new(None)
    cur = root
    while i < len(s):
        c = s[i]
        if c == "(":
            cur = new(cur); i += 1; continue           # descend to a new first child
        if c == ",":
            cur = new(nodes[cur]["parent"]); i += 1; continue   # next sibling
        if c == ")":
            cur = nodes[cur]["parent"]; i += 1; continue        # back up; label follows
        # label and/or :length
        j = i
        while j < len(s) and s[j] not in ",():":
            j += 1
        lab = s[i:j]
        if lab:
            if nodes[cur]["children"]:
                try:
                    nodes[cur]["support"] = float(lab.split("/")[-1])
                except ValueError:
                    nodes[cur]["name"] = lab
            else:
                nodes[cur]["name"] = lab
        i = j
        if i < len(s) and s[i] == ":":
            j = i + 1
            while j < len(s) and s[j] not in ",()":
                j += 1
            nodes[cur]["length"] = float(s[i + 1:j] or 0)
            i = j
    return nodes, root


def midpoint_root(nodes, root):
    """Re-root at the midpoint of the longest tip-to-tip path. Supports stay on their edges."""
    adj = collections.defaultdict(list)          # node -> [(nbr, length, support of edge)]
    for n, d in enumerate(nodes):
        p = d["parent"]
        if p is not None:
            adj[n].append((p, d["length"], d["support"]))
            adj[p].append((n, d["length"], d["support"]))
    tips = [n for n, d in enumerate(nodes) if not d["children"]]

    def farthest(src):
        dist, prev, todo = {src: 0.0}, {src: None}, [src]
        while todo:
            u = todo.pop()
            for v, l, _ in adj[u]:
                if v not in dist:
                    dist[v], prev[v] = dist[u] + l, u
                    todo.append(v)
        far = max(tips, key=lambda t: dist[t])
        return far, dist, prev

    a, _, _ = farthest(tips[0])
    b, dist, prev = farthest(a)
    half, path, u = dist[b] / 2, [], b
    while u is not None:
        path.append(u); u = prev[u]
    path.reverse()                                   # a ... b
    # edge (x, y) on the path where the midpoint falls
    for x, y in zip(path, path[1:]):
        if dist[y] >= half:
            break
    elen = next(l for v, l, _ in adj[x] if v == y)
    esup = next(s for v, _, s in adj[x] if v == y)
    # new root node r splitting edge x-y
    r = len(nodes)
    nodes.append({"name": "", "length": 0.0, "support": None, "children": [], "parent": None})
    adj[x] = [e for e in adj[x] if e[0] != y] + [(r, half - dist[x], esup)]
    adj[y] = [e for e in adj[y] if e[0] != x] + [(r, dist[y] - half, esup)]
    adj[r] = [(x, half - dist[x], esup), (y, dist[y] - half, esup)]
    # re-orient from r
    for d in nodes:
        d["children"], d["parent"] = [], None
    seen, todo = {r}, [r]
    while todo:
        u = todo.pop()
        for v, l, sup in adj[u]:
            if v not in seen:
                seen.add(v)
                nodes[v]["parent"], nodes[v]["length"] = u, l
                nodes[v]["support"] = sup if len(adj[v]) > 1 else None   # internal nodes only
                nodes[u]["children"].append(v)
                todo.append(v)
    # the old root (a trifurcation) may now be a unary node: harmless for clade counts
    return r


# ---------- inputs ----------
def main(pdir):
    labels = {}                                      # (label, ko) -> (SequenceID, lineage)
    with open(os.path.join(pdir, "query_labels.tsv")) as f:
        next(f)
        for line in f:
            lab, sid, ko, lin = (line.rstrip("\n").split("\t") + [""] * 4)[:4]
            labels[(lab, ko)] = (sid, lin)
    best = {}                                        # SequenceID -> (pident, taxon, accession)
    with open(os.path.join(pdir, "tree_vs_nr.tsv")) as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if p[0] not in best:
                best[p[0]] = (float(p[2]), p[8].split(";")[0] if len(p) > 8 else "", p[1])

    out = open(os.path.join(pdir, "tree_calls.tsv"), "w")
    cols = ["ko_id", "label", "SequenceID", "lineage", "call", "supported", "support",
            "qclade_n", "qclade_lineages", "nbr_refs", "nbr_bact", "nbr_arch", "nbr_euka",
            "nbr_other", "nbr_prok_frac", "outer_refs", "outer_prok_frac",
            "tree_euka", "best_hit_pident", "best_hit_taxon", "best_hit_acc"]
    out.write("\t".join(cols) + "\n")
    tally = collections.Counter()
    trees = sorted(glob.glob(os.path.join(pdir, "K*.treefile")))
    for tf in trees:
        ko = os.path.basename(tf).split(".")[0]
        nodes, root = parse_newick(open(tf).read())
        root = midpoint_root(nodes, root)
        # tips under each node
        under = {}
        def collect(n):
            stack, order = [n], []
            while stack:
                u = stack.pop(); order.append(u); stack.extend(nodes[u]["children"])
            for u in reversed(order):
                if nodes[u]["children"]:
                    under[u] = [t for c in nodes[u]["children"] for t in under[c]]
                else:
                    under[u] = [u]
        collect(root)
        kind = {t: nodes[t]["name"].split("|")[0] for t in under[root]}
        nrefs = lambda n: sum(kind[t] != "QUERY" for t in under[n])
        tree_euka = sum(kind[t] == "Euka" for t in under[root])
        for t in under[root]:
            if kind[t] != "QUERY":
                continue
            lab = nodes[t]["name"].split("|")[-1]
            sid, lin = labels.get((lab, ko), ("", ""))
            # 2. query clade
            q = t
            while nodes[q]["parent"] is not None and nrefs(nodes[q]["parent"]) == 0:
                q = nodes[q]["parent"]
            qtips = under[q]
            qlins = sorted({nodes[x]["name"].split("|")[1] for x in qtips})
            # 3. neighbourhood
            join = nodes[q]["parent"]
            support = nodes[join]["support"] if join is not None else None   # clade query + sister
            n = join
            while n is not None and nrefs(n) < MIN_REFS and nodes[n]["parent"] is not None:
                n = nodes[n]["parent"]
            row = {"ko_id": ko, "label": lab, "SequenceID": sid, "lineage": lin,
                   "qclade_n": len(qtips), "qclade_lineages": ";".join(qlins),
                   "support": "" if support is None else "%g" % support,
                   "supported": "" if support is None else str(support >= SUPPORT).lower(),
                   "tree_euka": tree_euka}
            bh = best.get(sid)
            row.update(best_hit_pident=bh[0] if bh else "", best_hit_taxon=bh[1] if bh else "",
                       best_hit_acc=bh[2] if bh else "")
            if n is None or nrefs(n) < MIN_REFS:
                row["call"] = "unresolved"
            else:
                k = collections.Counter(kind[x] for x in under[n] if kind[x] != "QUERY")
                tot = sum(k.values())
                prok = (k["Bact"] + k["Arch"]) / tot
                euka = k["Euka"] / tot
                outer = nodes[n]["parent"]
                if outer is not None:
                    inner = set(under[n])
                    ok = [kind[x] for x in under[outer] if x not in inner and kind[x] != "QUERY"]
                    row["outer_refs"] = len(ok)
                    row["outer_prok_frac"] = "%.2f" % (sum(x in PROK for x in ok) / len(ok)) if ok else ""
                row.update(nbr_refs=tot, nbr_bact=k["Bact"], nbr_arch=k["Arch"], nbr_euka=k["Euka"],
                           nbr_other=tot - k["Bact"] - k["Arch"] - k["Euka"],
                           nbr_prok_frac="%.2f" % prok)
                if euka >= FRAC:
                    row["call"] = "eukaryotic"
                elif prok >= FRAC:
                    if bh and bh[0] >= PID_CLOSE:
                        row["call"] = "prok_close"
                    elif len(qlins) >= 2:
                        row["call"] = "prok_sister_shared"
                    else:
                        row["call"] = "prok_sister"
                else:
                    row["call"] = "mixed"
            tally[(row["call"], row["supported"])] += 1
            out.write("\t".join(str(row.get(c, "")) for c in cols) + "\n")
    out.close()
    with open(os.path.join(pdir, "tree_calls_summary.tsv"), "w") as f:
        f.write("call\tsupported\tn\n")
        for (c, s), n in sorted(tally.items()):
            f.write(f"{c}\t{s}\t{n}\n")
    sys.stderr.write(f"trees: {len(trees)}; query tips classified: {sum(tally.values())}\n")
    by = collections.Counter()
    for (c, s), n in tally.items():
        by[c] += n
    for c, n in by.most_common():
        sup = tally[(c, "true")]
        sys.stderr.write(f"  {c:20s} {n:5d}  (UFBoot >= {SUPPORT:g}: {sup})\n")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "phylo")
