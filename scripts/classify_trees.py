#!/usr/bin/env python3
"""classify_trees.py -- screening call for each query ORF in each KO tree (step H).
v1 2026-12-22 (written on Grace). v2 2026-12-22:
  - query tips missing from their tree (removed by trimAl) get a not_in_tree row;
  - prok_close uses the best PROKARYOTIC nr hit, with a query-coverage floor;
  - tips whose query clade joins at the midpoint root are flagged (join_at_root);
  - best prokaryotic hits in kit-contaminant genera are flagged;
  - one reconciled call per ORF is written to tree_calls_by_orf.tsv.
Python standard library only.

usage: classify_trees.py [phylo_dir] [--outdir DIR] [--nodes nodes.dmp]
                         [--seed-cache seed_taxid_lineage.csv]
  reads   <phylo_dir>/K*.treefile        IQ-TREE ML trees, UFBoot support as node labels
          <phylo_dir>/query_labels.tsv   q-label -> SequenceID, KO, lineage
          <phylo_dir>/tree_vs_nr.tsv     DIAMOND hits, best first per query (qseqid sseqid
                                         pident length evalue bitscore full_sseq staxids sscinames)
          <phylo_dir>/tree_orfs.faa      query proteins (query length for coverage)
  writes  <outdir>/tree_calls.tsv          one row per query tip per KO tree, plus not_in_tree rows
          <outdir>/tree_calls_by_orf.tsv   one reconciled call per ORF
          <outdir>/tree_calls_summary.tsv  counts of calls (tips and ORFs)
  outdir defaults to phylo_dir.

Tip labels (written by prok_origin_DH.sh phylo_trees): QUERY|lineage|q00001,
Bact|name|acc, Arch|..., Euka|..., Viru|..., NA|... (NA = nr sequence with no taxid).

Domain of an nr hit (needed for the best prokaryotic hit): from NCBI nodes.dmp when
--nodes is given (exact; on Grace use $DB_DIR/nodes.dmp). Without it, from the tip labels
of all trees, extended to other accessions with the same taxid, plus the seed-taxid cache
(--seed-cache, e.g. data/external/seed_taxid_lineage.csv). Hits whose domain stays unknown
are skipped when looking for the best prokaryotic hit; the log reports how many queries
this can affect.

Method, per query tip:
  1. Trees are midpoint-rooted.
  2. Query clade = the largest clade holding the tip and no reference (nr) sequences.
  3. Neighbourhood = the smallest clade above the query clade holding >= MIN_REFS
     references; its references give the domain mix. support = UFBoot of the node
     joining the query clade to its sister (empty when that node is the root).
  4. Outer = the references in the next clade up, outside the neighbourhood.
  call:
    eukaryotic            neighbourhood references >= FRAC eukaryotic
    prok_close            neighbourhood >= FRAC prokaryotic and best prokaryotic nr hit
                          >= PID_CLOSE % identity over >= COV_CLOSE of the query:
                          symbiont / contaminant-like
    prok_sister_shared    neighbourhood prokaryotic, query clade holds >= 2 eukaryotic
                          lineages: shared by several lineages (HGT, or one bacterium
                          assigned to several lineages)
    prok_sister           neighbourhood prokaryotic, one lineage, not close: HGT or an
                          unsequenced prokaryote; inspect the tree
    mixed                 neither domain reaches FRAC
    unresolved            fewer than MIN_REFS references in the whole tree
    not_in_tree           the tip is in query_labels.tsv but not in the tree (removed at
                          alignment trimming): not tested
    no_tree               the KO has no tree file: not tested
  supported = support >= SUPPORT (UFBoot 95 is the usual cut-off).
  kit_contaminant_genus = genus of the best prokaryotic hit when it is in Table 1 of
  Salter et al. 2014 (BMC Biol 12:87, doi:10.1186/s12915-014-0087-z), plus Cutibacterium
  (the current name of Propionibacterium acnes and relatives). Several of these genera
  also live in seawater, so the flag marks a contaminant-type genus, not proof.

Per-ORF call (tree_calls_by_orf.tsv), for ORFs in more than one KO tree:
  the call of its supported tips if they agree; "conflict" if supported tips disagree;
  with no supported tip, the shared call if all tested tips agree, else "conflict".
  not_in_tree / no_tree count only when the ORF has no tested tip.
This is a screen: look at the trees behind any call you rely on.
"""
import argparse, collections, glob, os, re, sys

MIN_REFS, FRAC, PID_CLOSE, COV_CLOSE, SUPPORT = 3, 0.8, 90.0, 0.7, 95.0
PROK = {"Bact", "Arch"}
UNTESTED = {"not_in_tree", "no_tree"}
DOMAIN_CODE = {"Bacteria": "Bact", "Archaea": "Arch", "Eukaryota": "Euka", "Viruses": "Viru"}
TAXID_DOMAIN = {"2": "Bact", "2157": "Arch", "2759": "Euka", "10239": "Viru"}

# Salter et al. 2014, Table 1 (genera detected in sequenced negative 'blank' controls),
# plus Cutibacterium (Propionibacterium acnes and relatives, renamed 2016).
KIT_GENERA = {
    # Alphaproteobacteria
    "Afipia", "Aquabacterium", "Asticcacaulis", "Aurantimonas", "Beijerinckia", "Bosea",
    "Bradyrhizobium", "Brevundimonas", "Caulobacter", "Craurococcus", "Devosia", "Hoeflea",
    "Mesorhizobium", "Methylobacterium", "Novosphingobium", "Ochrobactrum", "Paracoccus",
    "Pedomicrobium", "Phyllobacterium", "Rhizobium", "Roseomonas", "Sphingobium",
    "Sphingomonas", "Sphingopyxis",
    # Betaproteobacteria
    "Acidovorax", "Azoarcus", "Azospira", "Burkholderia", "Comamonas", "Cupriavidus",
    "Curvibacter", "Delftia", "Duganella", "Herbaspirillum", "Janthinobacterium", "Kingella",
    "Leptothrix", "Limnobacter", "Massilia", "Methylophilus", "Methyloversatilis",
    "Oxalobacter", "Pelomonas", "Polaromonas", "Ralstonia", "Schlegelella", "Sulfuritalea",
    "Undibacterium", "Variovorax",
    # Gammaproteobacteria
    "Acinetobacter", "Enhydrobacter", "Enterobacter", "Escherichia", "Nevskia", "Pseudomonas",
    "Pseudoxanthomonas", "Psychrobacter", "Stenotrophomonas", "Xanthomonas",
    # Actinobacteria
    "Aeromicrobium", "Arthrobacter", "Beutenbergia", "Brevibacterium", "Corynebacterium",
    "Curtobacterium", "Dietzia", "Geodermatophilus", "Janibacter", "Kocuria",
    "Microbacterium", "Micrococcus", "Microlunatus", "Patulibacter", "Propionibacterium",
    "Rhodococcus", "Tsukamurella", "Cutibacterium",
    # Firmicutes
    "Abiotrophia", "Bacillus", "Brevibacillus", "Brochothrix", "Facklamia", "Paenibacillus",
    "Streptococcus",
    # Bacteroidetes
    "Chryseobacterium", "Dyadobacter", "Flavobacterium", "Hydrotalea", "Niastella",
    "Olivibacter", "Pedobacter", "Wautersiella",
    # Deinococcus-Thermus
    "Deinococcus",
}


def genus_of(sci):
    w = sci.replace("[", "").replace("]", "").split()
    if not w:
        return ""
    if w[0] in ("Candidatus", "uncultured", "unclassified") and len(w) > 1:
        return w[1]
    return w[0]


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


# ---------- hit domains ----------
def load_nodes_domain(path):
    parent = {}
    with open(path) as f:
        for line in f:
            p = line.split("\t|\t", 2)
            if len(p) >= 2:
                parent[p[0]] = p[1]
    cache = {}

    def domain(taxid):
        t, walk = taxid, []
        while t not in TAXID_DOMAIN and t not in cache and t in parent and parent[t] != t and len(walk) < 200:
            walk.append(t); t = parent[t]
        d = TAXID_DOMAIN.get(t) or cache.get(t) or ""
        for x in walk:
            cache[x] = d
        return d
    return domain


TIP_RE = re.compile(r"(?:^|[(,])(Bact|Arch|Euka|Viru|NA)\|[^,():]*\|([^,():]+)")


# ---------- main ----------
def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("phylo_dir", nargs="?", default="phylo")
    ap.add_argument("--outdir", default=None)
    ap.add_argument("--nodes", default=None, help="NCBI nodes.dmp (exact hit domains)")
    ap.add_argument("--seed-cache", default=None, help="seed_taxid_lineage.csv (taxid -> domain)")
    a = ap.parse_args()
    pdir = a.phylo_dir
    outdir = a.outdir or pdir
    os.makedirs(outdir, exist_ok=True)

    labels = {}                                      # (label, ko) -> (SequenceID, lineage)
    with open(os.path.join(pdir, "query_labels.tsv")) as f:
        next(f)
        for line in f:
            lab, sid, ko, lin = (line.rstrip("\n").split("\t") + [""] * 4)[:4]
            labels[(lab, ko)] = (sid, lin)

    qlen, name = collections.Counter(), None          # query protein lengths
    faa = os.path.join(pdir, "tree_orfs.faa")
    if os.path.exists(faa):
        with open(faa) as f:
            for line in f:
                if line.startswith(">"):
                    name = line[1:].split()[0]
                elif name:
                    qlen[name] += len(line.strip().replace("*", ""))

    trees = sorted(glob.glob(os.path.join(pdir, "K*.treefile")))
    tree_kos = {os.path.basename(t).split(".")[0] for t in trees}

    # hit domains: tip labels of every tree, then taxids, then optional sources
    acc_dom = {}
    for tf in trees:
        for code, acc in TIP_RE.findall(open(tf).read()):
            if code in DOMAIN_CODE.values():
                acc_dom[acc] = code
    hits = collections.defaultdict(list)             # SequenceID -> [(pident, alen, acc, taxid, sci)]
    with open(os.path.join(pdir, "tree_vs_nr.tsv")) as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) < 6:
                continue
            taxid = p[7].split(";")[0] if len(p) > 7 else ""
            sci = p[8].split(";")[0] if len(p) > 8 else ""
            hits[p[0]].append((float(p[2]), int(p[3]), p[1], taxid, sci))
    tax_dom = {}
    if a.seed_cache and os.path.exists(a.seed_cache):
        with open(a.seed_cache) as f:
            head = f.readline().rstrip("\n").split(",")
            it, idom = head.index("seed_taxid"), head.index("seed_domain")
            for line in f:
                p = line.rstrip("\n").split(",")
                if len(p) > max(it, idom) and p[idom] in DOMAIN_CODE:
                    tax_dom[p[it]] = DOMAIN_CODE[p[idom]]
    for hl in hits.values():
        for _, _, acc, taxid, _ in hl:
            if acc in acc_dom and taxid:
                tax_dom.setdefault(taxid, acc_dom[acc])
    nodes_domain = load_nodes_domain(a.nodes) if a.nodes else None
    source = "nodes.dmp" if nodes_domain else "tree tip labels + taxids" + (" + seed cache" if a.seed_cache else "")

    def hit_domain(acc, taxid):
        if nodes_domain and taxid:
            d = nodes_domain(taxid)
            if d:
                return d
        return acc_dom.get(acc) or tax_dom.get(taxid, "")

    best, shadowed = {}, 0                           # SequenceID -> dict of best-hit fields
    for sid, hl in hits.items():
        b = {"best_hit_pident": hl[0][0], "best_hit_taxon": hl[0][4], "best_hit_acc": hl[0][2]}
        unknown_above = False
        for pid, alen, acc, taxid, sci in hl:
            d = hit_domain(acc, taxid)
            if d in PROK:
                ql = qlen.get(sid, 0)
                g = genus_of(sci)
                b.update(best_prok_pident=pid, best_prok_taxon=sci, best_prok_acc=acc,
                         best_prok_domain=d,
                         best_prok_qcov="%.2f" % min(1.0, alen / ql) if ql else "",
                         kit_contaminant_genus=g if g in KIT_GENERA else "")
                break
            if not d:
                unknown_above = True
        shadowed += unknown_above and "best_prok_pident" in b
        best[sid] = b

    cols = ["ko_id", "label", "SequenceID", "lineage", "call", "supported", "support",
            "join_at_root", "qclade_n", "qclade_lineages", "nbr_refs", "nbr_bact", "nbr_arch",
            "nbr_euka", "nbr_other", "nbr_prok_frac", "outer_refs", "outer_prok_frac",
            "tree_euka", "qlen", "best_hit_pident", "best_hit_taxon", "best_hit_acc",
            "best_prok_pident", "best_prok_qcov", "best_prok_taxon", "best_prok_acc",
            "best_prok_domain", "kit_contaminant_genus"]
    rows, seen = [], set()
    for tf in trees:
        ko = os.path.basename(tf).split(".")[0]
        nodes, root = parse_newick(open(tf).read())
        root = midpoint_root(nodes, root)
        under = {}                                   # tips under each node
        stack, order = [root], []
        while stack:
            u = stack.pop(); order.append(u); stack.extend(nodes[u]["children"])
        for u in reversed(order):
            under[u] = [t for c in nodes[u]["children"] for t in under[c]] if nodes[u]["children"] else [u]
        kind = {t: nodes[t]["name"].split("|")[0] for t in under[root]}
        nref = {u: sum(kind[t] != "QUERY" for t in under[u]) for u in under}
        tree_euka = sum(kind[t] == "Euka" for t in under[root])
        for t in under[root]:
            if kind[t] != "QUERY":
                continue
            lab = nodes[t]["name"].split("|")[-1]
            seen.add((lab, ko))
            sid, lin = labels.get((lab, ko), ("", ""))
            q = t                                    # 2. query clade
            while nodes[q]["parent"] is not None and nref[nodes[q]["parent"]] == 0:
                q = nodes[q]["parent"]
            qtips = under[q]
            qlins = sorted({nodes[x]["name"].split("|")[1] for x in qtips})
            join = nodes[q]["parent"]                # 3. neighbourhood
            at_root = join is None or nodes[join]["parent"] is None
            support = nodes[join]["support"] if join is not None else None
            n = join
            while n is not None and nref[n] < MIN_REFS and nodes[n]["parent"] is not None:
                n = nodes[n]["parent"]
            row = {"ko_id": ko, "label": lab, "SequenceID": sid, "lineage": lin,
                   "qclade_n": len(qtips), "qclade_lineages": ";".join(qlins),
                   "support": "" if support is None else "%g" % support,
                   "supported": "" if support is None else str(support >= SUPPORT).lower(),
                   "join_at_root": str(at_root).lower(), "tree_euka": tree_euka,
                   "qlen": qlen.get(sid, "")}
            bh = best.get(sid, {})
            row.update(bh)
            if n is None or nref[n] < MIN_REFS:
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
                close = (bh.get("best_prok_pident", 0) >= PID_CLOSE and
                         bh.get("best_prok_qcov", "") != "" and float(bh["best_prok_qcov"]) >= COV_CLOSE)
                if euka >= FRAC:
                    row["call"] = "eukaryotic"
                elif prok >= FRAC:
                    if close:
                        row["call"] = "prok_close"
                    elif len(qlins) >= 2:
                        row["call"] = "prok_sister_shared"
                    else:
                        row["call"] = "prok_sister"
                else:
                    row["call"] = "mixed"
            rows.append(row)
    # query tips that never made it into a tree
    for (lab, ko), (sid, lin) in sorted(labels.items()):
        if (lab, ko) in seen:
            continue
        row = {"ko_id": ko, "label": lab, "SequenceID": sid, "lineage": lin,
               "call": "not_in_tree" if ko in tree_kos else "no_tree", "qlen": qlen.get(sid, "")}
        row.update(best.get(sid, {}))
        rows.append(row)

    with open(os.path.join(outdir, "tree_calls.tsv"), "w") as out:
        out.write("\t".join(cols) + "\n")
        for row in rows:
            out.write("\t".join(str(row.get(c, "")) for c in cols) + "\n")

    # one call per ORF
    by_orf = collections.defaultdict(list)
    for row in rows:
        if row["SequenceID"]:
            by_orf[row["SequenceID"]].append(row)
    ocols = ["SequenceID", "lineage", "n_trees", "n_tested", "ko_calls", "orf_call",
             "orf_supported", "max_support", "best_hit_pident", "best_hit_taxon",
             "best_prok_pident", "best_prok_qcov", "best_prok_taxon", "kit_contaminant_genus"]
    otally = collections.Counter()
    with open(os.path.join(outdir, "tree_calls_by_orf.tsv"), "w") as out:
        out.write("\t".join(ocols) + "\n")
        for sid in sorted(by_orf):
            rs = by_orf[sid]
            tested = [r for r in rs if r["call"] not in UNTESTED]
            sup = [r for r in tested if r.get("supported") == "true"]
            if not tested:
                call, osup = rs[0]["call"], False
            else:
                calls = {r["call"] for r in (sup or tested)}
                call = calls.pop() if len(calls) == 1 else "conflict"
                osup = bool(sup) and call != "conflict"
            sups = [float(r["support"]) for r in tested if r.get("support", "") != ""]
            o = {"SequenceID": sid, "lineage": rs[0]["lineage"], "n_trees": len(rs),
                 "n_tested": len(tested),
                 "ko_calls": ";".join(f'{r["ko_id"]}:{r["call"]}' for r in rs),
                 "orf_call": call, "orf_supported": str(osup).lower(),
                 "max_support": "%g" % max(sups) if sups else ""}
            o.update({c: rs[0].get(c, "") for c in ocols[8:]})
            otally[(call, o["orf_supported"])] += 1
            out.write("\t".join(str(o.get(c, "")) for c in ocols) + "\n")

    tally = collections.Counter((r["call"], r.get("supported", "")) for r in rows)
    with open(os.path.join(outdir, "tree_calls_summary.tsv"), "w") as f:
        f.write("unit\tcall\tsupported\tn\n")
        for (c, s), n in sorted(tally.items()):
            f.write(f"tip\t{c}\t{s}\t{n}\n")
        for (c, s), n in sorted(otally.items()):
            f.write(f"orf\t{c}\t{s}\t{n}\n")

    w = sys.stderr.write
    w(f"trees: {len(trees)}; query tips: {len(rows)} "
      f"({sum(r['call'] in UNTESTED for r in rows)} not tested); ORFs: {len(by_orf)}\n")
    w(f"hit domains from: {source}; queries whose best prokaryotic hit sits below an "
      f"unknown-domain hit: {shadowed}; queries with no prokaryotic hit found: "
      f"{sum('best_prok_pident' not in b for b in best.values())}\n")
    by = collections.Counter(r["call"] for r in rows)
    for c, n in by.most_common():
        w(f"  tip  {c:20s} {n:5d}  (UFBoot >= {SUPPORT:g}: {tally[(c, 'true')]})\n")
    ob = collections.Counter()
    for (c, s), n in otally.items():
        ob[c] += n
    for c, n in ob.most_common():
        w(f"  orf  {c:20s} {n:5d}  (supported: {otally[(c, 'true')]})\n")


if __name__ == "__main__":
    main()
