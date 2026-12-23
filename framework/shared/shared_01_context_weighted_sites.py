#!/usr/bin/env python
"""
BURNER (pilota) - siti PESATI per il contesto trinucleotidico, per bin e per gene
==================================================================================
Nessuna regola della pipeline: legge genoma, GTF, eventi COSMIC, backbone e dataset, e scrive file per il pilota.

1) Sostituzioni possibili: stesse regole di compute_coding_sites.R (trascritti Ensembl_canonical, ORF = CDS +
   stop_codon, primo codone e stop = altra codificante, splicing essenziale +-1/+-2 = troncante, esclusi
   cds_start_NF / cds_end_NF / seleno). Ogni sostituzione ha un CONTESTO tra 96: trinucleotide con la base di
   riferimento portata a pirimidina (C o T) sul filamento corrispondente, e la base mutata (es. A[C>T]G).
2) PESI dai sinonimi della coorte (neutrali): per ogni contesto k
       tasso_k = (sinonime osservate_k + 0.5) / sinonime possibili_k        (0.5 = pseudoconteggio)
       peso_k  = tasso_k / tasso medio delle sinonime
   Sinonime = eventi con classe sinonima a livello di bin (stesse regole di compute_coding_mutations_counts.R,
   ipermutati esclusi). Le sinonime possibili sono contate sull'unione dei trascritti (classe piu' grave).
3) SITI PESATI: somma dei pesi delle sostituzioni possibili della classe
     per bin  (unione dei trascritti, classe piu' grave, una volta per sostituzione: come sites_* della pipeline)
     per gene e bin (trascritto canonico del gene)
CONTROLLI: i siti NON pesati per bin devono coincidere con sites_* del dataset; la base di riferimento di ogni
sinonima COSMIC deve coincidere con il genoma (le discordanze sono contate e scartate).

Uscite in --out_dir: context_weights.tsv, bin_weighted_sites.tsv (binID, wsites_syn/mis/trunc),
gene_bin_weighted_sites.tsv (gene, binID, cls, sites, wsites), log.txt
"""
import argparse, os, sys, gzip, re, itertools
import numpy as np, pandas as pd

p = argparse.ArgumentParser()
for k in ("genome", "gtf", "backbone", "events", "dataset"): p.add_argument(f"--{k}", required=True)
p.add_argument("--hypermutator_max", default="3000"); p.add_argument("--pseudocount", type=float, default=0.5)
p.add_argument("--out_dir", default="context_weighted_sites")
a = p.parse_args(); os.makedirs(a.out_dir, exist_ok=True)
LOG = []
def log(m): print(m, file=sys.stderr); LOG.append(str(m))
strip = lambda x: re.sub("^chr", "", str(x))
B = "ACGT"; BI = {b: i for i, b in enumerate(B)}; COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}

# ---------------- contesti (96) ----------------
CTX = []
for l in B:
    for ref in "CT":
        for r in B:
            for alt in B:
                if alt != ref: CTX.append(f"{l}[{ref}>{alt}]{r}")
CTX_I = {c: i for i, c in enumerate(CTX)}; assert len(CTX) == 96
# tabella vettoriale: codice (sinistra, ref, destra, alt) in basi 0..3 -> indice di contesto
LUT_CTX = np.full((4, 4, 4, 4), -1, np.int16)
for l, ref, r, alt in itertools.product(range(4), repeat=4):
    if ref == alt: continue
    L, R_, Rf, Al = B[l], B[r], B[ref], B[alt]
    if Rf in "AG":                                                   # porta a pirimidina: complemento inverso
        L, Rf, R_, Al = COMP[B[r]], COMP[Rf], COMP[B[l]], COMP[Al]
    LUT_CTX[l, ref, r, alt] = CTX_I[f"{L}[{Rf}>{Al}]{R_}"]
def context_index(seq_arr, pos, alt):
    """seq_arr: basi del cromosoma come codici 0..3 (4 = N); pos 1-based; alt codice 0..3 (filamento +)."""
    l, ref, r = seq_arr[pos - 2], seq_arr[pos - 1], seq_arr[pos]
    bad = (l > 3) | (ref > 3) | (r > 3)
    out = LUT_CTX[np.minimum(l, 3), np.minimum(ref, 3), np.minimum(r, 3), alt]
    return np.where(bad, -1, out)

# ---------------- GTF ----------------
tx_gene, tx_tags, tx_strand, tx_chr, rows = {}, {}, {}, {}, []
with gzip.open(a.gtf, "rt") as f:
    for line in f:
        if line.startswith("#"): continue
        t = line.rstrip("\n").split("\t")
        if t[2] not in ("transcript", "exon", "CDS", "stop_codon"): continue
        m = re.search(r'transcript_id "([^".]+)', t[8])
        if not m: continue
        tx = m.group(1)
        if t[2] == "transcript":
            g = re.search(r'gene_name "([^"]+)"', t[8]); tx_gene[tx] = g.group(1) if g else tx
            tx_tags[tx] = set(re.findall(r'tag "([^"]+)"', t[8])); tx_strand[tx] = t[6]; tx_chr[tx] = strip(t[0])
        else:
            rows.append((tx, t[2], int(t[3]), int(t[4])))
canon = {tx for tx, tg in tx_tags.items() if "Ensembl_canonical" in tg}
G = pd.DataFrame(rows, columns=["tx", "type", "start", "end"]); del rows
use = {tx for tx in canon if tx in set(G.loc[G["type"] == "CDS", "tx"])}
n0 = len(use); use = {tx for tx in use if not ({"cds_start_NF", "cds_end_NF", "seleno"} & tx_tags[tx])}
log(f"trascritti canonici con CDS: {n0}; esclusi (CDS incompleta o selenoproteina): {n0 - len(use)}")
G = G[G["tx"].isin(use)]

# ---------------- genoma (codici 0..3, N = 4) ----------------
CODE = np.full(256, 4, np.uint8)
for b, i in BI.items(): CODE[ord(b)] = i; CODE[ord(b.lower())] = i
GEN = {}
cur, buf = None, []
need = {tx_chr[t] for t in use}
with open(a.genome) as f:
    for line in f:
        if line.startswith(">"):
            if cur in need: GEN[cur] = CODE[np.frombuffer("".join(buf).encode(), np.uint8)]
            cur = strip(line[1:].split()[0]); buf = []
        elif cur in need: buf.append(line.strip())
if cur in need: GEN[cur] = CODE[np.frombuffer("".join(buf).encode(), np.uint8)]
log(f"cromosomi letti dal genoma: {len(GEN)}")

# ---------------- codice genetico e classificazione (come compute_coding_sites.R) ----------------
GC = {"".join(c): aa for c, aa in zip(itertools.product("TCAG", repeat=3), "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")}
LUT = np.zeros((4, 4, 4, 3, 4, 3), np.int8)                 # [b1,b2,b3, posizione, alt, contesto codone] -> gravita'
for c1, c2, c3 in itertools.product(range(4), repeat=3):
    cod = B[c1] + B[c2] + B[c3]
    for pp in range(3):
        for al in range(4):
            if cod[pp] == B[al]: continue
            alt = cod[:pp] + B[al] + cod[pp + 1:]
            for cx in range(3):
                LUT[c1, c2, c3, pp, al, cx] = 3 if (cx > 0 or GC[cod] == "*") else 5 if GC[alt] == "*" else 2 if GC[alt] == GC[cod] else 4
def tx_sites(tx, d):
    seq = GEN.get(tx_chr[tx])
    if seq is None: return None
    orf = d[d["type"].isin(["CDS", "stop_codon"])]
    pos = np.unique(np.concatenate([np.arange(s, e + 1) for s, e in zip(orf["start"], orf["end"])]))
    if len(pos) % 3 or len(pos) < 6: return None
    minus = tx_strand[tx] == "-"
    tpos = pos[::-1] if minus else pos
    b = seq[tpos - 1].astype(np.int16)
    if (b > 3).any(): return None
    if minus: b = 3 - b                                            # complemento (A0<->T3, C1<->G2)
    L = len(b); ncod = L // 3
    cb = b.reshape(ncod, 3); ci = np.repeat(np.arange(ncod), 3); pin = np.tile(np.arange(3), ncod)
    cx = np.zeros(ncod, int); cx[0] = 1; cx[-1] = 2
    P = np.repeat(tpos, 4); At = np.tile(np.arange(4), L); keep = At != np.repeat(b, 4)
    sev = LUT[cb[ci, 0].repeat(4), cb[ci, 1].repeat(4), cb[ci, 2].repeat(4), pin.repeat(4), At, cx[ci].repeat(4)]
    Ag = (3 - At) if minus else At
    out_p, out_a, out_s = [P[keep]], [Ag[keep]], [sev[keep]]
    ex = d[d["type"] == "exon"].sort_values("start"); es, ee = ex["start"].to_numpy(), ex["end"].to_numpy()
    for j in range(len(es) - 1):
        i1, i2 = ee[j] + 1, es[j + 1] - 1
        if i2 - i1 + 1 < 4: continue
        sp = np.array([i1, i1 + 1, i2 - 1, i2]); ref = seq[sp - 1]
        Pp = np.repeat(sp, 4); Aa = np.tile(np.arange(4), 4); k = Aa != np.repeat(ref, 4)
        out_p.append(Pp[k]); out_a.append(Aa[k]); out_s.append(np.full(k.sum(), 5, np.int8))
    return np.concatenate(out_p), np.concatenate(out_a), np.concatenate(out_s).astype(np.int8)

# ---------------- bin ----------------
bb = pd.read_csv(a.backbone, sep="\t", header=None, usecols=[0, 1, 2, 3], names=["chr", "start", "end", "binID"], dtype={"chr": str, "binID": str})
bb["chr"] = bb["chr"].map(strip); bb["start"] += 1; bb = bb.reset_index(drop=True)
BB = {ch: (b["start"].to_numpy(), b["end"].to_numpy(), b.index.to_numpy()) for ch, b in bb.sort_values(["chr", "start"]).groupby("chr")}
def to_bin(ch, pos):
    if ch not in BB: return np.full(len(pos), -1)
    s, e, ix = BB[ch]; i = np.searchsorted(s, pos, side="right") - 1
    ok = (i >= 0) & (pos <= e[np.clip(i, 0, None)]); return np.where(ok, ix[np.clip(i, 0, None)], -1)

# ---------------- sostituzioni possibili: per gene e (unione) per bin ----------------
CLS = {2: 0, 4: 1, 5: 2}; CLS_NAME = ["syn", "mis", "trunc"]
CLS_ARR = np.full(8, -1, np.int64); CLS_ARR[2], CLS_ARR[4], CLS_ARR[5] = 0, 1, 2      # gravita' -> classe (vettoriale, anche su array vuoti)
genes = sorted({tx_gene[t] for t in use}); GI = {g: i for i, g in enumerate(genes)}
gene_parts = []                                     # (gene idx, bin, classe, contesto) per sostituzione nel gene
union = {}
n_bad = 0
for tx, d in G.groupby("tx"):
    r = tx_sites(tx, d)
    if r is None: n_bad += 1; continue
    P, A_, S = r; ch = tx_chr[tx]
    key = P.astype(np.int64) * 4 + A_
    k_u, inv = np.unique(key, return_inverse=True); s_u = np.zeros(len(k_u), np.int8); np.maximum.at(s_u, inv, S)
    union.setdefault(ch, []).append((k_u, s_u))
    m = np.isin(s_u, [2, 4, 5]); k_u, s_u = k_u[m], s_u[m]
    ctx = context_index(GEN[ch], k_u // 4, (k_u % 4).astype(np.int16)); bins = to_bin(ch, k_u // 4)
    ok = (ctx >= 0) & (bins >= 0)
    if not ok.any(): continue                                      # nessun sito valido nei bin (es. regione esclusa dal backbone)
    gene_parts.append(np.c_[np.full(ok.sum(), GI[tx_gene[tx]]), bins[ok], CLS_ARR[s_u[ok]], ctx[ok]].astype(np.int64))
log(f"trascritti esclusi (ORF non multipla di 3, basi non ACGT, cromosoma assente): {n_bad}")
GP = np.concatenate(gene_parts); del gene_parts
bin_ctx = np.zeros((len(bb), 3, 96), np.int64); bin_sites_unw = np.zeros((len(bb), 3), np.int64)
for ch, parts in union.items():
    k = np.concatenate([x[0] for x in parts]); s = np.concatenate([x[1] for x in parts])
    o = np.lexsort((-s, k)); k, s = k[o], s[o]; first = np.r_[True, k[1:] != k[:-1]]; k, s = k[first], s[first]
    m = np.isin(s, [2, 4, 5]); k, s = k[m], s[m]
    bins = to_bin(ch, k // 4); c = CLS_ARR[s]
    for j in range(3): bin_sites_unw[:, j] += np.bincount(bins[(c == j) & (bins >= 0)], minlength=len(bb))
    ctx = context_index(GEN[ch], k // 4, (k % 4).astype(np.int16)); ok = (ctx >= 0) & (bins >= 0)
    np.add.at(bin_ctx, (bins[ok], c[ok], ctx[ok]), 1)
del union

# ---------------- controllo: siti non pesati = sites_* della pipeline ----------------
D = pd.read_csv(a.dataset, sep="\t", dtype={"binID": str}, usecols=lambda c: c == "binID" or c.startswith(("sites_", "mut_n_"))).set_index("binID")
ids = bb["binID"].to_numpy(); common = np.isin(ids, D.index)
for j, c in enumerate(CLS_NAME):
    pipe = D[f"sites_{c}"].reindex(ids).fillna(0).to_numpy(np.int64)
    nd = int((bin_sites_unw[common, j] != pipe[common]).sum())
    log(f"COERENZA siti {c:5s}: bin diversi {nd} su {int(common.sum())}; totale qui {int(bin_sites_unw[common, j].sum())}, pipeline {int(pipe[common].sum())}")

# ---------------- sinonime osservate per contesto (regole dei conteggi) ----------------
TR = {"stop_gained", "splice_acceptor_variant", "splice_donor_variant"}; MI = {"missense_variant"}
OT = {"start_lost", "stop_lost", "stop_retained_variant", "coding_sequence_variant", "protein_altering_variant",
      "incomplete_terminal_codon_variant", "start_retained_variant"}
SY = {"synonymous_variant"}; IN = {"frameshift_variant", "inframe_insertion", "inframe_deletion"}
def sev_of(dsc):
    t = set(str(dsc).split(",")); return 5 if t & TR else 4 if t & MI else 3 if t & OT else 2 if t & SY else 1
cols = ["COSMIC_SAMPLE_ID", "GENOMIC_MUTATION_ID", "CHROMOSOME", "GENOME_START", "GENOME_STOP", "TRANSCRIPT_ACCESSION",
        "MUTATION_DESCRIPTION", "GENOMIC_WT_ALLELE", "GENOMIC_MUT_ALLELE"]
R = pd.read_csv(a.events, sep="\t", dtype=str, quoting=3, usecols=cols, keep_default_na=False)
R["mut_id"] = np.where(R["GENOMIC_MUTATION_ID"] == "", R["CHROMOSOME"] + ":" + R["GENOME_START"] + ":" + R["GENOME_STOP"], R["GENOMIC_MUTATION_ID"])
R["pos"] = pd.to_numeric(R["GENOME_START"], errors="coerce"); R["stop"] = pd.to_numeric(R["GENOME_STOP"], errors="coerce")
R = R[R["pos"].notna() & (R["COSMIC_SAMPLE_ID"] != "")]
ud = pd.Series(R["MUTATION_DESCRIPTION"].unique())
R["sev"] = R["MUTATION_DESCRIPTION"].map(dict(zip(ud, ud.map(sev_of))))
R["coding_any"] = R["MUTATION_DESCRIPTION"].map(dict(zip(ud, ud.map(lambda x: bool(set(str(x).split(",")) & (TR | MI | OT | SY | IN))))))
R["snv"] = (R["pos"] == R["stop"]) & R["GENOMIC_WT_ALLELE"].str.upper().isin(set(B)) & R["GENOMIC_MUT_ALLELE"].str.upper().isin(set(B))
ps = R.groupby(["COSMIC_SAMPLE_ID", "mut_id"])["coding_any"].any().groupby(level=0).sum()
if str(a.hypermutator_max).lower() not in ("none", ""):
    keep = set(ps[ps <= float(a.hypermutator_max)].index); log(f"campioni: {len(ps)}, esclusi come ipermutati: {len(ps) - len(keep)}")
    R = R[R["COSMIC_SAMPLE_ID"].isin(keep)]
R["canon"] = R["TRANSCRIPT_ACCESSION"].str.split(".").str[0].isin(canon)
ev = R.groupby(["COSMIC_SAMPLE_ID", "mut_id"], sort=False).agg(chr=("CHROMOSOME", "first"), pos=("pos", "first"), snv=("snv", "first"),
        wt=("GENOMIC_WT_ALLELE", "first"), mt=("GENOMIC_MUT_ALLELE", "first")).reset_index()
sv = R[R["canon"]].groupby(["COSMIC_SAMPLE_ID", "mut_id"])["sev"].max()
ev["sev"] = sv.reindex(pd.MultiIndex.from_frame(ev[["COSMIC_SAMPLE_ID", "mut_id"]])).fillna(0).astype(int).to_numpy()
ev = ev[ev["snv"] & (ev["sev"] == 2)].copy(); ev["chr"] = ev["chr"].map(strip); del R
obs = np.zeros(96, np.int64); n_mismatch = n_noctx = n_nobin = 0
for ch, e in ev.groupby("chr"):
    if ch not in GEN: n_noctx += len(e); continue
    pos = e["pos"].to_numpy(np.int64); ref = GEN[ch][pos - 1]
    wt = e["wt"].str.upper().map(BI).to_numpy(); mt = e["mt"].str.upper().map(BI).to_numpy()
    ok = ref == wt; n_mismatch += int((~ok).sum())
    inb = to_bin(ch, pos) >= 0; n_nobin += int((ok & ~inb).sum()); ok &= inb
    ctx = context_index(GEN[ch], pos[ok], mt[ok].astype(np.int16)); n_noctx += int((ctx < 0).sum())
    np.add.at(obs, ctx[ctx >= 0], 1)
log(f"sinonime usate per i pesi: {int(obs.sum())}; scartate: base di riferimento diversa dal genoma {n_mismatch}, "
    f"fuori dai bin {n_nobin}, contesto con N {n_noctx}")

# ---------------- pesi ----------------
poss = bin_ctx[:, 0, :].sum(axis=0)                              # sinonime possibili per contesto (unione, nei bin)
rate = np.where(poss > 0, (obs + a.pseudocount) / np.maximum(poss, 1), np.nan)
mean_rate = obs.sum() / poss.sum()
w = np.where(np.isfinite(rate), rate / mean_rate, 1.0)
W = pd.DataFrame({"context": CTX, "syn_observed": obs, "syn_possible": poss, "rate": rate, "weight": w})
W.to_csv(f"{a.out_dir}/context_weights.tsv", sep="\t", index=False)
log("contesti con peso piu' alto e piu' basso:\n" + W.sort_values("weight", ascending=False).iloc[[0, 1, 2, 3, 4, -3, -2, -1]].round(4).to_string(index=False))

# ---------------- siti pesati ----------------
wb = (bin_ctx * w[None, None, :]).sum(axis=2)
out = pd.DataFrame({"binID": ids, **{f"wsites_{c}": wb[:, j] for j, c in enumerate(CLS_NAME)}})
out.to_csv(f"{a.out_dir}/bin_weighted_sites.tsv", sep="\t", index=False)
gdf = pd.DataFrame(GP, columns=["g", "bin", "cls", "ctx"]); gdf["w"] = w[gdf["ctx"].to_numpy()]
agg = gdf.groupby(["g", "bin", "cls"]).agg(sites=("w", "size"), wsites=("w", "sum")).reset_index()
agg["gene"] = np.array(genes)[agg["g"]]; agg["binID"] = ids[agg["bin"]]; agg["cls"] = np.array(CLS_NAME)[agg["cls"]]
agg[["gene", "binID", "cls", "sites", "wsites"]].to_csv(f"{a.out_dir}/gene_bin_weighted_sites.tsv", sep="\t", index=False)
for j, c in enumerate(CLS_NAME):
    log(f"siti {c:5s}: non pesati {int(bin_sites_unw[:, j].sum())}, pesati {wb[:, j].sum():.0f} (rapporto {wb[:, j].sum() / max(bin_sites_unw[:, j].sum(), 1):.3f})")
open(f"{a.out_dir}/log.txt", "w").write("\n".join(LOG) + "\n")
print(f"Output in {a.out_dir}/", file=sys.stderr)