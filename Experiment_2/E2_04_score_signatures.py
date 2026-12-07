r"""
E2_04_score_signatures.py  -  Experiment 2, step 4: score EVERY LINCS drug signature against
EVERY fingerprint (the long step).

For each of the 720,216 drug signatures and each of the 10 fingerprints it computes 3 scores.
In all three, NEGATIVE = the drug pushes genes the OPPOSITE way to FRDA (= reversal = good).

  1. WTCS  (CMap "weighted connectivity score", Subramanian et al., Cell 2017)
       - the drug's genes (BING space, 10,174 genes) are sorted from most raised to most lowered;
       - ES_up   = where the fingerprint's UP list falls in that order (+ near the top, - near the bottom),
         ES_down = the same for the DOWN list (weighted Kolmogorov-Smirnov running sum, weight = |z|);
       - WTCS = (ES_up - ES_down) / 2 when the two have opposite signs, otherwise 0.
       E2_05 turns WTCS into NCS (divides by the average size within the cell line), as CMap does.
  2. Spearman correlation, BING genes   (drug z-scores vs fingerprint scores, genes both have)
  3. Spearman correlation, landmark genes only (the 978 genes LINCS actually measured)

The big file is read CHUNK signatures at a time (E2_00_settings, default 4,000 = ~200 MB).
Each finished chunk is saved in Tables\E2_04_parts\, so if the run stops (or you stop it), just
run it again: it carries on from where it stopped. When all chunks are done it joins them and
deletes the parts folder.

Reads   the .gctx, Tables\E2_02_query_genes.csv, Tables\E2_02_fingerprint_vectors.csv,
        Raw Data\LINCS2020\geneinfo_beta.txt
Writes  Tables\E2_04_signature_scores.npz      (all scores as arrays, fast to load; used by E2_05)
        Tables\E2_04_signature_scores.csv.gz   (the same as a table: sig_id + 30 score columns)
        Tables\E2_04_run_log.txt

Run:  %run "F:\FRDA\Experiments\Experiment_2\Python codes\E2_04_score_signatures.py"
Time: long - E2_01 printed the reading time; the scoring adds more. It prints its progress
      and an estimate of the time left every 10 chunks.
"""
import sys
import shutil
import importlib
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import E2_00_settings
importlib.reload(E2_00_settings)
from E2_00_settings import *  # noqa

LOG = TABLES / "E2_04_run_log.txt"


def ranks_desc(Z):
    """Rank of every gene within each row, 0 = most raised (largest z)."""
    order = np.argsort(-Z, axis=1, kind="quicksort")
    R = np.empty(order.shape, dtype=np.int32)
    np.put_along_axis(R, order, np.broadcast_to(np.arange(Z.shape[1], dtype=np.int32), Z.shape), axis=1)
    return R


def enrichment(R, W, S, N):
    """Weighted KS enrichment score (CMap/GSEA, weight p=1) of gene set S (column positions)
    in each row. R = ranks (0 = top), W = |z|, N = number of genes ranked."""
    k = len(S)
    P = R[:, S]
    Wk = W[:, S]
    o = np.argsort(P, axis=1)
    P = np.take_along_axis(P, o, 1).astype(np.float64)
    Wk = np.take_along_axis(Wk, o, 1).astype(np.float64)
    NR = Wk.sum(1, keepdims=True)
    NR[NR == 0] = np.nan
    cw = np.cumsum(Wk, 1) / NR                     # share of hit weight reached at each hit
    miss = (P - np.arange(k)[None, :]) / (N - k)   # share of misses passed before each hit
    dplus = cw - miss                              # running sum just after each hit
    dminus = (cw - Wk / NR) - miss                 # running sum just before each hit
    mx = dplus.max(1)
    mn = np.minimum(dminus.min(1), 0.0)
    return np.where(mx >= -mn, mx, mn)


def spearman_rows(Z, q_centered, q_norm):
    """Spearman correlation of each row of Z with a fixed vector (already ranked, centred)."""
    m = Z.shape[1]
    order = np.argsort(Z, axis=1, kind="quicksort")
    R = np.empty(order.shape, dtype=np.float32)
    np.put_along_axis(R, order, np.broadcast_to(np.arange(m, dtype=np.float32), Z.shape), axis=1)
    R -= (m - 1) / 2.0
    r_norm = np.sqrt(m * (m * m - 1) / 12.0)
    return (R @ q_centered) / (r_norm * q_norm)


if __name__ == "__main__":
    banner("E2_04  Score every signature  " + stamp())
    f, mat, genes, sigs = open_gctx()
    n_sig, n_gene = mat.shape
    gpos = pd.Series(np.arange(n_gene), index=genes)
    gi = read_geneinfo().set_index("gene_id")
    fs = gi["feature_space"].reindex(genes).values
    bing_cols = np.where(np.isin(fs, SPACE_BING))[0]
    lm_cols = np.where(np.isin(fs, SPACE_LM))[0]
    bpos = pd.Series(np.arange(len(bing_cols)), index=genes[bing_cols])   # gene -> position in BING block
    Nb = len(bing_cols)

    q = pd.read_csv(TABLES / "E2_02_query_genes.csv")
    V = pd.read_csv(TABLES / "E2_02_fingerprint_vectors.csv", index_col="gene_id")
    fps = list(FINGERPRINTS)

    # Query sets (positions inside the BING block) -- None if too small.
    qsets = {}
    for fp in fps:
        up = q[(q.fingerprint == fp) & (q.direction == "up")]["gene_id"]
        dn = q[(q.fingerprint == fp) & (q.direction == "down")]["gene_id"]
        if len(up) >= MIN_QUERY and len(dn) >= MIN_QUERY:
            qsets[fp] = (bpos.reindex(up).dropna().astype(int).values,
                         bpos.reindex(dn).dropna().astype(int).values)
        else:
            qsets[fp] = None

    # Correlation targets: (gctx columns, centred ranks of fingerprint scores, norm), per space.
    ctarget = {}
    for space_name, cols in (("bing", bing_cols), ("lm", lm_cols)):
        for fp in fps:
            v = V[fp].dropna()
            keep = cols[np.isin(genes[cols], v.index.values)]
            qr = v.reindex(genes[keep]).rank().values.astype(np.float64)
            qc = (qr - qr.mean()).astype(np.float32)
            ctarget[(space_name, fp)] = (keep, qc, float(np.sqrt((qc.astype(np.float64) ** 2).sum())))

    for fp in fps:
        log(f"{fp:18s} WTCS: {'up %d / down %d genes' % tuple(map(len, qsets[fp])) if qsets[fp] else 'not computed (list too small)'}"
            f"; Spearman genes: BING {len(ctarget[('bing', fp)][0]):,}, landmark {len(ctarget[('lm', fp)][0]):,}", LOG)

    # Resume support: parts are only reused if the inputs are unchanged.
    key = file_hash([TABLES / "E2_02_query_genes.csv", TABLES / "E2_02_fingerprint_vectors.csv"]) + f"_{CHUNK}_{n_sig}"
    PARTS.mkdir(parents=True, exist_ok=True)
    keyfile = PARTS / "inputs_key.txt"
    if keyfile.exists() and keyfile.read_text().strip() != key:
        log("Inputs changed since the saved parts were made: deleting old parts and starting again.", LOG)
        shutil.rmtree(PARTS)
        PARTS.mkdir(parents=True)
    keyfile.write_text(key)

    starts = list(range(0, n_sig, CHUNK))
    if MAX_CHUNKS:
        starts = starts[:MAX_CHUNKS]
    done = sum((PARTS / f"part_{s:07d}.npz").exists() for s in starts)
    log(f"{stamp()}  {n_sig:,} signatures, {len(starts)} chunks of {CHUNK:,}; already done: {done}", LOG)

    t0 = time.time()
    n_new = 0
    for ci, s in enumerate(starts):
        part = PARTS / f"part_{s:07d}.npz"
        if part.exists():
            continue
        e = min(s + CHUNK, n_sig)
        X = mat[s:e, :]
        X = np.nan_to_num(X, nan=0.0)
        n = e - s
        out = {k: np.full((n, len(fps)), np.nan, dtype=np.float32)
               for k in ["wtcs", "es_up", "es_down", "spearman_bing", "spearman_lm"]}
        Zb = X[:, bing_cols]
        R = ranks_desc(Zb)
        W = np.abs(Zb)
        for j, fp in enumerate(fps):
            if qsets[fp] is not None:
                up, dn = qsets[fp]
                eu = enrichment(R, W, up, Nb)
                ed = enrichment(R, W, dn, Nb)
                out["es_up"][:, j] = eu
                out["es_down"][:, j] = ed
                out["wtcs"][:, j] = np.where(np.sign(eu) != np.sign(ed), (eu - ed) / 2.0, 0.0)
            for space_name in ("bing", "lm"):
                keep, qc, qn = ctarget[(space_name, fp)]
                out[f"spearman_{space_name}"][:, j] = spearman_rows(X[:, keep], qc, qn)
        flat = np.abs(X).max(axis=1) == 0             # signatures with every gene at 0: no ranking exists
        for k in ("spearman_bing", "spearman_lm"):
            out[k][flat, :] = np.nan
        tmp = PARTS / f"part_{s:07d}.tmp.npz"            # write first, then rename: a stopped run
        np.savez(tmp, start=s, end=e, **out)              # never leaves a half-written part
        os.replace(tmp, part)
        n_new += 1
        if n_new % 10 == 0 or ci == len(starts) - 1:
            el = time.time() - t0
            left = el / n_new * sum(not (PARTS / f"part_{x:07d}.npz").exists() for x in starts)
            log(f"{stamp()}  chunk {ci + 1}/{len(starts)}  ({el / 60:.1f} min so far, about {left / 60:.0f} min left)", LOG)
    f.close()

    # Join the parts --------------------------------------------------------------
    log(f"{stamp()}  joining parts ...", LOG)
    keys = ["wtcs", "es_up", "es_down", "spearman_bing", "spearman_lm"]
    acc = {k: [] for k in keys}
    for s in starts:
        with np.load(PARTS / f"part_{s:07d}.npz") as z:   # "with" closes the file (Windows locks open files)
            for k in keys:
                acc[k].append(z[k])
    arr = {k: np.vstack(v) for k, v in acc.items()}
    n_done = arr["wtcs"].shape[0]
    np.savez(TABLES / "E2_04_signature_scores.npz", sig_id=sigs[:n_done].astype("S"),
             fingerprints=np.array(fps).astype("S"), **arr)
    table = {"sig_id": sigs[:n_done]}
    for k, short in (("wtcs", "wtcs"), ("spearman_bing", "sp_bing"), ("spearman_lm", "sp_lm")):
        for j, fp in enumerate(fps):
            table[f"{short}_{fp}"] = arr[k][:, j]
    log(f"{stamp()}  writing the .csv.gz table (a few minutes) ...", LOG)
    pd.DataFrame(table).to_csv(TABLES / "E2_04_signature_scores.csv.gz", index=False, float_format="%.4f",
                               compression={"method": "gzip", "compresslevel": 1})
    if not MAX_CHUNKS:
        try:
            shutil.rmtree(PARTS)
        except OSError as err:   # results are already saved; a locked file only stops the tidy-up
            log(f"Note: could not delete {PARTS} ({err}). The results are saved; delete that folder by hand.", LOG)
    log(f"{stamp()}  done: {n_done:,} signatures x {len(fps)} fingerprints. "
        f"Saved Tables\\E2_04_signature_scores.npz and .csv.gz", LOG)
    for j, fp in enumerate(fps):
        w = arr["wtcs"][:, j]
        log(f"  {fp:18s} WTCS<0 (reversing): {np.mean(w < 0) * 100:5.1f}%  WTCS=0: {np.mean(w == 0) * 100:5.1f}%"
            f"  median Spearman BING {np.nanmedian(arr['spearman_bing'][:, j]):+.3f}", LOG)
    print("Next: E2_05_drug_scores.py")
