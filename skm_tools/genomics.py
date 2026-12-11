'''Genomic positions: map variants (e.g. GWAS SNPs) to the genes of a GFF3 annotation.

Pure pandas / numpy (no GenomicRanges or bedtools). Coordinates are 1-based and inclusive, as in
GFF3 and VCF. A typical use: SNPs of a GWAS -> the genes they lie in or near -> one row per gene
(:func:`variant_gene_summary`) -> node attributes on a translated CKN
(:func:`skm_tools.experimental_data.add_node_data`).
'''

import gzip
import logging
from urllib.parse import unquote

import numpy as np
import pandas as pd

logger = logging.getLogger(__name__)

#: Classes of a variant-gene link, best first (see :func:`variants_to_genes`).
CLASS_ORDER = ("CDS", "UTR", "intron", "promoter", "nearby")

_GFF_COLS = ["chr", "source", "type", "start", "end", "score", "strand", "phase", "attributes"]


def _attribute(attributes, key):
    '''Value of ``key`` in GFF3 column 9 (URL-decoded), or None.'''
    for field in attributes.split(";"):
        k, _, v = field.partition("=")
        if k.strip() == key:
            return unquote(v.strip())
    return None


def read_gff_genes(path, chrom_prefix=None, transcript_types=("mRNA", "transcript")):
    '''Genes of a GFF3 file, with the CDS and exon parts of each gene.

    CDS and exons are linked to their gene through their transcript (``Parent`` -> transcript
    ``Parent`` -> gene), so a gene's parts are those of all its transcripts.

    Parameters
    ----------
    path : str or pathlib.Path
        GFF3 file, optionally gzipped (``.gz``).
    chrom_prefix : str, optional
        Removed from the start of the chromosome names, e.g. ``"chr"`` when the variants use
        ``1``, ``2``, ... and the GFF ``chr1``, ``chr2``, ...
    transcript_types : tuple of str
        Feature types that link CDS / exons to genes.

    Returns
    -------
    pandas.DataFrame
        One row per gene, CDS and exon: ``chr``, ``start``, ``end``, ``strand``, ``feature``
        (``gene``, ``CDS``, ``exon``) and ``geneID`` (the gene's ``ID``), genes first in file
        order.
    '''
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as fh:
        gff = pd.read_csv(fh, sep="\t", comment="#", header=None, names=_GFF_COLS,
                          dtype={"chr": str, "start": np.int64, "end": np.int64}, quoting=3)
    gff = gff[gff["type"].isin(("gene", "CDS", "exon", *transcript_types))].copy()
    if chrom_prefix:
        gff["chr"] = gff["chr"].str.replace(f"^{chrom_prefix}", "", regex=True)
    gff["ID"] = gff["attributes"].map(lambda a: _attribute(a, "ID"))
    gff["Parent"] = gff["attributes"].map(lambda a: _attribute(a, "Parent"))

    genes = gff[gff["type"] == "gene"].assign(feature="gene", geneID=lambda d: d["ID"])
    if genes["geneID"].isna().any() or genes["geneID"].duplicated().any():
        raise ValueError("every gene needs a unique ID")
    tx_to_gene = gff.loc[gff["type"].isin(transcript_types)].set_index("ID")["Parent"]
    parts = gff[gff["type"].isin(("CDS", "exon"))]
    if parts["Parent"].str.contains(",", na=False).any():
        raise ValueError("CDS / exons with more than one Parent are not supported")
    parts = parts.assign(feature=parts["type"], geneID=parts["Parent"].map(tx_to_gene))
    if parts["geneID"].isna().any():
        raise ValueError(f"{parts['geneID'].isna().sum()} CDS / exons without a transcript -> gene link")

    cols = ["chr", "start", "end", "strand", "feature", "geneID"]
    out = pd.concat([genes[cols], parts[cols]], ignore_index=True)
    logger.info("read %d genes, %d CDS, %d exons", len(genes), (parts["feature"] == "CDS").sum(),
                (parts["feature"] == "exon").sum())
    return out


def _points_in_intervals(points, intervals):
    '''Pairs (point index, interval index) with start <= pos <= end, on the same chromosome.

    ``points``: DataFrame with ``chr``, ``pos``; ``intervals``: DataFrame with ``chr``, ``start``,
    ``end``. Returns a DataFrame with columns ``point``, ``interval`` (positional indices),
    ordered by point, then interval.
    '''
    pairs = []
    for chrom, pts in points.groupby("chr", sort=False):
        iv = intervals[intervals["chr"] == chrom]
        if iv.empty:
            continue
        order = np.argsort(iv["start"].to_numpy(), kind="stable")
        starts = iv["start"].to_numpy()[order]
        ends = iv["end"].to_numpy()[order]
        idx = iv.index.to_numpy()[order]
        max_len = int((ends - starts).max())
        for p_idx, pos in zip(pts.index.to_numpy(), pts["pos"].to_numpy()):
            lo = np.searchsorted(starts, pos - max_len, side="left")
            hi = np.searchsorted(starts, pos, side="right")
            hit = idx[lo:hi][ends[lo:hi] >= pos]
            pairs.extend((p_idx, i) for i in hit)
    out = pd.DataFrame(pairs, columns=["point", "interval"], dtype=np.int64)
    return out.sort_values(["point", "interval"], kind="stable").reset_index(drop=True)


def variants_to_genes(variants, features, promoter_bp=2000, id_col="SNP_ID", chr_col="chr", pos_col="pos"):
    '''Link each variant to every gene it lies in or near: one row per variant x gene.

    Classes (:data:`CLASS_ORDER`):

    - ``CDS``: inside the gene and in a CDS of that gene (any transcript);
    - ``UTR``: inside the gene, in an exon of that gene but not in its CDS;
    - ``intron``: inside the gene, not in any of its exons;
    - ``promoter``: in the ``promoter_bp`` window upstream of the gene's TSS (strand-aware; the
      window ends just before the gene, so it never overlaps it);
    - ``nearby``: the nearest gene(s), ties kept, for a variant in no gene; only if not already
      linked as ``promoter``.

    Overlaps ignore strand. ``isPrimary`` marks one row per variant: the best class, then the
    closest gene, then the closest TSS (then file order of the genes).

    Parameters
    ----------
    variants : pandas.DataFrame
        One row per variant: an id, a chromosome and a 1-based position. A variant id must have
        one position.
    features : pandas.DataFrame
        As returned by :func:`read_gff_genes`. Chromosome names must match the variants'.
    promoter_bp : int
        Length of the promoter window.
    id_col, chr_col, pos_col : str
        Columns of ``variants``.

    Returns
    -------
    pandas.DataFrame
        ``SNP_ID`` (the variant id), ``chr``, ``pos``, ``consecutiveBlock`` (variants at
        consecutive positions share a block number), ``geneID``, ``geneStrand``,
        ``geneStart``, ``geneEnd``, ``class``, ``side`` (``inside``, ``upstream``,
        ``downstream``, in gene orientation), ``distanceToGene`` (bp to the gene span, 0 inside),
        ``distanceToTSS`` (position - TSS in gene orientation, negative upstream), ``isPrimary``.
        Sorted by chromosome, position, primary row first.

    Examples
    --------
    >>> features = pd.DataFrame({"chr": ["1", "1", "1"], "start": [100, 100, 150], "end": [200, 120, 160],
    ...                          "strand": ["+", "+", "+"], "feature": ["gene", "CDS", "exon"],
    ...                          "geneID": ["g1", "g1", "g1"]})
    >>> variants = pd.DataFrame({"SNP_ID": ["a", "b", "c"], "chr": ["1", "1", "1"], "pos": [110, 155, 50]})
    >>> variants_to_genes(variants, features)[["SNP_ID", "geneID", "class", "distanceToTSS"]]
      SNP_ID geneID     class  distanceToTSS
    0      c     g1  promoter            -50
    1      a     g1       CDS             10
    2      b     g1       UTR             55
    '''
    snps = variants[[id_col, chr_col, pos_col]].drop_duplicates()
    snps.columns = ["SNP_ID", "chr", "pos"]
    snps = snps.astype({"SNP_ID": str, "chr": str, "pos": np.int64}).reset_index(drop=True)
    if snps["SNP_ID"].duplicated().any():
        raise ValueError("a variant id has more than one position")
    genes = features[features["feature"] == "gene"].reset_index(drop=True)
    missing = set(snps["chr"]) - set(genes["chr"])
    if missing:
        raise ValueError(f"chromosomes not in the annotation: {sorted(missing)}")
    gene_index = pd.Series(np.arange(len(genes)), index=genes["geneID"])

    # inside genes; class from that gene's own CDS / exons
    inside = _points_in_intervals(snps, genes)
    inside = pd.DataFrame({"i": inside["point"], "geneID": genes["geneID"].to_numpy()[inside["interval"]]})

    def linked(feature):
        f = features[features["feature"] == feature].reset_index(drop=True)
        h = _points_in_intervals(snps, f)
        return set(zip(h["point"], f["geneID"].to_numpy()[h["interval"]]))

    in_cds, in_exon = linked("CDS"), linked("exon")
    keys = list(zip(inside["i"], inside["geneID"]))
    inside["class"] = ["CDS" if k in in_cds else "UTR" if k in in_exon else "intron" for k in keys]

    # promoter windows (strand-aware, upstream of the TSS, not overlapping the gene)
    minus = genes["strand"].to_numpy() == "-"
    proms = pd.DataFrame({
        "chr": genes["chr"],
        "start": np.where(minus, genes["end"] + 1, genes["start"] - promoter_bp),
        "end": np.where(minus, genes["end"] + promoter_bp, genes["start"] - 1),
    })
    h = _points_in_intervals(snps, proms)
    prom = pd.DataFrame({"i": h["point"], "geneID": genes["geneID"].to_numpy()[h["interval"]], "class": "promoter"})

    # nearest gene(s) for variants in no gene, ties kept
    near = []
    outside = snps.index.difference(inside["i"].unique())
    for i in outside:
        chrom, pos = snps.at[i, "chr"], snps.at[i, "pos"]
        g = genes[genes["chr"] == chrom]
        d = np.maximum(np.maximum(g["start"].to_numpy() - pos, pos - g["end"].to_numpy()), 0)
        near.extend((i, gid) for gid in g["geneID"].to_numpy()[d == d.min()])
    near = pd.DataFrame(near, columns=["i", "geneID"]).assign(**{"class": "nearby"})
    done = set(zip(prom["i"], prom["geneID"]))
    near = near[[k not in done for k in zip(near["i"], near["geneID"])]]

    res = pd.concat([inside, prom, near], ignore_index=True)
    g = genes.iloc[gene_index[res["geneID"]].to_numpy()].reset_index(drop=True)
    res = res.assign(SNP_ID=snps["SNP_ID"].to_numpy()[res["i"]], chr=snps["chr"].to_numpy()[res["i"]],
                     pos=snps["pos"].to_numpy()[res["i"]], geneStrand=g["strand"].to_numpy(),
                     geneStart=g["start"].to_numpy(), geneEnd=g["end"].to_numpy(),
                     geneOrder=gene_index[res["geneID"]].to_numpy())
    rev = res["geneStrand"] == "-"
    tss = np.where(rev, res["geneEnd"], res["geneStart"])
    res["distanceToTSS"] = np.where(rev, tss - res["pos"], res["pos"] - tss)
    res["distanceToGene"] = np.maximum(np.maximum(res["geneStart"] - res["pos"], res["pos"] - res["geneEnd"]), 0)
    res["side"] = np.where(res["distanceToGene"] == 0, "inside",
                           np.where(res["distanceToTSS"] < 0, "upstream", "downstream"))
    res["rank"] = res["class"].map({c: r for r, c in enumerate(CLASS_ORDER)})
    res["absTSS"] = res["distanceToTSS"].abs()
    res = res.sort_values(["i", "rank", "distanceToGene", "absTSS", "geneOrder"], kind="stable")
    res["isPrimary"] = ~res["i"].duplicated()

    # consecutive blocks: a new block whenever the next variant (by chromosome, position) is not at pos + 1
    s = snps.sort_values(["chr", "pos"], kind="stable")
    consecutive = (s["chr"].eq(s["chr"].shift())) & (s["pos"].eq(s["pos"].shift() + 1))
    blocks = pd.Series((~consecutive).cumsum().to_numpy(), index=s["SNP_ID"].to_numpy())
    res["consecutiveBlock"] = blocks[res["SNP_ID"]].to_numpy()

    res = res.sort_values(["chr", "pos", "isPrimary", "SNP_ID"], ascending=[True, True, False, True], kind="stable")
    cols = ["SNP_ID", "chr", "pos", "consecutiveBlock", "geneID", "geneStrand", "geneStart", "geneEnd", "class",
            "side", "distanceToGene", "distanceToTSS", "isPrimary"]
    res = res[cols].reset_index(drop=True)
    logger.info("%d variants -> %d variant-gene links, %d genes", len(snps), len(res), res["geneID"].nunique())
    return res


def variant_gene_summary(links, score_col, id_col="SNP_ID", gene_col="geneID", label_col=None):
    '''One row per gene: its best variant (highest ``score_col``) and all its variants.

    Parameters
    ----------
    links : pandas.DataFrame
        Variant-gene links (:func:`variants_to_genes`) joined with a score per variant, e.g. a
        GWAS ``log10P``; a variant may have several rows (e.g. one per trait).
    score_col : str
        Higher is better.
    id_col, gene_col : str
        Variant and gene columns.
    label_col : str, optional
        A column such as ``Trait``: its value for the best row, and all its values per gene.

    Returns
    -------
    pandas.DataFrame
        Indexed by gene: ``max_<score_col>``, ``best_variant``, the best row's ``class``,
        ``distanceToGene`` and ``distanceToTSS`` (if present) as ``best_<column>``,
        ``n_variants``, ``variants`` (sorted list), ``classes`` (all link classes of the gene, best
        first; if ``class`` is present), and with ``label_col``: ``best_<label_col>`` and
        ``<label_col>s`` (sorted list).

    Examples
    --------
    >>> links = pd.DataFrame({"SNP_ID": ["a", "b", "b"], "geneID": ["g1", "g1", "g2"], "log10P": [5.0, 7.0, 7.0]})
    >>> variant_gene_summary(links, "log10P")[["max_log10P", "best_variant", "n_variants"]]  # doctest: +NORMALIZE_WHITESPACE
            max_log10P best_variant  n_variants
    geneID
    g1             7.0            b           2
    g2             7.0            b           1
    '''
    by_gene = links.groupby(gene_col)
    best = links.loc[by_gene[score_col].idxmax()].set_index(gene_col)
    out = pd.DataFrame({f"max_{score_col}": best[score_col], "best_variant": best[id_col]})
    if label_col:
        out[f"best_{label_col}"] = best[label_col]
    for col in ("class", "distanceToGene", "distanceToTSS"):
        if col in links:
            out[f"best_{col}"] = best[col]
    out["n_variants"] = by_gene[id_col].nunique()
    out["variants"] = by_gene[id_col].agg(lambda s: sorted(set(s)))
    if "class" in links:
        rank = {c: r for r, c in enumerate(CLASS_ORDER)}
        out["classes"] = by_gene["class"].agg(lambda s: sorted(set(s), key=lambda c: rank.get(c, len(rank))))
    if label_col:
        out[f"{label_col}s"] = by_gene[label_col].agg(lambda s: sorted(set(s)))
    out.index.name = gene_col
    return out


def neighbour_fraction(flags, k=10):
    '''For each item of an ordered series, the fraction of its ``k`` neighbours on each side that
    are True (not counting the item itself).

    E.g. genes in chromosome order, flagged as translated: is a gene's region poorly translated
    overall? Apply per chromosome (``groupby("chr")[...].transform(neighbour_fraction)``).

    Examples
    --------
    >>> neighbour_fraction(pd.Series([True, False, True, True]), k=1).tolist()
    [0.0, 1.0, 0.5, 1.0]
    '''
    v = flags.to_numpy(float)
    cum = np.concatenate([[0], np.cumsum(v)])
    i = np.arange(len(v))
    lo, hi = np.maximum(i - k, 0), np.minimum(i + k + 1, len(v))
    with np.errstate(invalid="ignore", divide="ignore"):
        return pd.Series((cum[hi] - cum[lo] - v) / (hi - lo - 1), index=flags.index)
