import gzip

import pandas as pd
import pytest

from skm_tools.genomics import neighbour_fraction, read_gff_genes, variant_gene_summary, variants_to_genes

# chr1: gA (+, 1000-2000; mRNA with CDS 1200-1500 and exons 1000-1100, 1200-1500, 1800-2000)
#       gB (-, 5000-6000; CDS 5100-5900, exon 5000-5900)
#       gC (+, 9000-9500) and gD (-, 11000-11500, promoter after its end): a variant at 10250 is 750 bp from both (tie)
# chr2: gE (+, 100-300, two transcripts; t2 has a CDS at 250-300)
GFF = """##gff-version 3
chr1\tt\tgene\t1000\t2000\t.\t+\t.\tID=gA
chr1\tt\tmRNA\t1000\t2000\t.\t+\t.\tID=gA.t1;Parent=gA
chr1\tt\texon\t1000\t1100\t.\t+\t.\tID=e1;Parent=gA.t1
chr1\tt\texon\t1200\t1500\t.\t+\t.\tID=e2;Parent=gA.t1
chr1\tt\texon\t1800\t2000\t.\t+\t.\tID=e3;Parent=gA.t1
chr1\tt\tCDS\t1200\t1500\t.\t+\t0\tID=c1;Parent=gA.t1
chr1\tt\tgene\t5000\t6000\t.\t-\t.\tID=gB
chr1\tt\tmRNA\t5000\t6000\t.\t-\t.\tID=gB.t1;Parent=gB
chr1\tt\texon\t5000\t5900\t.\t-\t.\tID=e4;Parent=gB.t1
chr1\tt\tCDS\t5100\t5900\t.\t-\t0\tID=c2;Parent=gB.t1
chr1\tt\tgene\t9000\t9500\t.\t+\t.\tID=gC
chr1\tt\tgene\t11000\t11500\t.\t-\t.\tID=gD
chr2\tt\tgene\t100\t300\t.\t+\t.\tID=gE%2Ewild
chr2\tt\tmRNA\t100\t300\t.\t+\t.\tID=gE.t1;Parent=gE%2Ewild
chr2\tt\tmRNA\t100\t300\t.\t+\t.\tID=gE.t2;Parent=gE%2Ewild
chr2\tt\texon\t100\t300\t.\t+\t.\tID=e5;Parent=gE.t1
chr2\tt\tCDS\t250\t300\t.\t+\t0\tID=c3;Parent=gE.t2
"""


@pytest.fixture
def features(tmp_path):
    path = tmp_path / "genes.gff3.gz"
    with gzip.open(path, "wt") as fh:
        fh.write(GFF)
    return read_gff_genes(path, chrom_prefix="chr")


def test_read_gff_genes(features):
    genes = features[features["feature"] == "gene"]
    assert genes["geneID"].tolist() == ["gA", "gB", "gC", "gD", "gE.wild"]   # file order, URL-decoded
    assert set(features["chr"]) == {"1", "2"}                                # prefix removed
    parts = features[features["feature"] != "gene"]
    assert parts.groupby("geneID").size().to_dict() == {"gA": 4, "gB": 2, "gE.wild": 2}


def link(features, pos, chrom="1"):
    v = pd.DataFrame({"SNP_ID": [f"s{pos}"], "chr": [chrom], "pos": [pos]})
    return variants_to_genes(v, features)


@pytest.mark.parametrize("pos,gene,cls,side,dist_tss", [
    (1300, "gA", "CDS", "inside", 300),
    (1050, "gA", "UTR", "inside", 50),
    (1600, "gA", "intron", "inside", 600),
    (900, "gA", "promoter", "upstream", -100),
    (6500, "gB", "promoter", "upstream", -500),       # minus strand: upstream is after the end
    (5950, "gB", "intron", "inside", 50),         # minus strand: after the last exon
    (4000, "gB", "nearby", "downstream", 2000),       # past the 3' end of a minus-strand gene
])
def test_classes(features, pos, gene, cls, side, dist_tss):
    res = link(features, pos)
    row = res[res["isPrimary"]].iloc[0]
    assert (row["geneID"], row["class"], row["side"], row["distanceToTSS"]) == (gene, cls, side, dist_tss)


def test_cds_of_any_transcript(features):
    res = link(features, 260, chrom="2")
    assert res["class"].tolist() == ["CDS"]          # exon of t1, CDS of t2 -> CDS


def test_nearby_ties_kept(features):
    res = link(features, 10250)
    assert sorted(res["geneID"]) == ["gC", "gD"] and set(res["class"]) == {"nearby"}
    assert res["isPrimary"].sum() == 1


def test_inside_and_promoter_of_another_gene(features):
    # 2900: no gene; promoter window of nothing; nearest gA (900 bp) -> nearby
    assert link(features, 2900)["class"].tolist() == ["nearby"]
    # 6100: inside no gene, in gB's promoter (minus strand) -> promoter, no extra nearby row for gB
    res = link(features, 6100)
    assert res["class"].tolist() == ["promoter"]


def test_promoter_window_never_overlaps_gene(features):
    res = link(features, 1000)                       # first base of gA
    assert res["class"].tolist() == ["UTR"]


def test_consecutive_blocks_and_order(features):
    v = pd.DataFrame({"SNP_ID": ["x", "y", "z", "w"], "chr": ["1", "1", "1", "2"], "pos": [1301, 1300, 1600, 260]})
    res = variants_to_genes(v, features)
    blocks = res.drop_duplicates("SNP_ID").set_index("SNP_ID")["consecutiveBlock"]
    assert blocks["x"] == blocks["y"] != blocks["z"] != blocks["w"]
    assert res["SNP_ID"].tolist() == ["y", "x", "z", "w"]


def test_errors(features):
    with pytest.raises(ValueError, match="chromosomes"):
        link(features, 10, chrom="9")
    v = pd.DataFrame({"SNP_ID": ["a", "a"], "chr": ["1", "1"], "pos": [1, 2]})
    with pytest.raises(ValueError, match="more than one position"):
        variants_to_genes(v, features)


def test_variant_gene_summary_with_label():
    links = pd.DataFrame({"SNP_ID": ["a", "a", "b"], "geneID": ["g1", "g1", "g1"], "log10P": [5.0, 6.0, 4.0],
                          "Trait": ["T1", "T2", "T1"], "class": ["CDS", "CDS", "intron"]})
    s = variant_gene_summary(links, "log10P", label_col="Trait").loc["g1"]
    assert (s["max_log10P"], s["best_variant"], s["best_Trait"], s["best_class"]) == (6.0, "a", "T2", "CDS")
    assert s["variants"] == ["a", "b"] and s["Traits"] == ["T1", "T2"] and s["n_variants"] == 2
    assert s["classes"] == ["CDS", "intron"]


def test_neighbour_fraction_per_chromosome():
    genes = pd.DataFrame({"chr": ["1", "1", "1", "2", "2"], "translated": [True, False, True, False, True]})
    f = genes.groupby("chr")["translated"].transform(neighbour_fraction, k=1)
    assert f.tolist() == [0.0, 1.0, 0.0, 1.0, 0.0]
