========
Analysis
========

The analysis functions work on any networkx graph, so on PSS and CKN alike, and return
networkx graphs or plain Python data.

Shortest paths
==============

:func:`~skm_tools.paths.get_paths` finds the shortest paths from one or more sources to
one or more targets. Pairs without a path are skipped, and so are nodes not in the graph,
with a warning (logged, see :ref:`logging`). In dense networks the number of shortest paths
can grow very fast: ``max_paths`` stops the search after that many.

.. code-block:: python

   from skm_tools.paths import get_paths, path_subgraph

   paths = get_paths(pss, sources=["ABA", "JA", "SA"], targets="RD29[fc00192]")
   # undirected search, keeping only the overall shortest paths to each target
   paths = get_paths(ckn, sources, targets, directed=False, shortest_overall=True)

   # the network made of the paths' edges
   g_paths = path_subgraph(pss, paths)

Neighbourhoods
==============

:func:`~skm_tools.neighbors.get_neighborhood` returns the subgraph around some nodes, to
any depth (``depth=None``: everything reachable), following edges in both directions
(default), downstream (``"out"``) or upstream (``"in"``). Every node gets a ``distance``
attribute (named by ``distance_attr``).

.. code-block:: python

   from skm_tools.neighbors import get_neighborhood

   g1 = get_neighborhood(ckn, "AT2G38470")                     # first neighbours
   g2 = get_neighborhood(ckn, "AT2G38470", depth=2, direction="out", induced=False)

With ``induced=False`` only the edges followed outwards are kept, not every edge between
the nodes found.

:func:`~skm_tools.neighbors.annotated_neighborhood` keeps only the nodes reached that carry
an annotation, e.g. a pathway: for a neighbourhood that neither criterion gives on its own.
Following edges downstream from ABA soon crosses into other hormones, and the ABA pathway
annotation alone includes ABA biosynthesis, upstream of ABA; together they give the response to
ABA. It returns each node's distance. With ``through_annotated=True`` the paths may only pass
through annotated nodes, so the neighbourhood is connected; the nodes that drops are those
reached only through other pathways.

.. code-block:: python

   from skm_tools.neighbors import annotated_neighborhood
   from skm_tools.utils import find_nodes

   aba = annotated_neighborhood(pss, "ABA", "Hormone - Abscisic acid (ABA)")   # {node: steps from ABA}
   tagged = find_nodes(pss, all_pathways="Hormone - Abscisic acid (ABA)")      # every annotated node
   pp2c = find_nodes(pss, display_label="PP2C")                                # ['PP2C[fc00286]']

:func:`~skm_tools.pss.node_genes` lists the genes of PSS nodes (functional clusters), one row
per node and gene.

Connectivity of a gene set
==========================

:func:`~skm_tools.connectivity.induced_connectivity` asks whether some nodes (e.g. the
differentially expressed genes) are more connected among themselves than random nodes: the
number of edges between them and the size of their largest connected component, against
random node sets of the same size and degree distribution drawn from a universe (e.g. the
genes measured). The graph is treated as undirected, and each node pair counts once (edge
directions and parallel edges don't add up). The p-values are empirical: (number of random
sets at least as high + 1) / (``n_random`` + 1).

.. code-block:: python

   import networkx as nx
   from skm_tools.ckn import filter_ckn_edges
   from skm_tools.connectivity import induced_connectivity

   filter_ckn_edges(ckn, keep_edge_ranks=[0, 1, 2])
   g = nx.Graph(ckn)                  # or the CKN graph itself
   r = induced_connectivity(g, degs, universe=measured_genes, n_random=500, seed=7)
   r["edges"], r["edges_fold"], r["edges_p"], r["lcc"], r["lcc_p"]

The universe matters: random genes should come from the genes that could have been DE (e.g.
those expressed). Genes of the universe without edges count too (degree 0), if they are
nodes of the graph.

Transcription factors behind a gene set
=======================================

:func:`~skm_tools.ckn.tf_target_enrichment` tests, for every TF with transcription factor
regulation edges in CKN, whether its targets are over-represented among some genes (e.g. the
DEGs): a one-sided hypergeometric test against the universe genes that some TF regulates, with
Benjamini-Hochberg FDR over the TFs. With directions (+1 up, -1 down), it also gives an
activity score: over the DE targets with a signed edge, the mean of sign(edge) x direction,
+1 if they are all consistent with a more active TF, -1 with a less active one. TFs with very
many targets (e.g. from ChIP-seq) reach significance at small folds, so consider a minimum
``fold`` too. Load CKN as a :class:`networkx.MultiDiGraph`: a DiGraph keeps one edge per node
pair, so a binding edge can hide a regulation edge.

.. code-block:: python

   import networkx as nx
   from skm_tools.ckn import ckn_to_networkx, filter_ckn_edges, tf_target_enrichment

   ckn = ckn_to_networkx(create_using=nx.MultiDiGraph)
   filter_ckn_edges(ckn, keep_edge_ranks=[0, 1, 2])
   r = tf_target_enrichment(ckn, {"AT1G01010": 1, "AT2G38470": -1, ...}, universe=measured_genes)
   r[(r.padj < 0.05) & (r.fold >= 1.5)]

Edges between two gene sets
===========================

:func:`~skm_tools.ckn.edges_between` lists the edges from one set of nodes into another, e.g.
the CKN evidence that the transcription factors of a PSS node regulate the genes of another:
type, interaction, rank and sources, one row per edge. Undirected edges (binding) count in
either orientation, whichever way the file lists them. Give a set as a dict to carry a group
per node, e.g. its PSS node.

.. code-block:: python

   import networkx as nx
   from skm_tools.ckn import ckn_to_networkx, edges_between
   from skm_tools.pss import node_genes

   ckn = ckn_to_networkx(create_using=nx.MultiDiGraph, as_directed=False)
   genes = node_genes(pss, find_nodes(pss, display_label=["AREB/ABF", "ABI5"]))
   tfs = dict(zip(genes.gene, genes.display_label))                      # gene -> PSS node
   edges_between(ckn, tfs, node_genes(pss, pp2c).gene, label="short_name")

Experimental data
=================

:func:`~skm_tools.experimental_data.add_experimental_data` adds logFC and p-values as
node attributes. It changes the network in place (and returns it); with ``copy=True`` it
annotates a copy instead, e.g. to add several experiments to separate copies of the same
network. If several rows match a node (several genes of a functional
cluster, or an id that is in the table more than once), the most significant is used:
lowest p-value, then largest absolute logFC. Ids are matched exactly; normalise the table's
index first if needed (e.g. ``df.index.str.upper()``). A warning is logged if no node
matches.

.. code-block:: python

   import pandas as pd
   from skm_tools.experimental_data import add_experimental_data

   df = pd.read_csv("deg.tsv", sep="\t", index_col=0)    # indexed by gene id

   # CKN nodes are genes: match on the node id
   add_experimental_data(ckn, df, "logFC", "padj", prefix="H2O2 ")

   # PSS nodes are functional clusters: match on their genes; the most significant gene is used
   # (in a copy: pss stays as it is)
   pss_h2o2 = add_experimental_data(pss, df, "logFC", "padj", match_attribute="ath_homologues", copy=True)

For other data, :func:`~skm_tools.experimental_data.add_node_data` adds any columns of a
table, one row per id (aggregate first, e.g. per gene). It matches like
``add_experimental_data``; on a translated CKN, match on ``translation`` to put data on all
nodes of a target-species gene. If a node matches several ids (a list attribute),
``rank_by`` picks the row with the highest value in that column.

.. code-block:: python

   from skm_tools.experimental_data import add_node_data

   per_gene = gwas.groupby("geneID").agg(maxLog10P=("log10P", "max"))   # e.g. apricot GWAS
   add_node_data(ckn_apricot, per_gene, match_attribute="translation", prefix="gwas ")

Network and differential expression calls
-----------------------------------------

:func:`~skm_tools.experimental_data.node_calls` counts, per node, the genes called up or down
in each condition (e.g. time point), with a readable summary (``"early 2↑ 0↓; mid 1↑ 3↓"``);
:func:`~skm_tools.pss.regulators` lists the regulators of PSS nodes through expression
reactions (transcriptional/translational activation or repression; other reaction types on
request). Together they check a network against the data, e.g.:

.. code-block:: python

   from skm_tools.experimental_data import node_calls
   from skm_tools.neighbors import neighborhood_nodes
   from skm_tools.pss import regulators

   steps = neighborhood_nodes(pss, "ABA", depth=5, direction="out")
   r = node_calls(pss, calls, ["early", "mid", "late"], match_attribute="ath_homologues", nodes=steps)
   inside = r.index.isin(list(aba))
   r[r.responding & ~inside]                                           # responding, outside the neighbourhood
   r[r.responding & inside & ~r.index.isin(regulators(pss, list(aba)).node)]   # no expression regulator in PSS
   r[inside & (r.measured > 0) & ~r.responding]                        # measured, not responding

.. _mapman:

MapMan annotations
==================

PSS and CKN nodes have a ``mapman`` attribute: the MapMan bins (GoMapMan 2, MapMan4) of their
Arabidopsis genes, each as ``<bin code>_<bin name>``. :func:`~skm_tools.annotations.get_nodes_by_mapman`
finds the nodes in any of the given bins, by default including their sub-bins; the same bins
work for both networks.

.. code-block:: python

   from skm_tools.annotations import get_nodes_by_mapman

   # 26.11: External stimuli response.pathogen
   pss_pathogen = get_nodes_by_mapman(pss, "26.11")
   ckn_pathogen = get_nodes_by_mapman(ckn, "26.11")

For other species, :func:`~skm_tools.annotations.mercator_gene_sets` reads a Mercator4 result
file into MapMan gene sets (bin -> genes, each gene also in the parent bins of its bins), e.g. for
an enrichment analysis with :func:`~skm_tools.annotations.gene_set_enrichment` (one-sided
hypergeometric test against a background, Benjamini-Hochberg FDR over the sets tested):

.. code-block:: python

   from skm_tools.annotations import gene_set_enrichment, mercator_gene_sets

   # bins of levels 1-3 with at least 5 genes; Mercator ids are lower-case protein ids
   sets = mercator_gene_sets("parm_Mercator4v7_results.txt", levels=[1, 2, 3], min_size=5,
                             exclude_bins=["35", "50"], id_to_gene=lambda i: i.split(".t")[0])
   result = gene_set_enrichment(genes, sets, background=all_genes)   # set, overlap, p, padj, genes, ...

For Arabidopsis, :func:`~skm_tools.annotations.read_plantgsea` reads a `PlantGSEA
<http://structuralbiology.cau.edu.cn/PlantGSEA/>`_ download (GO, literature signatures, KEGG,
AraCyc, TF targets, ...) into a table, and :func:`~skm_tools.annotations.plantgsea_gene_sets`
into gene sets; PSS pathways as gene sets come from :func:`~skm_tools.pss.pathway_gene_sets`.

.. code-block:: python

   from skm_tools.annotations import plantgsea_gene_sets

   sets = plantgsea_gene_sets("Ara.DetailInfo_2026-10-28.txt", sources=["GO_BP", "Literature"], min_size=10)

Genomic positions: variants to genes
====================================

To put variants such as GWAS SNPs on a translated network, link them to genes first (worked
example: the GWAS tutorial).
:func:`~skm_tools.genomics.read_gff_genes` reads the genes of a GFF3 file with their CDS and
exons, and :func:`~skm_tools.genomics.variants_to_genes` links each variant to every gene it lies
in or near: ``CDS``, ``UTR`` or ``intron`` of a gene, in its ``promoter`` window (strand-aware,
2 kb by default), or the ``nearby`` gene(s) for a variant in no gene. One row per variant x gene,
with distances to the gene and its TSS; ``isPrimary`` marks the best link of each variant.
:func:`~skm_tools.genomics.variant_gene_summary` then gives one row per gene (its best variant and
all its variants), ready for :func:`~skm_tools.experimental_data.add_node_data`:

.. code-block:: python

   import pandas as pd
   from skm_tools.genomics import read_gff_genes, variants_to_genes, variant_gene_summary

   genes = read_gff_genes("Prunus_armeniaca_Marouch_n14.gff3.gz", chrom_prefix="chr")
   gwas = pd.read_csv("gwas_hits.csv")                  # SNP_ID, chr, pos, Trait, log10P
   links = variants_to_genes(gwas, genes).merge(gwas[["SNP_ID", "Trait", "log10P"]], on="SNP_ID")
   per_gene = variant_gene_summary(links, "log10P", label_col="Trait")
   add_node_data(ckn_apricot, per_gene, match_attribute="translation", prefix="gwas ")

Minimum cuts
============

:func:`~skm_tools.cuts.get_cutset` finds the smallest set of edges that disconnects a set
of sources from a set of targets, e.g. the bottlenecks between a signal and a response. It
needs a :class:`networkx.DiGraph` (for PSS, run :func:`~skm_tools.pss.simplify_pss` first)
with a ``capacity`` on every edge; a capacity of 1 counts edges. It returns the cut edges,
and logs the maximum flow (``return_flow=True`` returns it too):

.. code-block:: python

   import networkx as nx
   from skm_tools.cuts import get_cutset
   from skm_tools.pss import simplify_pss

   simple = simplify_pss(pss)
   nx.set_edge_attributes(simple, 1, "capacity")

   get_cutset(simple, ["flg22"], ["WRKY33[fc00166]"])
   # [('MPK3,6[fc00308]', 'WRKY33[fc00166]')]
   cut, flow = get_cutset(simple, ["flg22"], ["WRKY33[fc00166]"], return_flow=True)

Saving and serialising
======================

:mod:`skm_tools.persistence` saves and loads networks:

.. code-block:: python

   from skm_tools.persistence import save_graph, load_graph

   save_graph(ckn, "ckn-filtered.json", format="json")
   ckn = load_graph("ckn-filtered.json", format="json")

.. list-table:: Full CKN (26k nodes, 899k edges)
   :header-rows: 1

   * - Format
     - Save
     - Load
     - Size
     - Notes
   * - ``pickle`` (default)
     - 2 s
     - 2 s
     - 101 MB
     - Python only; keeps everything; never load untrusted files
   * - ``json``
     - 15 s
     - 6 s
     - 193 MB
     - Portable and safe; keeps lists

For other network tools, load the network into Cytoscape (:doc:`cytoscape`) or use
networkx's own writers.

:mod:`skm_tools.serialize` converts graphs and paths to JSON-safe dicts and lists
(:func:`~skm_tools.serialize.graph_to_dict`, :func:`~skm_tools.serialize.paths_to_dict`).
Node ids must be strings or integers, and attributes can't be named like the format's
fields (``id`` for nodes; ``source``, ``target``, ``key`` for edges): rename them first.
With the graph, :func:`~skm_tools.serialize.paths_to_dict` also gives the nodes' labels and
each step's interaction:

.. code-block:: python

   from skm_tools.serialize import paths_to_dict

   paths_to_dict(paths, pss)
   # {"paths": [["ABA", "PYL[fc00313]", ...]], "lengths": [5],
   #  "nodes": {"ABA": {"display_label": "ABA"}, ...},
   #  "steps": [[{"source": "ABA", "target": "PYL[fc00313]",
   #              "interaction": ["positive-influence"]}, ...]]}
