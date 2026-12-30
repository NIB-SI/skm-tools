# Changelog

Versions are tagged `v<version>`. The `publication` branch is skm-tools as used for the SKM publication
(doi:10.1016/j.xplc.2024.100920).

## Unreleased

- Downloads from any SKM web app, with provenance: the loaders (PSS, CKN, translations) take
  `base_url` (e.g. a local web app), `pss.download_pss` downloads any PSS export file, also of a
  selection of reactions or pathways (e.g. a Boolean model), and `skm_download_urls.pss_url`,
  `ckn_url`, `translation_url` build the URLs. Every download gets a provenance record next to
  the file, `<file>.json` (URL, date, sha256, the server's file name with the export date and its
  `Last-Modified` time, the skm-tools version); `utils.write_provenance` / `read_provenance` for files made otherwise.
- `pss.fetch_pss_model`: the model of a reaction selection and the interaction network, from an
  SKM web app or a folder of local pss-export files, in the folder layout of pss-export's
  `export_to_folder` (`pss.export_file_path`), one folder per selection (`selection_key`);
  `utils.read_provenance` also reads pss-export's provenance (the RO-Crate of an export folder, and the
  per-format records of earlier versions), with the same file, origin, date and sha256 keys as a download's. `skm_download_urls.pss_explorer_url`: a PSS Explorer link showing some reactions,
  clusters or nodes.
- `neighbors.annotated_neighborhood`: the nodes reached from start nodes that carry an
  annotation (e.g. the ABA pathway), optionally only through annotated nodes.
  `utils.find_nodes` (nodes by attribute values, list attributes included) and
  `pss.node_genes` (the genes of PSS nodes, one row per node and gene).
- `ckn.edges_between`: the edges from one node set into another as a table (e.g. CKN evidence
  for TF -> gene regulation), undirected edges in either orientation.
- `experimental_data.node_calls` (per node, the genes called up/down per condition, with a
  readable summary; a `distance` column when the nodes are given with their distances) and
  `pss.regulators` (regulators through expression reactions): building
  blocks to check a network against differential expression calls.
- New module `skm_tools.layout`: `layered_layout`, columns by layer (e.g. steps from a start
  node), a spine row, columns ordered to keep edges short, rows spaced for the room nodes need
  (`heights`, e.g. images under the nodes), a chain on the spine one column per node
  (`spine_layers`).
- `cytoscape_utils.cytoscape_available`: a quick check that Cytoscape (3.10+) is reachable, for
  notebooks that also run headless.
- New module `skm_tools.genomics`: variants (e.g. GWAS SNPs) to genes of a GFF3 annotation, pure
  pandas. `read_gff_genes` (genes with their CDS and exons, via the transcripts),
  `variants_to_genes` (one row per variant x gene: CDS / UTR / intron / promoter / nearby, distances
  to gene and TSS, primary link per variant, blocks of consecutive variants), `variant_gene_summary`
  (one row per gene) and `neighbour_fraction` (share of flagged neighbours along a chromosome).
  `variants_to_genes` reproduces, row for row, the GenomicRanges script it replaces (683 apricot
  GWAS SNPs, 797 links).
- `annotations.gene_set_enrichment`: over-representation of gene sets (e.g. from
  `mercator_gene_sets`) in a gene list against a background, without gseapy.
- New tutorial `tutorial-gwas.ipynb`: the published apricot GWAS of Serrie et al. 2025 on CKN
  (SNPs to genes, per-gene summaries, MapMan enrichment, translation to apricot, subnetworks per
  trait). Its small inputs are in `tutorials/serrie2025/` (the paper's hit table, a trimmed
  Marouch n14 annotation, the Mercator bins).
- New tutorial `tutorial-translation.ipynb`: translation tables, a translated part of CKN, homology
  edges (left out of path searches, added back for display) and data of the other species on the
  translated network. The potato translation section of `tutorial-ckn.ipynb` moved there.
- `skm_tools.augment_pss` (by Vid Modic, @Vid-dot): augment the PSS gene network with the CKN
  interactions around its genes (`build_augmented_pss`), list the PSS gene pairs CKN newly
  connects, directly or through one CKN node (`find_new_direct_edges`,
  `find_new_intermediate_pairs`), and inspect them (`extract_pair_subnetwork`,
  `extract_node_neighbourhood`, `show_augmented` for Cytoscape). A tutorial, after Vid's notebook.
- `simplify_pss` keeps the attributes of merged edges per reaction: lists aligned with
  `reaction_id` (`reaction_type`, roles, `evidence_sentence`, `influence_sbo`, ...), on every
  edge of the result. `interaction`, `directed` and `rank` keep one value. Before, merged edges
  kept the first reaction's value, so e.g. `influence_sbo` could contradict `interaction`
  (#5). **Changed:** code comparing these attributes with a single value on a simplified
  network needs to compare their elements (`"catalysis" in d["reaction_type"]`).
- `remove_and_rewire`, `remove_reactions`, `remove_duplicated_binding_edges` and
  `metabolite_enzymes` work per reaction on merged edges: e.g. an enzyme that makes a
  metabolite in one reaction and uses it up in another is rewired as both.
- DiNAR: the reaction types of a merged edge are listed once each.
- `silence_py4cytoscape` keeps py4cytoscape's request log off the console, e.g. in notebooks
  (#7).

## 0.2.0 (2026-11-27)

A rewrite for the network exports of the SKM web app (skm.nib.si, from 2026-11-27): the PSS downloads made by
[pss-export](https://github.com/NIB-SI/skm-pss-export) and CKN v2.1. Not compatible with 0.1 (the old modules and
the old PSS and CKN files are gone); the case studies of the publication still need the `publication` branch.

- Loading: the PSS reaction graph, interaction network and gene networks (one per species) and CKN v2.1 as
  networkx graphs, downloaded from skm.nib.si when missing (`skm_tools.pss`, `skm_tools.ckn`); lists, booleans and
  integers typed, empty values `None`.
- PSS: filtering by node type and species and removing reactions, by whole reactions (`filter_pss_nodes`,
  `remove_reactions`, `remove_deadend_complexes`); `simplify_pss`, `remove_and_rewire`,
  `remove_duplicated_binding_edges`; `metabolite_enzymes`, `pathway_gene_sets`.
- CKN: `filter_ckn_edges`, `filter_ckn_nodes`, `rank_counts`, `transcription_factors`, `tf_target_enrichment`.
- Analysis: shortest paths, neighbourhoods, minimum cuts, connectivity of a node set against degree-matched random
  nodes (`induced_connectivity`), hypergeometric test and BH FDR without scipy (`skm_tools.stats`).
- Annotations: MapMan lookups, MapMan gene sets from Mercator files, PlantGSEA gene sets.
- Experimental data and any table columns as node attributes (`add_experimental_data`, `add_node_data`).
- Translation of CKN's Arabidopsis genes to other species with the SKM translation files.
- Cytoscape automation (py4cytoscape, `skm-tools[cytoscape]`): the SKM styles, flag mappings, highlighting,
  subnetworks, node images and charts (e.g. heatmaps), export; heatmap images without Cytoscape.
- DiNAR custom networks (`skm_tools.dinar`); saving graphs (pickle, JSON) and JSON-safe dicts of graphs and paths;
  PDF cropping and combining (`skm-tools[pdf]`).
- Documentation (https://nib-si.github.io/skm-tools) with tutorials (PSS, CKN, heatmaps) that run in CI.
- Packaging: `pyproject.toml` (setuptools); `networkx` and `pandas` the only required dependencies; Python 3.10+.

## 0.1 (2024-10-16)

The scripts and notebooks of the SKM publication.
