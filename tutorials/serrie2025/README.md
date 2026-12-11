# Input files of tutorial-gwas.ipynb

| file | source |
|---|---|
| `Table_QTLs_per_trait_per_model.csv` | Serrie et al. 2025, Multi-environment GWAS uncovers markers associated to biotic stress response and genotype-by-environment interactions in stone fruit trees. *Horticulture Research* 12: uhaf088, [doi:10.1093/hr/uhaf088](https://doi.org/10.1093/hr/uhaf088); web material, unchanged. Genotype data: [doi:10.57745/2HNRN0](https://doi.org/10.57745/2HNRN0). |
| `Prunus_armeniaca_Marouch_n14_near-gwas.gff3.gz` | *Prunus armeniaca* Marouch n14 whole genome v1.0 gene annotation (Groppi et al. 2021, Population genomics of apricots unravels domestication history and adaptive events. *Nature Communications* 12: 3956, [doi:10.1038/s41467-021-24283-6](https://doi.org/10.1038/s41467-021-24283-6)), from the [Genome Database for Rosaceae](https://www.rosaceae.org/Analysis/9642068) (`Prunus_armeniaca_Marouch_n14.gff3.gz`): only the genes within 20 kb of an apricot hit of the table above, with their transcripts, exons and CDS. |
| `parm_Mercator4v7_bins.tsv.gz` | Mercator4 v7 (MapMan4) annotation of the Marouch n14 v1.0 proteins from [GoMapMan2](https://gomapman2.nib.si); columns `BINCODE`, `NAME`, `IDENTIFIER` only. |

`make_tutorial_data.py` makes the two trimmed files from the full downloads. With the trimmed
annotation, the SNP-gene links of the tutorial are the same as with the full one.
