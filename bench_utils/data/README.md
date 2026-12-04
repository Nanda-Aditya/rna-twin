# HGNC Ensembl-to-symbol mapping

`hgnc_ensembl_symbols_2026-07-07.tsv.gz` contains the `ensembl_gene_id` and
approved `symbol` columns from the HGNC quarterly snapshot dated 2026-07-07:

https://storage.googleapis.com/public-download-files/hgnc/archive/archive/quarterly/tsv/hgnc_complete_set_2026-07-07.tsv

Rows without an Ensembl gene ID are excluded. Three Ensembl IDs associated with
multiple approved symbols are also excluded so callers retain the original ID
rather than receiving an ambiguous symbol.

HGNC data is released under the Creative Commons Zero (CC0) license:

https://hgnc.genenames.org/about/license/

# MSigDB Hallmark gene sets

`h.all.v2026.1.Hs.symbols.gmt` holds the 50 Hallmark gene sets (human gene symbols) from
MSigDB release 2026.1.Hs, downloaded 2026-11-17 from:

https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2026.1.Hs/h.all.v2026.1.Hs.symbols.gmt

Liberzon et al. (2015), Cell Systems 1:417-425. MSigDB Hallmark gene sets are distributed
under the Creative Commons Attribution 4.0 (CC BY 4.0) license:

https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp
