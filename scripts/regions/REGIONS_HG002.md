# Benchmark regions on HG002

Coordinates are 0-based half-open on hg002v1.1 (hap1 = HG002#1 = PATERNAL, hap2 = HG002#2 = MATERNAL), between the
anchor nodes, which are excluded. Anchors are node ids in the HPRC release 2 MC GRCh38 graph (`chrN.gbz`, `chrN.xg`).

| region | content | hap1 | hap2 | left / right anchor node |
|---|---|---|---|---|
| E_LPA | LPA gene | chr6:164,077,606-164,311,671 | chr6:164,468,045-164,646,336 | 6235164 / 6267862 |
| C_KIR | KIR3DL3 .. KIR3DL2 | chr19:57,438,189-57,608,318 | chr19:57,346,440-57,564,992 | 5157900 / 5213101 |
| B_MHC | HLA-F .. HLA-DPB1 | chr6:29,679,324-33,118,754 | chr6:29,675,834-33,021,357 | 3991984 / 4353893 |
| D_SMN | 5q13 SMN segmental duplication, OCLN 3' part .. downstream of GTF2H2 | chr5:77,114,892-78,607,548 | chr5:71,191,038-73,010,622 | 6869217 / 7046019 |
| A_ctrl_chr5 | control: low haplotype diversity, few interspersed repeats (EBF1) | chr5:165,999,987-166,500,008 | chr5:160,361,037-160,860,933 | 11157112 / 11186426 |
| A_ctrl_chr6 | control: low haplotype diversity, few interspersed repeats (PTPRK) | chr6:131,499,944-132,000,043 | chr6:131,876,534-132,376,670 | 11633880 / 11663943 |
| A_ctrl_chr19 | control: low haplotype diversity, few interspersed repeats (TSHZ3) | chr19:33,199,997-33,700,002 | chr19:33,056,234-33,556,470 | 2379562 / 2411624 |

Control intervals: on hap1, the 500 kb window with the lowest interspersed repeat fraction (SINE, LINE, LTR, DNA, RC;
HG002 v1.1 RepeatMasker) among windows in the top 10% of the chromosome for the fraction of bases on nodes that at
least 90% of walks visit exactly once. Windows within 2 Mb of the other regions or within 3 Mb of a fragment end are
excluded.
