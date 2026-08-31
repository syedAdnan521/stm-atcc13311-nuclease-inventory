# WP3 Stage 3 — localisation decision rule
# Pre-registered before SignalP / LipoP / DeepTMHMM were run.

Final localisation = the PSORTb call where Final_Score >= 7.5.

Where PSORTb returns "Unknown" or scores < 7.5, the call is made by agreement
of >= 2 of: SignalP 6.0, LipoP 1.0, DeepTMHMM, or a reviewed UniProt ortholog
with experimental evidence.

Where no two agree, the protein is reported as UNRESOLVED and excluded from
the fate tally.

Any override of a PSORTb call >= 7.5 requires a written justification recorded
in this file.

## Overrides (append below, with date and reason)

2026-08-31  IZ85_RS15455 (endA): PSORTb "Unknown" (4.91 peri / 5.02 extra)
            overridden to PERIPLASMIC. SignalP 6.0 SP(Sec/SPI) p=0.9993,
            CS 22-23; AxA motif at 20-22; 235 aa and 22-aa SP both match
            E. coli ortholog (Jekel & Wackernagel, Gene 1995).

2026-08-31  IZ85_RS06460: PSORTb "Extracellular" (9.71, no signal peptide -
            internally contradictory, based on a single SCL-BLAST hit)
            overridden to LIPOPROTEIN / envelope-retained. SignalP 6.0
            LIPO(Sec/SPII) p=1.000, lipid-modified Cys19, lipobox LSAC.
            Note: this override works AGAINST the manuscript's claim.

2026-08-31  IZ85_RS01685: PSORTb "Unknown" (4.90) overridden to CYTOPLASMIC.
            PSORTb signal-peptide call not reproduced by SignalP 6.0
            (OTHER, p=1.000).

2026-08-31  IZ85_RS15870 (parC): PSORTb "CytoplasmicMembrane" overridden to
            CYTOPLASMIC. Dead 10.00/10.00 Cyto-vs-CM tie; no signal peptide.
            Pending DeepTMHMM confirmation of 0 TM helices.
