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
