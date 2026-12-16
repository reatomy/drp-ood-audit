# Per-fold support for the target-study local floor

Fold assignment: `16_crossstudy_report.local_floor_preds` puts a random permutation of the target rows into `LOCAL_FLOOR_FOLDS` folds round robin (`np.random.default_rng(seed).permutation(n) % n_folds`), seed 0 for the headline fit and seeds 0-4 for the five out-of-fold seeds. A cell line or drug missing from a fitting fold gets a count of 0 and therefore an effect of exactly 0.

Counts below are per source training fold, over the scored (row-aligned) target rows of that fold.

| direction | fold | scored rows | unique drugs | unique cells |
|---|---|---|---|---|
| CTRPv2 to CCLE | 0 | 4,696 | 24 | 443 |
| CTRPv2 to CCLE | 1 | 5,054 | 24 | 474 |
| CTRPv2 to CCLE | 2 | 4,714 | 24 | 443 |
| CTRPv2 to CCLE | 3 | 4,703 | 24 | 443 |
| CTRPv2 to CCLE | 4 | 4,713 | 24 | 443 |
| CTRPv2 to CCLE | 5 | 4,729 | 24 | 443 |
| CTRPv2 to CCLE | 6 | 4,675 | 24 | 443 |
| CTRPv2 to GDSC1 | 0 | 267,979 | 378 | 938 |
| CTRPv2 to GDSC1 | 1 | 269,846 | 378 | 943 |
| CTRPv2 to GDSC1 | 2 | 268,126 | 378 | 938 |
| CTRPv2 to GDSC1 | 3 | 268,024 | 378 | 938 |
| CTRPv2 to GDSC1 | 4 | 268,099 | 378 | 938 |
| CTRPv2 to GDSC1 | 5 | 267,999 | 378 | 938 |
| CTRPv2 to GDSC1 | 6 | 268,177 | 378 | 938 |
| CTRPv2 to GDSC2 | 0 | 196,698 | 287 | 936 |
| CTRPv2 to GDSC2 | 1 | 197,959 | 287 | 941 |
| CTRPv2 to GDSC2 | 2 | 196,723 | 287 | 936 |
| CTRPv2 to GDSC2 | 3 | 196,651 | 287 | 936 |
| CTRPv2 to GDSC2 | 4 | 196,688 | 287 | 936 |
| CTRPv2 to GDSC2 | 5 | 196,677 | 287 | 936 |
| CTRPv2 to GDSC2 | 6 | 196,808 | 287 | 936 |
| GDSC1 to GDSC2 | 0 | 149,887 | 287 | 936 |
| GDSC1 to GDSC2 | 1 | 150,662 | 287 | 941 |
| GDSC1 to GDSC2 | 2 | 149,856 | 287 | 936 |
| GDSC1 to GDSC2 | 3 | 149,765 | 287 | 936 |
| GDSC1 to GDSC2 | 4 | 150,656 | 287 | 941 |
| GDSC1 to GDSC2 | 5 | 149,906 | 287 | 936 |
| GDSC1 to GDSC2 | 6 | 150,649 | 287 | 941 |
| GDSC2 to GDSC1 | 0 | 230,113 | 378 | 938 |
| GDSC2 to GDSC1 | 1 | 230,137 | 378 | 938 |
| GDSC2 to GDSC1 | 2 | 231,337 | 378 | 943 |
| GDSC2 to GDSC1 | 3 | 230,085 | 378 | 938 |
| GDSC2 to GDSC1 | 4 | 230,114 | 378 | 938 |
| GDSC2 to GDSC1 | 5 | 231,456 | 378 | 943 |
| GDSC2 to GDSC1 | 6 | 229,981 | 378 | 938 |

## Summary

| direction | folds | mean rows/fold | drugs/fold min-max | cells/fold min-max | union drugs | union cells |
|---|---|---|---|---|---|---|
| CTRPv2 to CCLE | 7 | 4,754.9 | 24-24 | 443-474 | 24 | 474 |
| CTRPv2 to GDSC1 | 7 | 268,321.4 | 378-378 | 938-943 | 378 | 943 |
| CTRPv2 to GDSC2 | 7 | 196,886.3 | 287-287 | 936-941 | 287 | 941 |
| GDSC1 to GDSC2 | 7 | 150,197.3 | 287-287 | 936-941 | 287 | 941 |
| GDSC2 to GDSC1 | 7 | 230,460.4 | 378-378 | 938-943 | 378 | 943 |
