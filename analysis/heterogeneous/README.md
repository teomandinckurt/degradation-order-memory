# Heterogeneous-coupling analyses (Section 5 of the manuscript)

Earlier runs (exp1–exp4) with heterogeneous block coupling. Scripts import `exp1_v4`, `exp2_v1`, `audit_snr_v1` from `analysis/`:

    cd analysis/heterogeneous && PYTHONPATH=.. python exp3_v1.py 12 10 M1,M2,M3,M4,M5
    cd analysis/heterogeneous && PYTHONPATH=.. python exp4_v1.py 12 10

- `exp1_v1/v2*`: main heterogeneous table and size/coupling decomposition (earlier code version, same operators).
- `exp2_v1_raw.txt`: heat-bath runs. `exp3_*`: matched assignments (M1), uniform gains (M2), M4, M5.
- `exp4_onkayit_v1.md`: predictions H1–H4, written before the exp4 run and stored as a time-stamped project document (not a public commit).
