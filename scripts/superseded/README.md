# Superseded scripts

These are earlier versions, kept so the development of the analysis stays
visible. They are NOT part of the pipeline and several of them contain bugs
that were the reason for replacing them. Do not run them expecting results.

The live pipeline is listed in the repository README.

- **analyse.py** — replaced by analyse2.py, which rebuilds the score table from the pose files instead of trusting a CSV
- **interactions.py** — first attempt; failed on protein bond perception
- **interactions_fixed.py** — second attempt; still hit the Windows multiprocessing loop
- **interactions_v3.py** — working single-seed version, superseded by the three-seed consensus in interactions_v4.py
- **diag_prolif.py** — one-off diagnostic used to find out which protein reader and ligand route worked
- **verify_admet.py** — superseded by verify_admet2.py
- **run_docking.py** — serial docking driver, superseded by dock_parallel.py
