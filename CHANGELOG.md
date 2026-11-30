# Changelog

## 2.0.0

### Local browser interface

- Run any of the nine analyses from a local browser with `metaKEGG-UI`. The interface provides analysis-specific forms, run logs, PDF previews, individual result files, and ZIP downloads.
- The standard `python -m pip install metaKEGG` includes both the CLI and the local interface. **Load example** is available from the repository checkout.

### Upgrading from 1.0.1

- Analyses require a new or empty output directory. An occupied destination raises `FileExistsError` and keeps the existing results. For repeated runs, give each run a different `output_folder_name` or `folder_extension`.

### Pipeline improvements

- Bulk RNA-seq mapping indexes gene scores and reuses colorbars across pathways.
- Pathway mapping, metadata counts, and compound highlighting include correctness fixes. Invalid worksheet values and missing pathway data produce more specific errors.
- KEGG downloads use timeouts and bounded retries. Output files are published after the analysis completes successfully.

### Python compatibility

- Support Python 3.9 through 3.15. The PDF and Excel dependency updates apply to Python 3.13 and later. Python 3.9–3.12 retains the existing PDF and Excel package pins.
- The repository includes a tox matrix and instructions for running the tests in separate conda environments.

### Citation

- The README includes the full citation for the open-access metaKEGG paper in *Biochemistry and Biophysics Reports*. [Read the paper](https://doi.org/10.1016/j.bbrep.2026.102723)
