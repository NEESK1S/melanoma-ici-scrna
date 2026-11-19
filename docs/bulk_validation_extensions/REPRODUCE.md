# Reproduce the state–abundance and cohort comparison analyses

The [analysis runner](../../scripts/bulk_validation_extensions/run_bulk_validation_extensions.py) regenerates the [state–abundance and within/cross-cohort results](README.md) from public study supplements. They require Git with the repository history and Python 3.13. From the repository root:

```sh
python3.13 -m venv .venv-reproduce
. .venv-reproduce/bin/activate
python -m pip install -r scripts/bulk_validation_extensions/requirements.txt
python scripts/bulk_validation_extensions/run_bulk_validation_extensions.py
```

The script verifies downloads against [the source manifest](../../scripts/bulk_validation_extensions/sources.json), including the pinned HGNC mapping. Inputs are cached under `data/raw/analysis_reproduction/`. To reuse already downloaded files, pass `--cache PATH` with the cohort directories (`hugo/`, `riaz/`, `gide/`, `liu/`) directly under that path. Every cached file is verified before use. If a source site is unavailable, place the matching supplement in its cache path and rerun.

Generated tables and PNGs go to `data/processed/analysis_reproduction/`. To run again with the same input cache, pass a new path with `--output PATH`. The script compares all five tables against the committed results with numerical tolerances before writing output. Plot rendering can vary with the platform and font environment.

The analyses preserve their respective preprocessing and model rules. State–abundance uses Step 6 at `85b159a` with the documented duplicate-row correction and Riaz marker aliases. Within/cross-cohort uses Step 6 at `6f85593` and checks its cross-cohort predictions against archived Step 9 predictions. See [Methods and provenance](METHODS.md) for the statistical details.
