# Offline reproduction

Use an extracted copy of the software with file names and line endings preserved. No service login, private directory or prior analysis is needed. The runner verifies the distribution, builds a temporary working directory and checks generated products against [EXPECTED.sha256](EXPECTED.sha256). There is no automatic download. Python assertions must stay enabled.

## Check the software without the study files

```sh
python3 -B replay.py --integrity-only
python3 -B replay.py --self-test --verbose
```

The synthetic tests include empty rank systems, labeled two-animal histories, unequal lag bounds, zero or negative denominators, extra observations, response intervals, selection of hidden phases and an adversarial query game. They cannot validate an empirical reading.

## Reproduce the study from the two PDFs

Obtain the exact article and supplement listed in [DATA.md](DATA.md). Keep them outside this checkout. Set ARTICLE and SUPPLEMENT to their paths. Choose a Python environment containing the packages in [requirements-reader.txt](requirements-reader.txt). The interpreter for the rest of the computation uses only the standard library.

```sh
python3 -B replay.py --pdf "$ARTICLE" "$SUPPLEMENT" --reader "$PDF_PYTHON" \
  --out ../calculated --verbose
```

If the primary interpreter has the reader packages, omit the reader option. The optional output directory must be new, outside the source tree and have an existing parent. Without it the run leaves no product directory. Numerical output comprises four reconstructed input tables, 48 result files, 21 certificate files including the supplied equality example, 22 typesetting fragments and a local HTML guide. With the additional figure and typesetting flags this brings the checked inventory to 103 files. The software checks its own version of each file before export.

## Additional checks

```sh
python3 -B replay.py --pdf "$ARTICLE" "$SUPPLEMENT" --reader "$PDF_PYTHON" \
  --r "$RSCRIPT" --lean "$LEAN_SDK" --figures "$PLOT_PYTHON" \
  --typeset "$TECTONIC" --out ../full-check --verbose
```

Each optional flag may be used separately. Set RSCRIPT to the Rscript executable, LEAN_SDK to an installed Lean 4.37.1 directory, PLOT_PYTHON to an interpreter with [requirements-figures.txt](requirements-figures.txt), and TECTONIC to the executable with a populated resource cache. The typesetter runs with untrusted input handling and the cache-only flag. If figures are not regenerated, the original analytical plots included here are used. The main document is [paper/paper.tex](paper/paper.tex). Its table rows are generated in the temporary root. Do not expect a standalone compile from the unpopulated paper directory.

An optional `--all-cuts` run recomputes the three additional HE-02 age profiles with individual graph cuts. Their reference files were produced by this route. The default reconstructs those profiles by state recursion and still uses cuts for the main 6,240 endpoints. The optional mode can take substantially longer. It does not change the target digests.

For a Lean-only addition to the synthetic tests use the following command.

```sh
python3 -B replay.py --self-test --lean "$LEAN_SDK"
```

## Tested configuration

Full replay used macOS on Apple silicon, Python 3.14.7 for the core, Python 3.12.14 for source extraction, Python 3.13.18 for figures, R 4.6.2, Lean 4.37.1 and Tectonic 0.17.0. The code requires Python 3.11 or newer. Two interpreters for reading and plotting are optional but permit matching both tested environments. The build pins a source-date epoch, uses a fixed SVG hash salt and single-threaded numerical backends. A changed font cache, numerical library or TeX resource may cause a byte comparison to fail even if displayed numbers agree. A mismatch must be investigated before claiming exact reproduction.

## What the checks prove

An exact output comparison detects drift. It does not establish a correct biological interpretation. The recovery of the published pixels, the validity of the optimization, the plausibility of the assumptions and evidence about other animals require different checks. See [EVIDENCE.md](EVIDENCE.md) and [FORMAL-SCOPE.md](FORMAL-SCOPE.md). All examples in the certificate files are constructed. No original animal-level data are included.
