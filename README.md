# Regeneration and maturation in Platynereis

Analysis software, mathematical checks and reproduction materials for Anton Standrik, *How much of the lifespan gain in regenerating worms came before recorded maturation?*

[Preprint on alphaXiv](https://www.alphaxiv.org/abs/2612.regeneration-maturation) · [Article DOI](https://doi.org/10.83249/a9gg-n035) · [Software DOI](https://doi.org/10.5281/zenodo.25659066) · [AI use and licenses](NOTICE.md)

Version 1.0.0 includes the programs, selected proofs in Lean and the manuscript source. The original study PDFs must be obtained separately. See [data provenance and access](DATA.md).

The analysis concerns two families in a [published preprint by Ribeiro and colleagues](https://doi.org/10.64898/2026.11.16.767108). It asks how much of the difference in mean days alive can be assigned to time before the recorded landmark, using every worm with a known death age.

At the reference tolerance of three pixels, the survival and daily state panels give minimum shares of 96.03% and 91.65%. The critical observation in HE-02 is that at least one control record must have a gap of 21 days or more between the two recorded landmarks. We have no animal-level dates with which to explain that interval. The curves do not determine the sign of the full-period difference in days after maturation.

## First checks

```sh
python3 -B replay.py --integrity-only
python3 -B replay.py --self-test --verbose
```

The first command checks the distribution. The second runs synthetic tests and does not use the biological data. The actual study calculation needs the [two source PDFs](DATA.md), placed outside this directory. The Python reader needs the packages in [requirements-reader.txt](requirements-reader.txt).

```sh
python3 -B replay.py --pdf "$ARTICLE" "$SUPPLEMENT" --out ../calculated
```

The command regenerates the rank inputs, numerical results, witness histories, table rows and interactive Russian summary from local files. Use a new output directory or omit the output argument for a temporary check. No credentials, network access or extra services are needed for the calculation.

## What is included

- [Reproduction and versions](REPRODUCE.md) covers alternative Python interpreters, R, Lean and the cached typesetting toolchain.
- [Data provenance](DATA.md) gives stable links, hashes, figure positions, assumptions, reader differences and exclusions.
- [Results and tests](EVIDENCE.md) maps paper claims to calculations, uncertainty sets and files. [Additional analyses](AUXILIARY.md) describes exploratory outputs that do not support the main claims.
- [Scope of Lean verification](FORMAL-SCOPE.md) distinguishes checked lemmas from continuous arguments and empirical assertions.
- The LaTeX source is under [paper](paper/paper.tex). The replay generates numerical rows before compiling. The data, citation and AI-use boundaries are in [NOTICE.md](NOTICE.md).

## Interpretation

The bounds describe compatible histories of the recorded samples under stated rules. The data come from one study, with different parents and housing across the two comparisons. The work is not a clinical recommendation. All labeled dates in the certificates are constructed mathematical examples. None represents an identified experimental worm.
