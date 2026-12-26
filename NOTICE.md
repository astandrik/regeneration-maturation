# Authorship, AI use and licensing

Anton Standrik posed the research question and directed the study. He personally checked the proofs, results, code and figures and takes responsibility for this work.

OpenAI GPT-6 in Codex contributed substantially to the analysis, mathematical formulation and proofs, extraction of information from published figures, literature search, implementation, Lean formalization, verification, figure generation, writing and revision. GPT-6.3 Astra in OpenResearch contributed to independent calculations and critical checks. An initial review began with the original study and introduced timing examples and sensitivity questions. A later reader independently inspected the manuscript and original study before receiving any author code. That reader supplied an independent numerical reading, a three-mean bound, the short counting argument, an exceptional-date test, a check of when ties are necessary, and a comparison under common fractional delays. The analysis subsequently checked these contributions, tested new assumptions and revised the manuscript. All programs and numerical outputs refer to one published study.

The AI review process is distinct from scientific peer review by a person. The design was exploratory. Candidate histories are mathematical constructions and were not collected in a laboratory.

## License boundaries

The [MIT license](LICENSE) covers the original software, verification routines, proof code and software documentation to the extent rights subsist. The manuscript and the original scientific figures in the typesetting materials are separate from that software license. The MIT terms do not grant rights to the source PDFs, study data, third-party fonts, interpreters or dependencies. See [DATA.md](DATA.md) for input provenance and treatment. Both links and checksums of the original PDFs are supplied for local use.

[orx_figstyle.py](figs/orx_figstyle.py) is an unmodified copy of the [OpenResearch figure helper](https://github.com/alphaXiv/OpenResearch/blob/67fde0c6ce5432fe41e6c44a3d8cf1a64064b5a6/agent-skills/orx-figures/assets/orx_figstyle.py) from version 0.2.32. Its [original MIT notice](figs/ORX-LICENSE.txt) is included separately. The measured SHA-256 of the module is `9372d4ebbc32c9fdbb364adf76fdcf2b0708a4c50490fc639f06c9af360a61d9`.
