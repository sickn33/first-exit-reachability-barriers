# Computer-Assisted Barrier Certificates for Certified Non-Reachability in Low-Thrust Orbital Escape

**Niccolò Lucioli** · [ORCID](https://orcid.org/0009-0002-6012-442X) · [Manuscript PDF](Certified_Low_Thrust_Escape_Reachability_Barriers.pdf) · [Companion artifact](https://github.com/sickn33/propulsion-certificate-transfer/tree/v1.0.0)

Standalone verification and figure-reproduction bundle for `main.tex` (`Certified_Low_Thrust_Escape_Reachability_Barriers.pdf`).

## Rebuild and verify

Requirements: Python 3.14+ (`numpy`, `scipy`, `matplotlib`, `python-flint`) and a C++17 compiler without `-ffast-math` (plus `tectonic` to compile the PDF).

```sh
python3.14 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python verification/verify_all.py
python make_figures.py
tectonic main.tex
```

## Verification hierarchy

1. **Scalar energy–propellant bound (`verification/verify_all.py`)**: Independently checks $D_{\min} \le D_{\max}$ across all 320 cases, confirming all 160 chemical exclusions (minimum shortfall `0.245581 km/s`) and confirming that all 23 excluded electric cases pass the scalar bound.
2. **Exact rational Bernstein certificates (`verification/verify_outer.py`)**: Uses `python-flint` (`fmpq_mpoly`) to verify two piecewise-linear anisotropic barriers (cases 256, 278; 4,224 boxes) and six piecewise-bilinear directional barriers (cases 167, 244, 267, 288, 299, 309; 19,616 boxes) over exact rational conversions of the stored binary64 witnesses (23,840 boxes total).
3. **4D mass-dependent Taylor-interval certificate (`verification/verify.py`, `verification/mass_taylor.cpp`)**: Verifies initial inclusion and terminal-shell energy in exact rational Bernstein form, and proves negative invariant derivatives across 12 radial cells × 14 directional cells and 3 mass regimes using outward-rounded IEEE-754 binary64 first-order Taylor enclosures (`233,566` boxes vs. `1,118,945,212` boxes under natural interval evaluation), certifying $v_\infty \le 1.736935\ \mathrm{km/s}$ for case 319.
4. **Equinoctial replay checks (`data/fresh_replay_.002.json`, `data/fresh_replay_.005.json`)**: Audits all 137 positive reachability witnesses under no-reset DOP853 physical propagations.

## Directory layout

| Path | Contents |
|---|---|
| `data/` | 320-case table, barrier summary, 137-case no-reset equinoctial replay reports, certificates |
| `verification/` | Exact FLINT Bernstein verifiers, C++17 outward-rounded Taylor kernel, unified verification runner |
| `results/` | Generated verification reports (`outer_proofs.json`, `reference_proof.json`, `verification_summary.json`) |
| `make_figures.py`, `figures/` | Publication figure builder and generated PDFs |
| `main.tex` | Full manuscript source |

## Verify the downloaded files

From the root of the v1.0.0 snapshot, before regenerating any files:

```sh
shasum -a 256 -c SHA256SUMS.txt
```

`MANIFEST.json` lists the files and their sizes. The verification and build
commands can overwrite generated results and figures. Tectonic may require
internet access on first use to fetch its TeX bundle.

## License

Executable source code (`.py`, `.cpp`, and `.m`) is released under the
[MIT License](LICENSE). The manuscript (LaTeX and PDF), figures, data,
certificates, and generated results are released under
[Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/).
