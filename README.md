# Astro Rotation Kit

A small Python toolkit for reproducible baseline analysis of galaxy rotation curves. It provides SPARC-style table ingestion, fixed stellar mass-to-light baryonic predictions, normalized two-parameter NFW fits, and machine-readable fit diagnostics.

This is an early-stage research software package, not a validation of any new gravity model. It is intended to help students and researchers reproduce and inspect conventional least-squares baselines.

## Install and try

Python 3.10 or newer:

```sh
python -m venv .venv
source .venv/bin/activate
python -m pip install -e .
python examples/generate_synthetic.py --output synthetic.mrt
astro-rotation synthetic.mrt --output fits.csv
python -m unittest discover -s tests -v
```

The example contains seeded synthetic data, **not** an observed galaxy. On Windows use `.venv\\Scripts\\activate` instead of the Unix activation command.

## Real observations

Obtain the SPARC mass-model table (`MassModels_Lelli2016c.mrt`) from the [SPARC database](https://astroweb.case.edu/SPARC/), and follow the source's data-use and citation requirements. The data are not bundled or redistributed here.

```sh
astro-rotation MassModels_Lelli2016c.mrt --output results/fits.csv
```

The expected columns are ID, distance (Mpc), radius (kpc), observed speed and its uncertainty (km/s), gas, disk and bulge speed contributions (km/s), and two surface brightness columns.

## Interpretation and limitations

- The baryon-only model uses fixed stellar M/L values (disk 0.5, bulge 0.7 by default); these are configurable model assumptions, not universal constants.
- The NFW amplitude is the halo circular speed at its scale radius, not a virial speed or mass. It has two fitted parameters. Positive parameter bounds are broad and not cosmological priors.
- Errors are treated as independent Gaussian measurements. An optional error floor is explicit.
- Output includes chi-square, RMSE, relative AIC and relative BIC (shared constants omitted). Compare only the same observations and errors. Invalid fits must not be interpreted as physically meaningful.
- The toolkit does not marginalize over distances, inclination, stellar populations, correlated errors, or halo priors; nor does it perform posterior inference. No physical discovery is claimed.
- The parser is for the whitespace-delimited SPARC mass-model format; the supplied tests use synthetic rows. Real-catalog ingestion and benchmark comparisons remain to be independently validated.

## Data citation

Lelli, F., McGaugh, S. S., & Schombert, J. M. (2016). SPARC: Mass Models for 175 Disk Galaxies with Spitzer Photometry and Accurate Rotation Curves. *The Astronomical Journal*, 152, 157. [doi:10.3847/0004-6256/152/6/157](https://doi.org/10.3847/0004-6256/152/6/157).

Cite the original observational sources as appropriate.

## Contributions

See CONTRIBUTING.md. Report reproducible examples, numerical issues, data-format incompatibilities, and test failures.
