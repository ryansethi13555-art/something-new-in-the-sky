# Something New in the Sky

**Sure.** This project used public TESS measurements to look for previously unreported variable stars. Ryan Sethi directed the project and set its evidence rules. An AI research agent wrote and ran the analysis. The candidate is a low amplitude variable from TESS data. The catalogue record and the research evidence are separate milestones.

- [Expanded search report](Expanded%20search%20report.md)
- [Ranked VSX queue](VSX%20queue.md)
- [Expanded search method](Expanded%20search%20method.md)
- [One page guide to variable stars](How%20we%20detect%20a%20variable%20star.md)
- [First phase report](Final%20report.md)
- [Director’s Log](Director%27s%20Log.md)
- [Candidate dossier](Candidate%20dossier.md)
- [VSX submission worksheet](VSX%20submission.md)
- [Recovery report](Recovery%20report.md)
- [Search report and evidence](Search%20report.md)

**Sure.** The repository records the [archive URL and hash of each observation file](results/observation_manifest.json), the selected targets, the search results, the catalogue checks and the figures. The original TESS data and observing documentation remain available from MAST. The sector images are TESS SPOC data from Caldwell and colleagues. The separately generated image cutouts are from TESScut. The catalogue evidence was obtained from the Gaia ESA Archive, CDS VizieR and SIMBAD, and AAVSO VSX. Original sources retain their published terms. [MAST data use](https://archive.stsci.edu/publishing/data-use) · [TESS SPOC data](https://doi.org/10.17909/t9-wpz1-8s54) · [TESScut method](https://ui.adsabs.harvard.edu/abs/2019ascl.soft05007B/abstract) · [VizieR](https://doi.org/10.26093/cds/vizier) · [Gaia acknowledgements](https://gea.esac.esa.int/archive/documentation/GDR4/) · [VSX catalogue citation](https://ui.adsabs.harvard.edu/abs/2006SASS...25...47W/abstract) · [CDS terms](https://cds.unistra.fr/legals/)

## Reproduce the measurements

**Sure.** The programs run from the repository root with Python and the packages listed in [requirements.txt](requirements.txt). The archived comparison curves and the two fixed target samples are saved under `observations`. The full eclipse result records include each file’s SHA256 hash. `pilot.py` uses the archive target table and the seeds recorded in the Director’s Log. With the original observations present it reuses them.

```sh
python software_check.py
python search.py observations/*.fits
python pilot.py cadence_controls
python pilot.py pilot
python pilot.py extension
python review_pilot.py pilot --plots
python review_pilot.py extension --plots
python pixel_check.py
python smooth_signal_check.py
python smooth_recovery.py
python extension_followup.py
python candidate_summary.py
python smooth_pixel_check.py
python verify_candidate.py
```

**Sure.** For the last command, the manifest in [verification.json](results/recheck/verification.json) includes the MAST URLs for the fresh copies and the separate cutouts. The fresh target pixel files reproduce the original files’ hashes exactly. Put the downloaded fresh copies at the paths in the manifest. The TESS pixel model code also reads the public model profiles from MAST.
