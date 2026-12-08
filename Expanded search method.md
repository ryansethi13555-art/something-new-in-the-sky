# Expanded search method

**Sure.** The second phase uses three six degree regions around the centre of Camera 2 in TESS Sectors 40, 54 and 69. The archived TESS SPOC lists determine which stars are eligible. The sample is 800 randomly drawn targets per field. The earlier samples and all comparison stars chosen for this run were excluded. Targets selected in one region were excluded from selection in later regions. [Sample](results/phase2/sample.csv) · [Field and archive record](results/phase2/field_manifest.json) · [Known star recovery](results/phase2/controls.jsonl) · [TESS SPOC archive](https://doi.org/10.17909/t9-wpz1-8s54)

**Sure.** The eclipse search tests the same boxes and uses the same rule as the first phase. The smoother search starts with a sinusoid between 5 and 60 cycles per day and lowers the upper bound for slower sampling. The normalized power must reach 0.06 and the brightness change must be at least 0.0005 magnitude. Each half must show power of at least 0.025 and the peak phases must agree within 0.18 cycle. The original aperture measurements must show power of at least 0.004. These numbers are screening rules. A larger value alone is insufficient evidence for variability. [Search code](phase2_search.py) · [Original eclipse screen](Search%20report.md)

**Sure.** I check the periods and identities in the published TESS catalogues, the live International Variable Star Index, Gaia, and positional searches through VizieR. The archive pixel cutouts come from independently extracted regions of the calibrated TESS images. Before using them I verify their ZIP and FITS checksums. Within each cutout I fit where the change in light comes from and compare that position with the target and nearby Gaia sources. I tried up to eight additional sectors per lead, prioritizing shorter sampling intervals and different detectors. A dossier requires at least two sectors with a clearly preferred target position. When the evidence is ambiguous, the public ledger records the rejection. For short periods I compare the peak with other stars on the same detector. [Catalogue checks](phase2_catalogues.py) · [Pixel and repeat checks](phase2_followup.py) · [Dossier checks](phase2_dossiers.py)

**Sure.** One record in the sample ledger represents one selected star. It includes the archive URL and the SHA256 of the downloaded file when available. A published Gaia flag of POSSIBLE records a prior suspicion of variability. I keep those targets out of the new star queue and preserve the TESS measurements. The catalogue and follow up ledgers record the narrowing of the search from detected patterns to cases with enough evidence. The raw measurements and image cutouts used for dossier candidates are kept alongside the dossier or linked to their exact archive files. The sample includes known stars and can contain stars too faint to search after removing flagged data.

## Reproduce the run

```sh
python phase2_search.py select
OPENBLAS_NUM_THREADS=1 python phase2_search.py controls
OPENBLAS_NUM_THREADS=1 python phase2_search.py sample
OPENBLAS_NUM_THREADS=1 python phase2_catalogues.py --retry
OPENBLAS_NUM_THREADS=1 python phase2_followup.py
OPENBLAS_NUM_THREADS=1 python phase2_dossiers.py
OPENBLAS_NUM_THREADS=1 python phase2_injections.py
python phase2_summary.py
python sector17_followup.py
```

**Sure.** The search uses the packages in [requirements.txt](requirements.txt) and a C compiler to run the same eclipse calculation on the larger sample. The survey FITS files are already public at MAST. The group ledger records the exact URLs and hashes for the bulk data. [Archive use terms](https://archive.stsci.edu/publishing/data-use) · [CDS terms](https://cds.unistra.fr/legals/) · [Gaia Archive](https://gea.esac.esa.int/archive/)
