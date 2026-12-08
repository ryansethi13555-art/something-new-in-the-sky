# Something New in the Sky · Expanded search report

8 December 2026

**Sure.** I chose 2,400 stars across three TESS fields and searched 2,400 usable records. The wide search produced **3 new candidates with VSX dossiers**. Including BD+45 19 from the first phase, the queue contains **4 entries**. Each new candidate is a low amplitude variable seen in public TESS observations. I found no earlier report of its variability in the checked sources. No VSX submission was filed or accepted. [Ranked queue and short remarks](VSX%20queue.md) · [First phase results](Final%20report.md)

## What survived

| Rank | Star | Repeat time in minutes | Full change in TESS magnitudes | Sectors with image checks that favour the target |
| --- | --- | ---: | ---: | ---: |
| 1 | [BD+45 19](Candidate%20dossier.md) | 74.79 | 0.0024 | 2 |
| 2 | [TIC 123312445](candidates/123312445/Dossier.md) | 55.16 | 0.0022 | 3 |
| 3 | [HD 338233](candidates/89451681/Dossier.md) | 88.65 | 0.0024 | 3 |
| 4 | [TIC 336010830](candidates/336010830/Dossier.md) | 48.04 | 0.0018 | 2 |

**Sure.** I chose BD+45 19 first because the evidence includes three sectors, two clear sets of source images, a direct test of the nearby reported variable and a repeat check on a different detector. I ranked the newer stars by the number of sectors with successful source checks, then by how well the pixel maps distinguish the target from the next best source. The signed in account holder can submit the first entry on its own. The remaining entries are arranged in groups of up to five to use after the first approval. [Queue and policy](VSX%20queue.md) · [AAVSO rules](https://aavso.org/blog/ai-and-vsx/)

**Guessing.** Some of the cycles are consistent with Delta Scuti pulsation. The brightness and position measurements provide stronger evidence than the proposed physical classifications.

## What was searched and rejected

| TESS sector | Selected | Searched | Below the brightness screen | New dossiers |
| --- | ---: | ---: | ---: | ---: |
| 40 | 800 | 800 | 756 | 2 |
| 54 | 800 | 800 | 690 | 1 |
| 69 | 800 | 800 | 786 | 0 |

**Sure.** Before the wide search, I recovered all ten selected known eclipsing systems and all ten selected known pulsating stars. In the survey sample 168 stars passed one or both brightness screens, before the catalogue and image checks. These are the final dispositions other than those below the initial screen. [Every selected target](results/phase2/target_dispositions.csv) · [Machine readable counts](results/phase2/counts.json) · [Control results](results/phase2/controls.jsonl)

| Disposition | Stars |
| --- | ---: |
| Already reported | 124 |
| Did not meet evidence rules | 22 |
| Dossier ready | 3 |
| Previously suspected by Gaia | 19 |

**Sure.** Gaia lists some sources as possible variables. I kept those targets out of the new star queue and included their TESS measurements in the records. For a separate sensitivity check, I inserted a 74.55 minute signal into 36 real light curves at three amplitudes. The smooth screen recovered 13 of 36 at 0.001 magnitude, 26 at 0.002 magnitude and 33 at 0.004 magnitude. The exercise uses one period and a small sample of stars. The survey can miss real variables, especially faint ones. [Inserted signal results](results/phase2/smooth_injections.json) · [Gaia flag definitions](https://gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu7var/sec_cu7var_intro/ssec_cu7var_dataproducts.html)

## The weaker signal in Sector 17

**Sure.** The longer Sector 17 exposures reduce the expected measured amplitude by about one quarter. After correcting for that averaging, the full change was about 0.95 to 1.03 parts per thousand in Sector 17 and 2.05 to 2.25 parts per thousand in the later observations. Original and corrected photometry, and three separate measurements from the images, all give the same result. The estimate that about 96 percent of the aperture light came from the star stayed similar in all three sectors. I looked for a second nearby frequency that might explain the gap and found no resolved peak with enough amplitude. [Amplitude chart](results/phase2/sector17_amplitude.png) · [Measurements and checks](results/phase2/sector17_amplitude.json)

**Guessing.** The star may have pulsated less strongly during Sector 17. The observations leave the cause open.

**Sure.** The code, candidate observations, archive URLs and hashes, catalogue matches and recorded rejections are public. Ryan Sethi set the project goals and evidence rules, approved the first candidate proceeding and commissioned the wider search. An AI research agent selected fields and performed the analysis, with each decision recorded. The search used free public telescope data. [One page reviewer guide](How%20we%20detect%20a%20variable%20star.md) · [Director’s Log](Director%27s%20Log.md) · [Method and reproduction](Expanded%20search%20method.md)
