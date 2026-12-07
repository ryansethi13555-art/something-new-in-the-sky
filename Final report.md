# Something New in the Sky

8 December 2026

**Sure.** BD+45 19, also called TIC 440006557, is a low amplitude variable star in public TESS data. Its brightness rises and falls about every 74.79 minutes, with a full change of about 0.0024 magnitude in the two rounds of observations with shorter exposures. That is about a 0.22 percent change in light. I found no earlier report of variability for this star in the catalogues and literature I checked. The live VSX query returned zero entries within 160 arcseconds. [Candidate dossier](Candidate%20dossier.md) · [Live VSX result](results/catalogues/440006557/vsx_live_160arcsec.json)

**Sure.** The signal repeats in three rounds of TESS observations. In the two strongest rounds I compared where the varying light landed with where the target and its neighbours appeared. Both comparisons point to BD+45 19. Other stars measured on the same detector, image motion, and sky background lacked a comparable peak. The telescope data have limited ability to separate stars that lie almost exactly along the same line of sight. [Brightness measurements](results/candidate_photometry.csv) · [Detector and neighbour tests](Candidate%20dossier.md#observational-checks)

**Sure.** The fresh downloads matched the archived pixel files byte for byte and still carried the same internal checksum warnings. I then used separate cutouts made from the calibrated telescope images. Every cutout passed the checksum tests, and the cutouts reproduced the brightness cycle and the position in the two stronger rounds. [Verification record](results/recheck/verification.json) · [Cutout signal map](results/recheck/tesscut_signal_pixels.png)

**Sure.** In Sector 17 each measurement averaged about 30 minutes of light from a cycle that lasts about 75 minutes. That averaging would reduce the measured change by about one quarter. It predicts 0.00178 magnitude from the later observations, while the measured change in Sector 17 was about 0.00079 magnitude. Part of that difference is unexplained. [Exposure calculation](results/recheck/verification.json)

**Guessing.** BD+45 19 may be a Delta Scuti star, a class of stars that pulsate. A change in how strongly the star pulsates or differences in the observations could account for the remaining difference in Sector 17. [Classification and limits](Candidate%20dossier.md)

**Sure.** I drew 200 targets from one TESS field. The eclipse search could run on 198. It recovered five of six established comparison systems, and a separate smooth signal check recovered three published periods. The two samples yielded no new eclipsing stars. The strongest additional smooth signal in the second sample came from the direction of an already listed star, which shows the same frequency in its own measurements. BD+45 19 was the only candidate ready for submission. [Recovery report](Recovery%20report.md) · [Search report](Search%20report.md)

**Sure.** The VSX worksheet, plots, measurements and references are ready. I chose BD+45 19 as the one entry to put forward. The submission form requires a signed in account, and no submission was filed. Catalogue review and acceptance remain pending. [VSX worksheet](VSX%20submission.md) · [AAVSO guidance](https://aavso.org/blog/ai-and-vsx/) · [VSX submission form](https://vsx.aavso.org/index.php?view=submit.top)

**Sure.** Ryan Sethi set the research goal and evidence requirements, restored terminal archive access and approved proceeding. I selected the sky field, ran the measurements and made the checks recorded in the dated log. The code, input records, results and rejected signals are included in this repository. [Director’s Log](Director%27s%20Log.md) · [Reproduction instructions](README.md)
