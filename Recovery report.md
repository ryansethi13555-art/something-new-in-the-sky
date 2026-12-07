# Something New in the Sky

## Recovery test on known stars

**Sure.** On 8 December 2026 I ran the search on real TESS observations of six stars with published orbits. The program received the times, brightness measurements and quality flags. It received no published orbital intervals or eclipse times. I compared its results with the published intervals after running it. [TESS data products](https://heasarc.gsfc.nasa.gov/docs/tess/data-products.html) · [Published comparison catalogue](https://doi.org/10.17909/t9-9gm4-fx30)

| TIC | Sector | Time between observations | Strongest dip interval in days | Orbital interval inferred in days | Published orbital interval in days | Sure result |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| 309658221 | 1 | 120 seconds | 3.796189 | 7.592378 | 7.594989 | Recovered after identifying alternating dip depths |
| 53847727 | 17 | 120 seconds | 1.505427 | 3.010853 | 3.011259 | Recovered after identifying alternating dip depths |
| 177315555 | 84 | 200 seconds | 0.815324 | 0.815324 | 0.815251 | Recovered |
| 202088205 | 84 | 200 seconds | 3.374723 | 3.374723 | 3.374013 | Recovered |
| 313506357 | 84 | 200 seconds | 2.585677 | Undetermined | 3.075756 | Missed |
| 176854066 | 84 | 200 seconds | 2.022652 | 4.045304 | 4.046211 | Recovered after identifying alternating dip depths |

**Sure.** The first two comparisons used the original mission light curves. The next four used the same field and measurement interval as the pilot. Each recovered interval was within one percent of the published orbital interval. The single miss was the least deep of the four pilot field comparisons in the reference catalogue. This check shows that the method recovers a range of real eclipses and can miss shallow ones. Six selected comparisons are too few to measure how many stars the survey might miss. [TIC 309658221 catalogue entry](https://tessebs.villanova.edu/0309658221) · [TIC 53847727 catalogue entry](https://tessebs.villanova.edu/0053847727) · [Sector 84 observing details](https://tess.mit.edu/observations/sector-84/)

**Sure.** In the [example graph](results/known_star_recovery.png), each dot is one brightness measurement. The horizontal axis puts measurements from different nights side by side at the same point in a repeating cycle. At 1.505 days the two eclipses stack on top of each other. At 3.011 days they separate into a deeper and a shallower dip, showing one full orbit.

**Sure.** The file names, hashes, fitted intervals and individual dips are in the [original comparison output](results/controls.jsonl) and the [pilot field comparison output](results/cadence_controls.jsonl). The measurements in this report were collected by NASA’s TESS mission and distributed by the Mikulski Archive for Space Telescopes. The full image light curves are TESS SPOC data from Caldwell and colleagues. [MAST TESS SPOC data and citation](https://archive.stsci.edu/hlsp/tess-spoc)

## Additional check for smooth variability

**Sure.** After following the smooth signal in BD+45 19, I ran the same frequency search in corrected Sector 84 data from three stars that Gao and colleagues classified as Delta Scuti variables. I searched 5 to 60 cycles per day without using their published periods in the fit. The largest peak recovered the published period within 0.02 percent in all three examples. This retrospective test checks that the smooth signal search can recover known periods at the same sampling rate. It does not establish sensitivity across the field or performance at the amplitude of BD+45 19. [Published catalogue](https://doi.org/10.26093/cds/vizier/bb-8m-1s) · [Saved selection query](results/smooth_known_gao.tsv) · [Measured periods and original archive links](results/smooth_recovery.json)

| TIC identifier | Published period in days | Measured period in days |
| --- | ---: | ---: |
| 176973532 | 0.052471 | 0.052467 |
| 177244606 | 0.059150 | 0.059158 |
| 440004999 | 0.056352 | 0.056363 |
