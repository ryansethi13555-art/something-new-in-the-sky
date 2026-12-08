# How we detect and defend a variable star

**Sure.** TESS takes repeated pictures of the same part of the sky. We add up the light in a small group of pixels around a star and plot the result against time. This is a light curve. We set aside measurements that the telescope team flagged. We keep both the original brightness measurements and a version corrected for common telescope effects.

**Sure.** We try many possible times between repeats. For eclipses we ask whether several dips line up at the same interval. For smooth changes we look for a repeating rise and fall. We then put each measurement at its place within one cycle, from zero to one. If successive cycles pile up into the same shape, the pattern is easier to see. That picture is called a folded light curve. Two dips per orbit can make the computer pick half the true period.

**Sure.** A convincing pattern should appear in more than one part of the record and return when TESS looks again. It should appear in the original brightness measurements as well as the corrected ones. We compare the signal with checks of where the telescope was pointing and how bright the background was. Before trusting the search on new targets, we ran it on stars whose periods had already been published. Recovery shows that the search works on those examples. It does not tell us how many faint signals we missed.

**Sure.** To find which star varied, we go back to the images. For eclipses, we subtract images taken during a dip from images taken just before and after. For a smooth cycle, we measure how much every pixel rises and falls at the same rate. We put the positions of nearby stars from Gaia on that map. A neighbour can add light to the same group of pixels and create a convincing false signal. We expect the changing light to fall where our target sits in separate observations.

## Questions a reviewer may ask

**How do you know it repeats?** **Sure.** Show the original brightness and folded plots from separate observing rounds. Give the measured period, its uncertainty and the size of the change. State the observing band. For BD+45 19 the clearest measurements show a 74.79 minute cycle and a full change near 0.0024 magnitude in the TESS band.

**Could it be another star or a telescope effect?** **Sure.** Show the image of the changing light, the mapped neighbours and the different rounds of observations. Explain which nearby star would have to produce the change. Point to the motion and background checks. Two stars closer together than Gaia can resolve can remain hard to distinguish.

**What is new and what is still uncertain?** **Sure.** Give the star’s identifiers, the date of the catalogue queries and the sources checked. A named star can have previously unreported variability. Catalogue acceptance is a separate milestone. **Guessing.** Give a proposed type only if the observations support it, and say what measurement could change that classification.

## What to show for each star

**Sure.** For BD+45 19, point to the two maps that separate it from the reported neighbour. Explain the longer exposures and the unexplained remainder in Sector 17.

**Sure.** For TIC 123312445, show the same 55 minute cycle and three agreeing image maps. For HD 338233, show why the same star wins the image comparison in three very crowded fields. For TIC 336010830, lead with the two clear source maps and mention the third sector with a matching period and a weaker position fit. Its earlier spectral classification is in the bibliography. [Candidate plots and records](VSX%20queue.md)

**Sure.** Ryan set the question and evidence rules. An AI agent ran the analysis. [Director’s Log](Director%27s%20Log.md) · [AAVSO submission manual](https://vsx.aavso.org/_images/Manual.pdf)
