# Statistical Detection of Unreliable CO₂ Sensor Records at Biosphere 2

**13 main slides and 4 appendix slides.** The editable LaTeX Beamer document is the master. The PDF and the pages in the offline player come from the same compilation.

| Use | File |
|---|---|
| Read or project the slides | [PDF presentation](ECE639_CO2_Detection.pdf) |
| Edit the talk | [main.tex](main.tex) · [image assets](assets) |
| Show slides with video | [Download the self-contained player](play.html) |
| Rehearse the talk | [English speaker script](SPEAKER_EN.md) · [Пояснения к каждому слайду](NOTES_RU.md) |
| Verify sources, photographs and course policy | [Source notes and credits](SOURCES.md) |
| Inspect the experiment | [Stage 3 reports, figures and aggregate tables](../stage03) |

## Presenting

Download `play.html` (use **Download raw file** on GitHub), then open it locally in a browser. The single file includes all 17 slides and the three MP4 clips. Use the arrow keys to navigate, **F** for full screen, and **V** or **Play clip** on slides 6, 11 and 12. Escape closes the clip. The main English script contains about 1,100 spoken words, approximately nine minutes at 125 words per minute including the short variability demonstration. Appendix slides can be opened for questions.

| Slide | Animation | GIF |
|---|---|---|
| 6 · moving-window features on 1006 | [MP4](../output/ece639_co2/animations/moving_window_1006.mp4) | [GIF](../output/ece639_co2/animations/moving_window_1006.gif) |
| 11 · controlled contraction, sensor 1004 | [MP4](../stage03/animations/variability_reduction.mp4) | [GIF](../stage03/animations/variability_reduction.gif) |
| 12 · historical transition and field LRT | [MP4](../output/ece639_co2/animations/stage02/moving_window_lrt_1006.mp4) | [GIF](../output/ece639_co2/animations/stage02/moving_window_lrt_1006.gif) |

## Rebuilding

From this folder, run the following commands with TeX Live (Beamer, TikZ, Source Sans Pro and Latin Modern), Python 3 and Poppler. The images are included.

```sh
pdflatex -halt-on-error -jobname=ECE639_CO2_Detection main.tex
pdflatex -halt-on-error -jobname=ECE639_CO2_Detection main.tex
python3 build_player.py
```

The optional [figure preparation script](prepare_figures.py) regenerates talk-sized illustrations from repository figures, aggregate simulation tables and a Lorenz numerical example. To also rebuild the two photo crops, pass the licensed originals as `--exterior` and `--slope`. The detector analysis has a separate [offline reproduction guide](../stage03/README.md).
