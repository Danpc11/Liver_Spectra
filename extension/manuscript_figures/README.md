# Main figures of the manuscript (final versions)

The final figures: vector PDF (183 mm wide) and a 400-dpi PNG of each.

| Figure | File | Made by |
|---|---|---|
| 1 | `Fig1_two_components` | step 58 (block 1); schematic of panel A drawn outside the scripts |
| 2 | `Fig2_two_phases` | step 58 (block 2); copy of `results/rerun/b58` |
| 3 | `Fig3_biology_of_the_two_phases` | step 62b; schematic of panel D drawn outside the scripts |
| 4 | `Fig4_other_layers` | step 58 (block 3); copy of `results/rerun/b58` |
| 5 | `Fig5_reversal` | step 58 (block 5); schematic of panel A drawn outside the scripts |
| 6 | `Fig6_where_the_drugs_act` | step 58 (block 6); copy of `results/rerun/b58` |
| Graphical abstract | `Graphical_Abstract_MASLD` | drawn outside the scripts (raster, 1491 x 1055 px); its curves and points are schematic |

The scripts write the figures with schematic panels to `results/rerun/b58` as dashed frames (`reserve()` in `58_main_figures.py`);
the data panels of Figs. 1, 3 and 5 here are those of the scripts. Figs. 2, 4 and 6 must stay byte-identical to their copies in
`results/rerun/b58` (checked by the tests): redraw them with the scripts and copy them again, never edit them here.
