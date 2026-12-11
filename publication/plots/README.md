# Drawing the manuscript figures

Download `CRC_macrophage_HLA-II_supporting_data.zip` from [Figshare](https://doi.org/10.6084/m9.figshare.34276665). Leave the ZIP intact. In the repository environment, run the following from the repository root with a new output directory outside the checkout.

    python publication/check_release.py /path/to/CRC_macrophage_HLA-II_supporting_data.zip /path/to/output --figures

The command verifies the deposited data, prepares the plotting inputs and writes six 600 dpi RGB TIFFs and fourteen individual PDFs to `output/art/`. The eight supplementary PDFs contain the plots only. Captions and page headers belong to the typeset supplement.

To redraw selected plots, change to `output/analysis/` and run

    python plots/draw_figures.py --select 1 3 S1 S4 --out ../selected

Omit `--select` to draw all figures. Add `--preview` to write PNG previews instead. For Fig. 3 alone, you can also extract the archive and run `python publication/plots/draw_figures.py --select 3 --data /path/to/extracted/figures --out /path/to/plots` from the repository root.

## Inputs and rendering

- `Index.csv` maps the displayed panels to their inputs. Numeric keys count lines in `figures/source_rows.csv` with the header as line 1. Original source keys are retained after renumbering. `Figure_5F` supplies the local matching analysis in Fig. 5b–c.
- The cohort flow and external RNA counts in Fig. 1a come from `results/cohort_flow_verified.csv` and `results/external_rna_flow.csv`. `figure1_symbols.png` contains the four fixed illustrations, traced from an OpenAI-generated design. They encode no measurements.
- Fig. 3 uses the patient effects and intervals in `figures/source_rows.csv`. Only the vertical positions of individual points are offset to prevent overlap. Figs. S1 and S4 use the same source table and share their plotting functions with the original analysis. Fig. S4c pools cell counts within each phenotype and training condition.
- `rna/sensitivity.csv` supplies the three-gene estimates in Fig. 2c. The reg020 display uses cell-centre measurements. The original fluorescence image and instance masks remain with the source study.
- Reference rendering used Matplotlib 3.11.2, Pillow 12.3.0 and Arial Regular and Bold (5.01.2x). Install Arial locally for the closest match. If unavailable, the renderer warns and selects Liberation Sans or DejaVu Sans. Fonts and rendering libraries can change glyph positions and file hashes.
