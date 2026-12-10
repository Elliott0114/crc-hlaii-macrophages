# Plotting inputs

Run the archive checker from the repository root to create the analysis directory and build the plotting lookup from its source rows. In that directory run

    python plots/check_display_data.py
    python plots/draw_figures.py --out display_output --select 1 2 3 4 5 6 S2 S3 S5 S6 S7 S8

The current panel names are in Index.csv. Integer plotting keys refer to one-based lines in figures/source_rows.csv including the header. Figure_5F is a source identifier for Fig. 5b–c. The same convention preserves the source identifiers of the renumbered supplementary panels. The matching counts and leave-one-out ranges for Figs. S3 and S5 are reported in the captions. Baseline and change correlations and the additional depth checks remain available as underlying values.

Fig. 3A–D reads the patient differences, estimates and intervals in `figures/source_rows.csv` by panel, programme, endpoint and cohort. After extracting the Figshare archive, run the following command in the repository root to draw these panels alone.

    python publication/plots/draw_figures.py --select 3 --data /path/to/extracted/figures --out display_output

The original used Arial 2.82 and PyMuPDF for TIFF conversion. Other font versions or the Matplotlib rasteriser can change individual pixels. Figs. S1 and S4 use the original artwork. Their source analyses are in the original workflow. Captions are in Supplementary_material.pdf. The reg020 display uses cell-centre measurements. The fluorescence source file and instance masks are not distributed.

Source inputs and summary outputs for Fig. 2c, Table S5, and Table S6. `rna/sensitivity.csv` supplies the original three-gene score under both macrophage definitions in Fig. 2c.
