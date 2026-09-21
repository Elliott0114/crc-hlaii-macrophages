"""Shared reader-facing names for the fixed analyses."""
MODEL_LABELS = ['M0: markers + depth', 'M1: + reference backgrounds', 'M2: + both scores']
SCORE_LABELS = ['FOLR2-related score', 'Inflammatory score']
FDR_GENES = ['CSF1R', 'MMP9', 'S100A9', 'CXCL8', 'SPP1', 'PADI4', 'ARG1', 'CXCR2']
BASELINE_ROWS = ['SPP1: whole myeloid', 'SPP1: mono/macrophage',
                 'Heterodimer: whole myeloid', 'Heterodimer: mono/macrophage']
SAMPLING_HEADERS = ['Sampling stage', 'Definition']
COVERAGE_HEADERS = ['Patient ID', 'Compartment', 'Cells before treatment',
                    'Cells after treatment', '≥20 cells at both stages',
                    'dMMR', 'Chemotherapy combined']
