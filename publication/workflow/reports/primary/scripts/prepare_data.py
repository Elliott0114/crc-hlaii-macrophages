"""Reconstruct frozen RNA measurements from counts; 2026-11-30; no random sampling.

Python/package versions: ../provenance/environment.json. Source files are opened read-only.
"""
import os
from pathlib import Path

from common import ROOT, RUN, CFG, DEFS, IDENTITY, save, write_json, sha, h5_field
import time
import numpy as np
import pandas as pd
import h5py
from scipy import sparse

OLD = ROOT / 'results/atlas'
ATLAS = Path(os.environ.get('CRC_ATLAS_H5AD','crc_atlas_core_czi.h5ad')).expanduser().resolve()


def scores(meta, counts, genes, total):
    raw = pd.DataFrame(counts, columns=genes)
    norm = np.log1p(raw.div(total, axis=0) * 10000)
    frame = meta.reset_index(drop=True).copy()
    frame['total_umi'] = total
    frame['background_umi'] = total - raw[[g for g in DEFS['depth_exclusion_genes'] if g in raw]].sum(axis=1)
    definitions = {**DEFS['programs'], **DEFS['endpoints'], **DEFS['controls']}
    for name, members in definitions.items():
        present = [g for g in members if g in norm]
        assert len(present) >= .8 * len(members), name
        frame[name] = norm[present].mean(axis=1)
    individual = ['SPP1', 'CXCL9', 'FOLR2', 'LYVE1', 'SELENOP', 'IL1B', 'S100A8', 'S100A9']
    for gene in individual:
        frame[gene] = norm[gene]
    markers = {**IDENTITY['gates'], 'monocyte': CFG['monocyte_markers']}
    for name, members in markers.items():
        assert set(members) <= set(raw)
        frame['identity_' + name] = (raw[members] > 0).sum(axis=1) >= 2
        frame['identity_' + name + '_score'] = norm[members].mean(axis=1)
    nonmyeloid = frame[['identity_' + x for x in ['T', 'B', 'epithelial', 'fibroblast', 'endothelial', 'mast']]].any(axis=1)
    frame['strict_macrophage'] = frame.identity_myeloid & frame.identity_macrophage & ~nonmyeloid & ~frame.identity_granulocyte & ~frame.identity_dendritic
    assert frame.background_umi.gt(0).all()
    return frame


def main():
    inputs = [OLD / name for name in ['atlas_macrophage_counts.npz', 'atlas_macrophage_cells.tsv.gz',
                                      'atlas_macrophage_features.tsv', 'atlas_myeloid_metadata.tsv.gz']]
    inputs += [ROOT / 'results/refined/rna/cell_values.tsv.gz',
               ROOT / 'results/matching_spatial/rna_analysis_cells.tsv.gz',
               ROOT / 'results/context/rna_endpoint_definitions.tsv',
               ROOT / 'results/source_tables/crc_atlas_external_paired_patient_deltas.csv.gz']
    write_json('provenance/rna_source_manifest.json', [dict(path=str(p), bytes=p.stat().st_size, sha256=sha(p)) for p in inputs])
    features = pd.read_csv(OLD / 'atlas_macrophage_features.tsv', sep='\t')
    mapping = features.sort_values(['atlas_n_cells', 'gene_index'], ascending=[False, True]).drop_duplicates('gene_symbol').set_index('gene_symbol')
    marker_genes = set(sum(IDENTITY['gates'].values(), [])) | set(CFG['monocyte_markers'])
    wanted = sorted((set(DEFS['depth_exclusion_genes']) | marker_genes) & set(mapping.index))
    original = pd.read_csv(inputs[4], sep='\t', float_precision='round_trip')
    meta = pd.read_csv(OLD / 'atlas_macrophage_cells.tsv.gz', sep='\t', low_memory=False)
    ids = pd.Index(meta.atlas_row).get_indexer(original.atlas_row)
    assert (ids >= 0).all() and original.atlas_row.is_unique
    counts = sparse.load_npz(OLD / 'atlas_macrophage_counts.npz')[ids]
    total = np.asarray(counts.sum(axis=1)).ravel().astype(float)
    assert np.array_equal(total, original.total_umi)
    frame = scores(meta.iloc[ids], counts[:, mapping.loc[wanted, 'gene_index'].to_numpy()].toarray(), wanted, total)
    errors = {name: float(np.max(np.abs(frame[name] - original[name]))) for name in original.select_dtypes(include='number').columns if name != 'atlas_row'}
    assert max(errors.values()) < 1e-10, errors
    assert len(frame) == 26110 and len(frame[['study_id', 'donor_id']].drop_duplicates()) == 51 and frame.study_id.nunique() == 9
    old_base = pd.read_csv(inputs[5], sep='\t').set_index('atlas_row').loc[frame.atlas_row]
    frame['background_original'] = old_base.background.to_numpy()
    for name in ['interferon_response', 'lysosomal']:
        frame[name] = old_base[name].to_numpy()
    canonical = mapping.sort_values('gene_index')
    matrix_path = RUN / 'results/rna/main_canonical_counts.npz'
    matrix_path.parent.mkdir(parents=True, exist_ok=True)
    sparse.save_npz(matrix_path, counts[:, canonical.gene_index.to_numpy()])
    save(canonical.reset_index(), 'results/rna/canonical_features.csv')
    with h5py.File(ATLAS, 'r') as f:
        for field in ['SOLO_doublet_status', 'cell_type_original_study', 'cell_type_middle_original_study',
                      'cell_type_predicted_scANVI', 'pct_counts_mito', 'age', 'sex', 'tumor_stage']:
            frame[field] = h5_field(f, 'obs/' + field, frame.atlas_row.to_numpy())
    save(frame, 'results/rna/main_cells.csv.gz')
    write_json('results/reproduction/rna_count_score_validation.json', {'n_tumor_cells':len(frame), 'n_patients':51,
               'n_studies':9, 'max_abs_score_differences':errors, 'definition_source':'formal manuscript section 2.2 and frozen codebook',
               'raw_atlas_path':str(ATLAS), 'raw_atlas_bytes':ATLAS.stat().st_size})
    print('Main 51-patient scores reconstructed from counts; maximum error', max(errors.values()), flush=True)

    paired = pd.read_csv(inputs[7], usecols=['specification', 'study', 'donor'])
    paired = paired.loc[paired.specification.eq('external_naive_all_myeloid_min20'), ['study', 'donor']].drop_duplicates()
    assert len(paired) == 77 and paired.study.nunique() == 10
    paired_keys = set(map(tuple, paired.to_numpy()))
    obs = pd.read_csv(OLD / 'atlas_myeloid_metadata.tsv.gz', sep='\t', low_memory=False)
    candidate = obs[(obs.cell_type_middle_crc_atlas == 'Macrophage') & (obs.sample_type == 'tumor') &
                    (obs.treatment_status_before_resection == 'naive') & (obs.matrix_type == 'raw counts') &
                    ~obs.study_id.isin(CFG['excluded_studies'])].sort_values('atlas_row').reset_index(drop=True)
    selected = candidate.atlas_row.to_numpy(); start_time = time.monotonic()
    target_indices = mapping.loc[wanted, 'gene_index'].to_numpy()
    extracted = np.zeros((len(selected), len(wanted)), dtype=np.int64)
    libraries = np.zeros(len(selected), dtype=np.int64)
    detected = np.zeros(len(selected), dtype=np.int32)
    with h5py.File(ATLAS, 'r') as f:
        matrix = f['raw/X']; ptr = matrix['indptr'][:].astype(np.int64); n_genes = int(matrix.attrs['shape'][1])
        lo = 0
        while lo < len(selected):
            hi = lo + 1
            while hi < len(selected) and selected[hi]-selected[hi-1] <= 6 and selected[hi]-selected[lo] < 1000:
                hi += 1
            a, b = int(selected[lo]), int(selected[hi-1])
            begin, end = int(ptr[a]), int(ptr[b+1])
            raw = sparse.csr_matrix((matrix['data'][begin:end], matrix['indices'][begin:end], ptr[a:b+2]-begin), shape=(b-a+1,n_genes))
            block = raw[selected[lo:hi]-a]
            assert np.isfinite(block.data).all() and (block.data >= 0).all() and np.equal(block.data,np.rint(block.data)).all()
            libraries[lo:hi] = np.asarray(block.sum(axis=1)).ravel().astype(np.int64)
            detected[lo:hi] = block.getnnz(axis=1)
            extracted[lo:hi] = block[:, target_indices].toarray().astype(np.int64)
            if lo // 5000 != hi // 5000:
                print('Tumour-only raw cells read', hi, '/', len(selected), 'seconds', round(time.monotonic()-start_time,1), flush=True)
            lo = hi
        for field in ['SOLO_doublet_status', 'cell_type_original_study', 'pct_counts_mito', 'age', 'sex', 'tumor_stage']:
            candidate[field] = h5_field(f, 'obs/' + field, selected)
    candidate['detected_features'] = detected
    tumor = scores(candidate, extracted, wanted, libraries)
    tumor['within_original_77_pairs'] = [tuple(x) in paired_keys for x in tumor[['study_id','donor_id']].to_numpy()]
    tumor['in_original_51_cells'] = tumor.atlas_row.isin(frame.atlas_row)
    tumor['depth_eligible'] = tumor.total_umi >= CFG['minimum_umi']
    save(tumor, 'results/rna/tumor_only_candidate_cells.csv.gz')
    match = tumor.set_index('atlas_row').loc[frame.atlas_row]
    columns = list(DEFS['programs']) + list(DEFS['endpoints']) + list(DEFS['controls']) + ['background_umi']
    assert np.allclose(match[columns].to_numpy(), frame[columns].to_numpy(), rtol=0, atol=1e-10)
    coverage = tumor.groupby(['study_id','donor_id']).agg(n_cells=('atlas_row','size'), n_depth_eligible=('depth_eligible','sum'),
        original_77=('within_original_77_pairs','first'), original_51=('in_original_51_cells','any'), median_umi=('total_umi','median'),
        median_detected=('detected_features','median'), n_strict=('strict_macrophage','sum')).reset_index()
    coverage['tumor_only_eligible'] = coverage.n_depth_eligible >= CFG['minimum_cells']
    save(coverage, 'results/rna/tumor_only_patient_coverage.csv')
    write_json('results/rna/data_preparation.json', {'candidate_tumor_cells':len(tumor), 'candidate_patients':len(coverage),
        'eligible_tumor_only_patients':int(coverage.tumor_only_eligible.sum()), 'main_cells_reconstructed_twice':True,
        'elapsed_tumor_extraction_seconds':time.monotonic()-start_time})
    print('Data preparation complete:', len(coverage), 'candidate patients;', int(coverage.tumor_only_eligible.sum()), 'tumour-only eligible', flush=True)


if __name__ == '__main__':
    main()
