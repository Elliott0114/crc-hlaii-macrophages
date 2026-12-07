"""Extract only fixed retained cells from local counts; no downloads or QC changes."""
from shared import *
import os, tarfile, gzip, io, re, h5py
from scipy import sparse
from scipy.io import mmread

ATLAS = Path(os.environ['CRC_ATLAS_H5AD']).expanduser().resolve()

def canonical(names):
    return names.astype(str).replace(IDENTITY['aliases'])

def external_catalog():
    catalogs = {}
    for source in ['GSE294300', 'GSE302903']:
        keep_samples = set(cells(source).sample_id)
        with tarfile.open(DEC1 / ('downloads/' + source + '_RAW.tar')) as archive:
            for member in archive.getmembers():
                gsm = member.name.split('_')[0]
                if gsm not in keep_samples:
                    continue
                if source == 'GSE294300':
                    if not member.name.endswith('_features.tsv.gz'):
                        continue
                    g = pd.read_csv(gzip.GzipFile(fileobj=archive.extractfile(member)), sep='\t', header=None, dtype=str)
                else:
                    with tarfile.open(fileobj=io.BytesIO(archive.extractfile(member).read()), mode='r:gz') as inner:
                        g = pd.read_csv(inner.extractfile('./genes.tsv'), sep='\t', header=None, dtype=str)
                catalogs[(source, gsm)] = pd.DataFrame(dict(ensembl=g.iloc[:,0].str.replace(r'\.\d+$','',regex=True),
                    gene_symbol=canonical(g.iloc[:,1])))
        assert {k[1] for k in catalogs if k[0]==source} == keep_samples
    return catalogs

def extract_external(source, frame, universe, qc):
    blocks=[]; row_ids=[]
    with tarfile.open(DEC1 / ('downloads/' + source + '_RAW.tar')) as archive:
        members = {m.name:m for m in archive.getmembers()}
        for gsm, sub in frame.groupby('sample_id', sort=True):
            if source == 'GSE294300':
                matrix_name = next(n for n in members if n.startswith(gsm+'_') and n.endswith('_matrix.mtx.gz'))
                stem = matrix_name[:-len('_matrix.mtx.gz')]
                g = pd.read_csv(gzip.GzipFile(fileobj=archive.extractfile(stem+'_features.tsv.gz')),sep='\t',header=None,dtype=str)
                barcodes = pd.read_csv(gzip.GzipFile(fileobj=archive.extractfile(stem+'_barcodes.tsv.gz')),header=None,dtype=str)[0]
                x = mmread(io.BytesIO(gzip.decompress(archive.extractfile(matrix_name).read()))).tocsr()
            else:
                member = next(m for n,m in members.items() if n.startswith(gsm+'_'))
                with tarfile.open(fileobj=io.BytesIO(archive.extractfile(member).read()), mode='r:gz') as inner:
                    g = pd.read_csv(inner.extractfile('./genes.tsv'),sep='\t',header=None,dtype=str)
                    barcodes = pd.read_csv(inner.extractfile('./barcodes.tsv'),header=None,dtype=str)[0]
                    x = mmread(io.BytesIO(inner.extractfile('./matrix.mtx').read())).tocsr()
            assert x.shape == (len(g),len(barcodes)) and barcodes.is_unique
            indices = pd.Index(barcodes).get_indexer(sub.barcode)
            assert (indices>=0).all() and len(set(indices))==len(sub)
            selected = x[:,indices].T.tocsr()
            del x
            total = np.asarray(selected.sum(axis=1)).ravel()
            assert np.array_equal(total, sub.total_umi.to_numpy())
            names = canonical(g.iloc[:,1])
            columns = pd.Index(universe).get_indexer(names)
            found = columns>=0
            projection = sparse.csr_matrix((np.ones(found.sum(),dtype=np.int64),
                (np.flatnonzero(found),columns[found])), shape=(len(names),len(universe)))
            result = (selected @ projection).tocsr()
            assert result.shape == (len(sub),len(universe))
            blocks.append(result);row_ids.extend(sub.index)
            qc.append(dict(source=source,sample_id=gsm,n_retained_cells=len(sub),n_source_features=len(g),
                n_common_features=len(universe),all_barcodes_exact=True,full_library_counts_equal=True,
                nonnegative_integer_counts=bool((result.data>=0).all() and np.equal(result.data,np.floor(result.data)).all())))
            print(source,gsm,'retained cells',len(sub),flush=True)
    order=np.argsort(row_ids)
    assert np.array_equal(np.array(row_ids)[order],np.arange(len(frame)))
    return sparse.vstack(blocks,format='csr')[order]

def main():
    p=protocol()
    f=read(OLD/'results/rna/canonical_features.csv')
    with h5py.File(ATLAS,'r') as h:
        ens=h5_field(h,'raw/var/_index')
        alias_fields={field:h5_field(h,'raw/var/'+field) for field in ['GeneSymbol','feature_name']}
    f['ensembl'] = pd.Series(ens[f.gene_index.to_numpy()]).astype(str).str.replace(r'\.\d+$','',regex=True).to_numpy()
    catalogs=external_catalog()
    catalogs[('Atlas','canonical')]=f[['ensembl','gene_symbol']]
    excluded=set(read(RUN/'inputs/excluded_symbols.csv').gene)
    pattern=p['states']['exclusions_regex']
    # Link aliases by stable source Ensembl IDs, solely for exclusion, not for frozen scores.
    alias_catalog=pd.concat(list(catalogs.values()) + [pd.DataFrame(dict(ensembl=pd.Series(ens).astype(str).str.replace(r'\.\d+$','',regex=True),gene_symbol=values)) for values in alias_fields.values()],ignore_index=True).dropna().drop_duplicates()
    linked=alias_catalog.gene_symbol.isin(excluded)|alias_catalog.gene_symbol.str.match(pattern)
    excluded_ids=set(alias_catalog.loc[linked,'ensembl'])
    excluded_alias=set(alias_catalog.loc[alias_catalog.ensembl.isin(excluded_ids),'gene_symbol'])
    excluded |= excluded_alias
    save(alias_catalog[alias_catalog.ensembl.isin(excluded_ids)].sort_values(['ensembl','gene_symbol']), 'inputs/excluded_ensembl_aliases.csv')
    common=set.intersection(*(set(c.gene_symbol) for c in catalogs.values()))
    universe=sorted(g for g in common if g not in excluded and not re.match(pattern,g))
    assert len(universe)>p['states']['hvg']
    assert not (set(universe)&excluded)
    save(pd.DataFrame(dict(gene_symbol=universe)), 'inputs/common_allowed_features.csv')
    qc=[]
    for source in SOURCES:
        frame=cells(source)
        if source=='Atlas':
            x=sparse.load_npz(OLD/'results/rna/main_canonical_counts.npz')
            assert x.shape==(len(frame),len(f))
            x=x[:,pd.Index(f.gene_symbol).get_indexer(universe)]
            qc.append(dict(source=source,sample_id='all',n_retained_cells=len(frame),n_source_features=len(f),
                n_common_features=len(universe),all_barcodes_exact=True,full_library_counts_equal='frozen full-library totals; canonical count columns may omit duplicate symbols',nonnegative_integer_counts=True))
        else:
            x=extract_external(source,frame,universe,qc)
        sparse.save_npz(RUN/'cache'/f'{source}_allowed_counts.npz',x)
        save(frame[['source','cell_id']+KEYS+['sample_id','total_umi','strict_macrophage','strict_monocyte_marker_low']],f'cache/{source}_cell_order.csv.gz')
    save(pd.DataFrame(qc),'results/feature_extraction_qc.csv')
    write_json('provenance/feature_universe.json',dict(common_before_exclusions=len(common),allowed=len(universe),
        n_frozen_and_alias_excluded=len(excluded),excluded_ids=len(excluded_ids),
        protocol_sha256=sha(RUN/'inputs/frozen_protocol.json'),features_sha256=sha(RUN/'inputs/common_allowed_features.csv'),
        atlas_metadata_path=str(ATLAS),atlas_full_file_hash_reference=str(DEC1/'provenance/atlas_full_file_verification.json'),
        source_catalogs={s+':'+gsm:len(c) for (s,gsm),c in catalogs.items()}))
    print('Common allowed features:',len(universe),flush=True)

if __name__=='__main__':
    main()
