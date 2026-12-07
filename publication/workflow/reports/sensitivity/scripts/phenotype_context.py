"""Report original labels and expression contexts inside frozen states, without using any of them to fit states."""
from paths import *
f=read(oldrna/'main_cells.csv.gz',low_memory=False);f['cell_id']='atlas:'+f.atlas_row.astype(str)
s=read(STATE/'results/cell_states.csv.gz',usecols=['cell_id','state'])
f=f.merge(s,on='cell_id',validate='one_to_one');assert len(f)==26110
key=['study_id','donor_id'];programs=['resident_associated','C1Q','monocyte_associated','IFNG_response','inflammatory','HLAII']
f['low_monocyte_gate']=f.strict_macrophage&~f.identity_monocyte
# Within each patient calculate percentile ranks on the original tumour-cell frame. Values are descriptive.
f[programs]=(f.groupby(key)[programs].rank(method='average')-.5).div(f.groupby(key).state.transform('size'),axis=0)
states=[]
for label in ['cell_type_original_study','cell_type_predicted_scANVI']:
    f[label]=f[label].fillna('(unreported)');g=f.groupby(key+['state',label]).size().rename('cells').reset_index()
    g['source_label']=g.pop(label);g['annotation_system']=label;states.append(g)
write(pd.concat(states,ignore_index=True),'results/atlas_state_source_labels.csv')
q=f.groupby(key+['state']).agg(n=('cell_id','size'),strict=('strict_macrophage','mean'),low_monocyte=('low_monocyte_gate','mean'),**{n:(n,'mean') for n in programs}).reset_index()
write(q,'results/atlas_state_patient_context.csv')
out=q.groupby(['study_id','state']).agg(patients=('donor_id','nunique'),cells=('n','sum'),**{n:(n,'mean') for n in ['strict','low_monocyte']+programs}).reset_index()
assert out.cells.sum()==26110;write(out,'results/atlas_state_study_context.csv')
m=read(ROOT/'results/atlas/state_markers.tsv');m=m.sort_values(['study_id','state','log_expression_difference'],ascending=[True,True,False])
write(m.groupby(['study_id','state']).head(5),'results/tissue_state_top5_markers.csv')
print(len(out),'Atlas study-local state profiles and',len(q),'patient-state cells of the summary table')
