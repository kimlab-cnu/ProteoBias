## Reading Transition Results header
import pandas as pd
f = "{{artifact:cb018805-cc9e-46e2-b643-8e5e2d2b9ecb}}"
df = pd.read_excel(f, sheet_name='Transition Results', header=None)
print("shape:", df.shape)
print(df.iloc[:8, :15].to_string())

## Inspecting Transition columns and proteins
import pandas as pd
f = "{{artifact:cb018805-cc9e-46e2-b643-8e5e2d2b9ecb}}"
df = pd.read_excel(f, sheet_name='Transition Results', header=0)
print("columns:", list(df.columns))
print("\nlast 4 cols sample:")
print(df.iloc[:3, 15:].to_string())
print("\nn peptides:", df['Peptide'].nunique())
print("n proteins:", df['Protein'].nunique())
print("n replicates:", df['Replicate'].nunique())
print("\nProteins:")
print(df['Protein'].unique())

## Mapping replicate groups and PAR quality
import pandas as pd, numpy as np
f = "{{artifact:cb018805-cc9e-46e2-b643-8e5e2d2b9ecb}}"
df = pd.read_excel(f, sheet_name='Transition Results', header=0)

# replicate prefixes
df['group'] = df['Replicate'].str.split('_').str[0]
print("Groups & counts (rows):")
print(df['group'].value_counts())
print("\nReplicates per group:")
print(df.groupby('group')['Replicate'].nunique())

# PAR checks
print("\nPAR dtype:", df['PAR'].dtype)
print("PAR describe:")
print(df['PAR'].describe())
print("\nPAR nulls:", df['PAR'].isna().sum(), "of", len(df))
# how many rows per peptide x replicate (should be 1 transition each?)
print("\nrows per peptide:", df.groupby('Peptide').size().describe())
print("\nunique fragment ions per peptide (max):", df.groupby('Peptide')['Fragment Ion'].nunique().max())

## Examining transition aggregation structure
import pandas as pd, numpy as np
f = "{{artifact:cb018805-cc9e-46e2-b643-8e5e2d2b9ecb}}"
df = pd.read_excel(f, sheet_name='Transition Results', header=0)
df['group'] = df['Replicate'].str.split('_').str[0]

# transitions per peptide x replicate
tp = df.groupby(['Peptide','Replicate']).size()
print("transitions per peptide-replicate:", tp.unique())

# example: one peptide, one replicate
ex = df[(df['Peptide']=='SDVVYTDWK') & (df['Replicate']=='WM_001')][['Fragment Ion','light Area','heavy Area','PAR']]
print("\nExample SDVVYTDWK / WM_001:")
print(ex.to_string())

# peptides per protein
ppp = df.groupby('Protein')['Peptide'].nunique()
print("\npeptides per protein:", ppp.value_counts().to_dict())
print("proteins with 2 peptides:", (ppp==2).sum())

# How is PAR computed - check vs light/heavy area
df['par_check'] = df['light Area']/df['heavy Area']
print("\nPAR vs light/heavy area corr:", np.corrcoef(df['PAR'].fillna(0), df['par_check'].replace([np.inf,-np.inf],0).fillna(0))[0,1])

## Aggregating transitions to peptide PAR
import pandas as pd, numpy as np
df = pd.read_excel(TRANS_F, sheet_name='Transition Results', header=0)
df['group'] = df['Replicate'].str.split('_').str[0]

# ---- Peptide-level PAR via transition-sum ratio (sum light / sum heavy across 3 transitions) ----
g = df.groupby(['Protein','Peptide','Replicate'])
pep = g.agg(light_sum=('light Area','sum'), heavy_sum=('heavy Area','sum'),
            par_mean=('PAR','mean'), par_n=('PAR','size')).reset_index()
pep['PAR_pep'] = pep['light_sum'] / pep['heavy_sum']

# transition-level CV of PAR per peptide-replicate (QC)
def cv(x):
    x = x.dropna()
    return np.nan if x.mean()==0 or len(x)<2 else x.std(ddof=1)/x.mean()*100
tcv = df.groupby(['Peptide','Replicate'])['PAR'].apply(cv)
print("Transition CV of PAR — median %:", np.nanmedian(tcv), "| <20% frac:", np.mean(tcv<20))

# clean gene names
def gene(p):
    # sp|ACC|NAME_HUMAN
    return p.split('|')[2].replace('_HUMAN','')
def acc(p):
    return p.split('|')[1]
pep['Gene'] = pep['Protein'].map(gene)
pep['Acc'] = pep['Protein'].map(acc)

# ---- Peptide PAR matrix (60 x 93) ----
mat = pep.pivot(index='Replicate', columns='Peptide', values='PAR_pep')
mat = mat.reindex(meta.set_index('Replicate').index)  # order by meta
print("\nPeptide matrix:", mat.shape)
print("Zeros:", (mat==0).sum().sum(), "| NaN:", mat.isna().sum().sum())
# detection rate per peptide
det = (mat>0).mean()
print("Peptides detected in >90% donors:", (det>0.9).sum(), "of", mat.shape[1])
print("Peptides detected in <50% donors:", (det<0.5).sum())

## Building protein matrix and QC summary
import pandas as pd, numpy as np
# ---- Protein-level matrix: median of peptide PARs per protein ----
pep2 = pep.copy()
pep2['Gene'] = pep2['Protein'].map(gene)
prot_long = pep2.groupby(['Gene','Replicate'])['PAR_pep'].median().reset_index()
pmat = prot_long.pivot(index='Replicate', columns='Gene', values='PAR_pep').reindex(meta.set_index('Replicate').index)
print("Protein matrix:", pmat.shape)

# save matrices with metadata
mat_out = meta.set_index('Replicate').join(mat)
pmat_out = meta.set_index('Replicate').join(pmat)
mat.to_csv('out/par_peptide_matrix.csv')
pmat.to_csv('out/par_protein_matrix.csv')
meta.to_csv('out/donor_metadata.csv', index=False)

# ---- QC summary per peptide ----
qc = pep2.groupby(['Gene','Acc','Peptide']).agg(
        par_median=('PAR_pep','median'), par_min=('PAR_pep','min'), par_max=('PAR_pep','max')).reset_index()
tcv_med = df.groupby('Peptide')['PAR'].apply(lambda s: np.nanmedian(
    df[df['Peptide']==s.name].groupby('Replicate')['PAR'].apply(cv))) if False else None
# per-peptide median transition CV
pep_tcv = tcv.groupby('Peptide').median().rename('transition_CV_pct')
qc = qc.merge(pep_tcv, left_on='Peptide', right_index=True, how='left')
# biological CV across donors (log scale)
biocv = (np.log2(mat.replace(0,np.nan))).std().rename('log2_SD_across_donors')
qc = qc.merge(biocv, left_on='Peptide', right_index=True, how='left')
qc['dynamic_range_log10'] = np.log10(qc['par_max']/qc['par_min'].replace(0,np.nan))
qc.to_csv('out/qc_summary.csv', index=False)
print("QC rows:", qc.shape)
print(qc[['Gene','Peptide','par_median','transition_CV_pct']].head(8).to_string())
print("\nProteins:", pmat.shape[1], "| Peptides:", mat.shape[1])
print("PAR dynamic range (median): 10^", round(np.log10(pmat.median().max()/pmat.median().min()),1))

## Listing all proteins annotation
import pandas as pd
prot_list = pd.DataFrame({'Protein': sorted(df['Protein'].unique())})
prot_list['Acc'] = prot_list['Protein'].map(acc)
prot_list['Gene'] = prot_list['Protein'].map(gene)
print(prot_list[['Gene','Acc']].to_string())

## Running two-way ANOVA per protein
import pandas as pd, numpy as np
import statsmodels.api as sm
from statsmodels.formula.api import ols
from statsmodels.stats.multitest import multipletests
from statsmodels.stats.multicomp import pairwise_tukeyhsd

# log2 protein matrix (add small pseudocount relative to min positive)
pmat = pd.read_csv('out/par_protein_matrix.csv', index_col=0)
meta = pd.read_csv('out/donor_metadata.csv').set_index('Replicate')
adf = pd.read_csv('out/target_annotation.csv')

minpos = pmat[pmat>0].min().min()
L = np.log2(pmat + minpos/2)
L = L.join(meta[['Race','Sex']])

genes = [c for c in pmat.columns]
rows = []
posthoc_rows = []
for g in genes:
    d = L[[g,'Race','Sex']].rename(columns={g:'y'}).dropna()
    m = ols('y ~ C(Race) + C(Sex) + C(Race):C(Sex)', data=d).fit()
    aov = sm.stats.anova_lm(m, typ=2)
    ss = aov['sum_sq']
    ss_resid = ss['Residual']
    def peta(term): return ss[term]/(ss[term]+ss_resid)
    rec = {'Gene':g,
           'p_Race':aov.loc['C(Race)','PR(>F)'],
           'p_Sex':aov.loc['C(Sex)','PR(>F)'],
           'p_Interaction':aov.loc['C(Race):C(Sex)','PR(>F)'],
           'eta2_Race':peta('C(Race)'),
           'eta2_Sex':peta('C(Sex)'),
           'eta2_Interaction':peta('C(Race):C(Sex)')}
    # sex fold change (M/F) in linear space
    male = pmat.loc[meta['Sex'].eq('Male').reindex(pmat.index).fillna(False).values, g]
    fem  = pmat.loc[meta['Sex'].eq('Female').reindex(pmat.index).fillna(False).values, g]
    rec['log2FC_M_vs_F'] = np.log2(male.median()/fem.median()) if fem.median()>0 else np.nan
    rows.append(rec)

res = pd.DataFrame(rows)
# FDR per effect
for eff in ['Race','Sex','Interaction']:
    res[f'q_{eff}'] = multipletests(res[f'p_{eff}'], method='fdr_bh')[1]
res = res.merge(adf[['Gene','Protein_name','Clinical_status','Broad_category']], on='Gene', how='left')
res.to_csv('out/anova_results.csv', index=False)

print("Significant at FDR q<0.05:")
for eff in ['Race','Sex','Interaction']:
    print(f"  {eff}: {(res[f'q_{eff}']<0.05).sum()} / {len(res)}  (FDA: {((res[f'q_{eff}']<0.05)&(res.Clinical_status=='FDA')).sum()}, LDT: {((res[f'q_{eff}']<0.05)&(res.Clinical_status=='LDT')).sum()})")

## Examining nominal p-value distributions
import numpy as np
print("Nominal p<0.05 counts (protein level):")
for eff in ['Race','Sex','Interaction']:
    print(f"  {eff}: {(res[f'p_{eff}']<0.05).sum()}  | min q = {res[f'q_{eff}'].min():.4f}")

print("\nTop Sex hits:")
print(res.nsmallest(6,'p_Sex')[['Gene','Protein_name','p_Sex','q_Sex','eta2_Sex','log2FC_M_vs_F','Clinical_status']].to_string())
print("\nTop Race hits:")
print(res.nsmallest(8,'p_Race')[['Gene','Protein_name','p_Race','q_Race','eta2_Race','Clinical_status']].to_string())

## Running peptide-level ANOVA
import pandas as pd, numpy as np
import statsmodels.api as sm
from statsmodels.formula.api import ols
from statsmodels.stats.multitest import multipletests
from statsmodels.stats.multicomp import pairwise_tukeyhsd

# Peptide-level (primary measurement)
mat = pd.read_csv('out/par_peptide_matrix.csv', index_col=0)
meta = pd.read_csv('out/donor_metadata.csv').set_index('Replicate')
# map peptide->gene
pep2gene = pep2.drop_duplicates('Peptide').set_index('Peptide')['Gene'].to_dict()
minpos = mat[mat>0].min().min()
Lp = np.log2(mat + minpos/2).join(meta[['Race','Sex']])

rows=[]
for p in mat.columns:
    d = Lp[[p,'Race','Sex']].rename(columns={p:'y'}).dropna()
    m = ols('y ~ C(Race) + C(Sex) + C(Race):C(Sex)', data=d).fit()
    aov = sm.stats.anova_lm(m, typ=2); ss=aov['sum_sq']; ssr=ss['Residual']
    rows.append({'Peptide':p,'Gene':pep2gene.get(p),
        'p_Race':aov.loc['C(Race)','PR(>F)'],'p_Sex':aov.loc['C(Sex)','PR(>F)'],
        'p_Interaction':aov.loc['C(Race):C(Sex)','PR(>F)'],
        'eta2_Race':ss['C(Race)']/(ss['C(Race)']+ssr),
        'eta2_Sex':ss['C(Sex)']/(ss['C(Sex)']+ssr),
        'eta2_Interaction':ss['C(Race):C(Sex)']/(ss['C(Race):C(Sex)']+ssr)})
resp = pd.DataFrame(rows)
for eff in ['Race','Sex','Interaction']:
    resp[f'q_{eff}']=multipletests(resp[f'p_{eff}'],method='fdr_bh')[1]
resp.to_csv('out/anova_results_peptide.csv', index=False)
print("Peptide-level significant q<0.05:")
for eff in ['Race','Sex','Interaction']:
    print(f"  {eff}: {(resp[f'q_{eff}']<0.05).sum()} / {len(resp)}")
print("\nSex q<0.05 peptides:")
print(resp[resp.q_Sex<0.05].sort_values('q_Sex')[['Peptide','Gene','q_Sex','eta2_Sex']].to_string())
print("\nRace q<0.10 peptides:")
print(resp[resp.q_Race<0.10].sort_values('q_Race')[['Peptide','Gene','q_Race','eta2_Race']].to_string())

## Computing Turkey post-hoc race contrasts
import pandas as pd, numpy as np
from statsmodels.stats.multicomp import pairwise_tukeyhsd
from scipy import stats

# Tukey HSD pairwise race contrasts per protein (on log2)
ph=[]
for g in pmat.columns:
    d=L[[g,'Race']].rename(columns={g:'y'}).dropna()
    t=pairwise_tukeyhsd(d['y'], d['Race'])
    td=pd.DataFrame(t.summary().data[1:], columns=t.summary().data[0])
    for _,r in td.iterrows():
        ph.append({'Gene':g,'group1':r['group1'],'group2':r['group2'],
                   'log2diff':float(r['meandiff']),'p_adj':float(r['p-adj']),
                   'reject':bool(r['reject'])})
posthoc=pd.DataFrame(ph)
posthoc=posthoc.merge(adf[['Gene','Protein_name','Clinical_status']],on='Gene',how='left')
posthoc.to_csv('out/posthoc_race.csv',index=False)
print("Race pairwise (Tukey) nominal reject counts by contrast:")
print(posthoc[posthoc.reject].groupby(['group1','group2']).size())
print("\nTop race pairwise differences (by |log2diff|, p_adj<0.05):")
sig=posthoc[posthoc.p_adj<0.05].reindex(posthoc[posthoc.p_adj<0.05]['log2diff'].abs().sort_values(ascending=False).index)
print(sig[['Gene','Protein_name','group1','group2','log2diff','p_adj','Clinical_status']].head(15).to_string())

# Group means table (linear PAR) per protein x group
grp = meta['Race']+'|'+meta['Sex']
gmeans = pmat.groupby([meta['Race'],meta['Sex']]).median().T
gmeans.to_csv('out/protein_group_medians.csv')
print("\nGroup-median matrix:", gmeans.shape)

## Running PCA and PERMANOVA
import pandas as pd, numpy as np
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA
from scipy.spatial.distance import pdist, squareform

pmat = pd.read_csv('out/par_protein_matrix.csv', index_col=0)
meta = pd.read_csv('out/donor_metadata.csv').set_index('Replicate')
minpos = pmat[pmat>0].min().min()
Z = StandardScaler().fit_transform(np.log2(pmat+minpos/2))
Zdf = pd.DataFrame(Z, index=pmat.index, columns=pmat.columns)

pca = PCA(n_components=10).fit(Z)
scores = pd.DataFrame(pca.transform(Z)[:, :10], index=pmat.index,
                      columns=[f'PC{i+1}' for i in range(10)]).join(meta[['Race','Sex','Age']])
scores.to_csv('out/pca_scores.csv')
loadings = pd.DataFrame(pca.components_[:5].T, index=pmat.columns,
                        columns=[f'PC{i+1}' for i in range(5)])
loadings.to_csv('out/pca_loadings.csv')
print("Variance explained (PC1-5):", np.round(pca.explained_variance_ratio_[:5]*100,1))

# PERMANOVA (Euclidean on standardized) for Race and Sex
def permanova(D, labels, nperm=9999, seed=1):
    labels=np.asarray(labels); n=len(labels); D=np.asarray(D)
    grand=D[np.triu_indices(n,1)]; SST=(grand**2).sum()/n
    def SSW(lab):
        s=0
        for g in np.unique(lab):
            idx=np.where(lab==g)[0]; ng=len(idx)
            sub=D[np.ix_(idx,idx)][np.triu_indices(ng,1)]
            s+=(sub**2).sum()/ng
        return s
    ng=len(np.unique(labels))
    def F(lab):
        ssw=SSW(lab); ssa=SST-ssw
        return (ssa/(ng-1))/(ssw/(n-ng))
    F0=F(labels); rng=np.random.default_rng(seed)
    cnt=sum(F(rng.permutation(labels))>=F0 for _ in range(nperm))
    return F0,(cnt+1)/(nperm+1)

D=squareform(pdist(Z,'euclidean'))
Fr,pr=permanova(D,meta['Race'].values)
Fs,ps=permanova(D,meta['Sex'].values)
print(f"\nPERMANOVA Race: F={Fr:.2f}, p={pr:.4f}")
print(f"PERMANOVA Sex:  F={Fs:.2f}, p={ps:.4f}")
import json
json.dump({'permanova_race':{'F':Fr,'p':pr},'permanova_sex':{'F':Fs,'p':ps},
           'var_explained':list(np.round(pca.explained_variance_ratio_[:10]*100,2))},
          open('out/multivariate_stats.json','w'), indent=2)

## Computing Variance decomposition
import pandas as pd, numpy as np, json
from scipy.cluster.hierarchy import linkage, dendrogram
from scipy.spatial.distance import pdist
from sklearn.preprocessing import StandardScaler

scores = pd.read_csv('out/pca_scores.csv', index_col=0)
mv = json.load(open('out/multivariate_stats.json'))
ve = mv['var_explained']
res = pd.read_csv('out/anova_results.csv')

# variance decomposition: mean partial eta2 across proteins per effect
var_decomp = {'Sex':res['eta2_Sex'].mean(),'Race':res['eta2_Race'].mean(),
              'Race×Sex':res['eta2_Interaction'].mean()}
# also count of proteins where each effect is the dominant one
dom = res[['eta2_Race','eta2_Sex','eta2_Interaction']].idxmax(axis=1).value_counts()
print("Mean partial eta2:", {k:round(v,3) for k,v in var_decomp.items()})
print("Dominant effect counts:", dom.to_dict())
print("PERMANOVA:", mv)

## Rendering Figure
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
import numpy as np, pandas as pd

def conf_ellipse(ax, x, y, color, n_std=1.5, **kw):
    if len(x)<3: return
    cov=np.cov(x,y); mean=(np.mean(x),np.mean(y))
    vals,vecs=np.linalg.eigh(cov); order=vals.argsort()[::-1]; vals,vecs=vals[order],vecs[:,order]
    ang=np.degrees(np.arctan2(*vecs[:,0][::-1]))
    w,h=2*n_std*np.sqrt(vals)
    ax.add_patch(Ellipse(mean,w,h,angle=ang,facecolor=color,alpha=0.10,edgecolor=color,lw=1.2,**kw))

fig=plt.figure(figsize=(11,8.5))
gs=fig.add_gridspec(2,2,height_ratios=[1,1],width_ratios=[1,1],hspace=0.30,wspace=0.28,
                    left=0.08,right=0.95,top=0.9,bottom=0.08)

# A: PCA by race
axA=fig.add_subplot(gs[0,0])
for race in GROUP_ORDER:
    s=scores[scores.Race==race]
    axA.scatter(s.PC1,s.PC2,color=RACE_COLORS[race],s=42,alpha=0.9,edgecolor='white',lw=0.6,label=race,zorder=3)
    conf_ellipse(axA,s.PC1.values,s.PC2.values,RACE_COLORS[race])
axA.set_xlabel(f'PC1 ({ve[0]:.1f}%)'); axA.set_ylabel(f'PC2 ({ve[1]:.1f}%)')
axA.set_title('PCA by race — no global separation\n(PERMANOVA p=0.14)',fontsize=8.8)
axA.legend(fontsize=7,frameon=False,loc='best'); axA.margins(0.08)
panel_letter(axA,'a')

# B: PCA by sex
axB=fig.add_subplot(gs[0,1])
for sex in ['Male','Female']:
    s=scores[scores.Sex==sex]
    axB.scatter(s.PC1,s.PC2,color=SEX_COLORS[sex],s=42,alpha=0.9,edgecolor='white',lw=0.6,label=sex,zorder=3)
    conf_ellipse(axB,s.PC1.values,s.PC2.values,SEX_COLORS[sex])
axB.set_xlabel(f'PC1 ({ve[0]:.1f}%)'); axB.set_ylabel(f'PC2 ({ve[1]:.1f}%)')
axB.set_title('PCA by sex — significant separation\n(PERMANOVA p=0.02)',fontsize=8.8)
axB.legend(fontsize=7,frameon=False,loc='best'); axB.margins(0.08)
panel_letter(axB,'b')

# C: clustered heatmap of top-variance proteins
from scipy.cluster.hierarchy import linkage, leaves_list
from sklearn.preprocessing import StandardScaler
pmat=pd.read_csv('out/par_protein_matrix.csv',index_col=0)
meta=pd.read_csv('out/donor_metadata.csv').set_index('Replicate')
minpos=pmat[pmat>0].min().min()
Llog=np.log2(pmat+minpos/2)
Z=pd.DataFrame(StandardScaler().fit_transform(Llog),index=pmat.index,columns=pmat.columns)
topv=Llog.var().sort_values(ascending=False).head(30).index
Zt=Z[topv]
# cluster
row_link=linkage(Zt.values,method='ward'); col_link=linkage(Zt.T.values,method='ward')
ro=leaves_list(row_link); co=leaves_list(col_link)
Zc=Zt.iloc[ro,co]
axC=fig.add_subplot(gs[1,:])
im=axC.imshow(Zc.T,aspect='auto',cmap='RdBu_r',vmin=-2.5,vmax=2.5)
axC.set_yticks(range(len(Zc.columns))); axC.set_yticklabels(Zc.columns,fontsize=5.8)
axC.set_xticks([]); axC.set_xlabel('Donors (hierarchically clustered)')
# race/sex strip
sample_order=Zc.index
strip_r=[RACE_COLORS[meta.loc[s,'Race']] for s in sample_order]
strip_s=[SEX_COLORS[meta.loc[s,'Sex']] for s in sample_order]
for xi,(cr,cs) in enumerate(zip(strip_r,strip_s)):
    axC.add_patch(plt.Rectangle((xi-0.5,-2.2),1,0.9,color=cr,clip_on=False))
    axC.add_patch(plt.Rectangle((xi-0.5,-1.2),1,0.9,color=cs,clip_on=False))
axC.text(-0.6,-1.75,'Race',ha='right',va='center',fontsize=6.5)
axC.text(-0.6,-0.75,'Sex',ha='right',va='center',fontsize=6.5)
axC.set_ylim(len(Zc.columns)-0.5,-2.5)
axC.set_title('Top-30 most variable proteins — clustering driven by abundance, not by race/sex block',fontsize=8.8,pad=6)
cb=fig.colorbar(im,ax=axC,fraction=0.015,pad=0.01); cb.set_label('z-score (log2 PAR)',fontsize=7)
# legends
from matplotlib.patches import Patch
leg1=[Patch(color=RACE_COLORS[r],label=r) for r in GROUP_ORDER]
leg2=[Patch(color=SEX_COLORS[s],label=s) for s in ['Male','Female']]
axC.legend(handles=leg1+leg2,fontsize=6,frameon=False,ncol=5,loc='lower center',bbox_to_anchor=(0.5,-0.22))
panel_letter(axC,'c')

fig.suptitle('Figure 2.  Global proteomic structure: sex is a systematic axis of variation; race is protein-specific',
             fontsize=11,weight='bold',y=0.965)
fig.savefig('out/Figure2.png',dpi=300,bbox_inches='tight')
fig.savefig('out/Figure2.pdf',bbox_inches='tight')
print("saved Figure2; top proteins:", list(topv[:8]))

## Computing reference-interval misclassification
import pandas as pd, numpy as np
pmat=pd.read_csv('out/par_protein_matrix.csv',index_col=0)
meta=pd.read_csv('out/donor_metadata.csv').set_index('Replicate')
res=pd.read_csv('out/anova_results.csv')
adf=pd.read_csv('out/target_annotation.csv')

# Reference interval simulation:
# Pooled RI = central 95% (2.5-97.5 percentile) computed on ALL 60 donors.
# Then measure fraction of each subgroup falling OUTSIDE pooled RI. Under a
# correctly-calibrated group-specific RI, expected outside = 5%. Excess = disparity.
def outside_frac(vals, lo, hi):
    return np.mean((vals<lo)|(vals>hi))

# Focus on FDA targets with any nominal race or sex signal (p<0.1)
focus = res[((res.p_Race<0.1)|(res.p_Sex<0.1)) & (res.Clinical_status=='FDA')]['Gene'].tolist()
# ensure key ones present
for g in ['SHBG','HBA','TTHY','ALBU','RET4','B2MG','CRP']:
    if g in pmat.columns and g not in focus: focus.append(g)
focus=list(dict.fromkeys(focus))
print("Focus FDA targets:", focus)

rows=[]
groups=[(r,s) for r in GROUP_ORDER for s in ['Male','Female']]
for g in focus:
    allv=pmat[g].values
    lo,hi=np.percentile(allv,[2.5,97.5])
    for race,sex in groups:
        idx=meta[(meta.Race==race)&(meta.Sex==sex)].index
        vals=pmat.loc[idx,g].values
        rows.append({'Gene':g,'Race':race,'Sex':sex,'Group':f"{race[0]}{sex[0]}",
                     'pct_outside_pooled':outside_frac(vals,lo,hi)*100,
                     'median':np.median(vals)})
misc=pd.DataFrame(rows)
misc.to_csv('out/reference_interval_misclass.csv',index=False)
piv=misc.pivot(index='Gene',columns='Group',values='pct_outside_pooled')
# order groups
gorder=['WM','WF','HM','HF','BM','BF']
piv=piv[gorder]
print("\n% outside pooled 95% RI (rows=protein, cols=group):")
print(piv.round(0).to_string())
print("\nMax subgroup misclassification per protein:")
print(piv.max(axis=1).sort_values(ascending=False).round(0).to_string())

## Inspecting QC summary
import matplotlib.pyplot as plt
import numpy as np, pandas as pd

qc=pd.read_csv('out/qc_summary.csv')
print("qc cols:", list(qc.columns))
print(qc.head(3).to_string())

## Rendering supplementary QC figure
import matplotlib.pyplot as plt
import numpy as np, pandas as pd

# ---- Supplementary Figure S1: QC ----
fig,axes=plt.subplots(2,2,figsize=(10,7.5)); axes=axes.ravel()
qc=pd.read_csv('out/qc_summary.csv')
# a: transition CV distribution
axes[0].hist(qc.transition_CV_pct,bins=30,color='#4C72B0',edgecolor='white')
axes[0].axvline(20,ls='--',color='#c0392b'); axes[0].axvline(qc.transition_CV_pct.median(),ls='-',color='#333')
axes[0].set_xlabel('Transition CV (%)'); axes[0].set_ylabel('Peptides'); 
axes[0].set_title(f'Technical reproducibility\n(median {qc.transition_CV_pct.median():.0f}%)',fontsize=9)
panel_letter(axes[0],'a')
# b: dynamic range
axes[1].hist(np.log10(qc.par_median),bins=30,color='#55A868',edgecolor='white')
axes[1].set_xlabel('log₁₀ median PAR'); axes[1].set_ylabel('Peptides')
axes[1].set_title(f'Dynamic range ~{qc.dynamic_range_log10.max():.1f} log₁₀',fontsize=9)
panel_letter(axes[1],'b')
# c: biological SD vs abundance
axes[2].scatter(np.log10(qc.par_median),qc.log2_SD_across_donors,s=20,color='#DD8452',alpha=0.7,edgecolor='white',lw=0.4)
axes[2].set_xlabel('log₁₀ median PAR'); axes[2].set_ylabel('Biological SD (log2, across donors)')
axes[2].set_title('Inter-donor variability vs abundance',fontsize=9)
panel_letter(axes[2],'c')
# d: CV vs abundance
axes[3].scatter(np.log10(qc.par_median),qc.transition_CV_pct,s=20,color='#8172B3',alpha=0.7,edgecolor='white',lw=0.4)
axes[3].axhline(20,ls='--',color='#c0392b')
axes[3].set_xlabel('log₁₀ median PAR'); axes[3].set_ylabel('Transition CV (%)')
axes[3].set_title('Precision vs abundance',fontsize=9)
panel_letter(axes[3],'d')
fig.suptitle('Supplementary Figure S1.  Assay quality control (93 peptides, 87 proteins)',fontsize=11,weight='bold')
fig.tight_layout(rect=[0,0,1,0.96])
fig.savefig('out/FigureS1_QC.png',dpi=200,bbox_inches='tight'); fig.savefig('out/FigureS1_QC.pdf',bbox_inches='tight')
print("saved S1")

## Rendering full heatmap figure
import matplotlib.pyplot as plt
import numpy as np, pandas as pd
from scipy.cluster.hierarchy import linkage, leaves_list
from sklearn.preprocessing import StandardScaler
from matplotlib.patches import Patch

pmat=pd.read_csv('out/par_protein_matrix.csv',index_col=0)
meta=pd.read_csv('out/donor_metadata.csv').set_index('Replicate')
minpos=pmat[pmat>0].min().min()
Llog=np.log2(pmat+minpos/2)
Z=pd.DataFrame(StandardScaler().fit_transform(Llog),index=pmat.index,columns=pmat.columns)

row_link=linkage(Z.values,method='ward'); col_link=linkage(Z.T.values,method='ward')
ro=leaves_list(row_link); co=leaves_list(col_link)
Zc=Z.iloc[ro,co]

fig,ax=plt.subplots(figsize=(12,9))
im=ax.imshow(Zc.T,aspect='auto',cmap='RdBu_r',vmin=-2.5,vmax=2.5)
ax.set_yticks(range(len(Zc.columns))); ax.set_yticklabels(Zc.columns,fontsize=4.6)
ax.set_xticks([]); ax.set_xlabel('Donors (hierarchically clustered)')
for xi,s in enumerate(Zc.index):
    ax.add_patch(plt.Rectangle((xi-0.5,-3.0),1,1.2,color=RACE_COLORS[meta.loc[s,'Race']],clip_on=False))
    ax.add_patch(plt.Rectangle((xi-0.5,-1.6),1,1.2,color=SEX_COLORS[meta.loc[s,'Sex']],clip_on=False))
ax.text(-0.8,-2.4,'Race',ha='right',va='center',fontsize=7)
ax.text(-0.8,-1.0,'Sex',ha='right',va='center',fontsize=7)
ax.set_ylim(len(Zc.columns)-0.5,-3.2)
cb=fig.colorbar(im,ax=ax,fraction=0.02,pad=0.01); cb.set_label('z-score (log2 PAR)',fontsize=8)
leg=[Patch(color=RACE_COLORS[r],label=r) for r in GROUP_ORDER]+[Patch(color=SEX_COLORS[s],label=s) for s in ['Male','Female']]
ax.legend(handles=leg,fontsize=7,frameon=False,ncol=5,loc='lower center',bbox_to_anchor=(0.5,-0.10))
ax.set_title('Supplementary Figure S2.  Complete clustered heatmap — all 87 clinical-target proteins × 60 donors',
             fontsize=11,weight='bold',pad=12)
fig.savefig('out/FigureS2_full_heatmap.png',dpi=200,bbox_inches='tight'); fig.savefig('out/FigureS2_full_heatmap.pdf',bbox_inches='tight')
print("saved S2")

## Rendering sex-consistency figure
import matplotlib.pyplot as plt
import numpy as np, pandas as pd

pmat=pd.read_csv('out/par_protein_matrix.csv',index_col=0)
meta=pd.read_csv('out/donor_metadata.csv').set_index('Replicate')
res=pd.read_csv('out/anova_results.csv')
minpos=pmat[pmat>0].min().min()

# per-race log2FC(M/F) for each protein
fc_by_race={}
for race in GROUP_ORDER:
    m=meta[(meta.Race==race)&(meta.Sex=='Male')].index
    f=meta[(meta.Race==race)&(meta.Sex=='Female')].index
    fc_by_race[race]=np.log2((pmat.loc[m].median()+minpos/2)/(pmat.loc[f].median()+minpos/2))
fcdf=pd.DataFrame(fc_by_race)

fig,axes=plt.subplots(1,3,figsize=(12,4.2))
pairs=[('White','Hispanic'),('White','Black'),('Hispanic','Black')]
for ax,(r1,r2) in zip(axes,pairs):
    x=fcdf[r1]; y=fcdf[r2]
    ax.axhline(0,ls=':',color='#ccc'); ax.axvline(0,ls=':',color='#ccc')
    ax.scatter(x,y,s=18,color='#5E4FA2',alpha=0.6,edgecolor='white',lw=0.3)
    # highlight top sex proteins
    for g in ['SHBG','HBA','ALBU']:
        if g in fcdf.index:
            ax.scatter(fcdf.loc[g,r1],fcdf.loc[g,r2],s=45,color='#D53E4F',edgecolor='#333',lw=0.6,zorder=5)
            ax.annotate(g,(fcdf.loc[g,r1],fcdf.loc[g,r2]),fontsize=6.5,xytext=(4,3),textcoords='offset points',weight='bold')
    r=np.corrcoef(x,y)[0,1]
    lim=max(abs(x).max(),abs(y).max())*1.1
    ax.plot([-lim,lim],[-lim,lim],ls='--',color='#888',lw=0.8)
    ax.set_xlim(-lim,lim); ax.set_ylim(-lim,lim)
    ax.set_xlabel(f'log₂FC M/F — {r1}'); ax.set_ylabel(f'log₂FC M/F — {r2}')
    ax.set_title(f'{r1} vs {r2}\nr = {r:.2f}',fontsize=9)
fig.suptitle('Supplementary Figure S3.  The sex effect is consistent across races (concordant male/female fold-changes)',
             fontsize=10.5,weight='bold')
fig.tight_layout(rect=[0,0,1,0.93])
fig.savefig('out/FigureS3_sex_consistency.png',dpi=200,bbox_inches='tight'); fig.savefig('out/FigureS3_sex_consistency.pdf',bbox_inches='tight')
print("saved S3; cross-race FC correlations:",
      {f"{a}-{b}":round(np.corrcoef(fcdf[a],fcdf[b])[0,1],2) for a,b in pairs})






