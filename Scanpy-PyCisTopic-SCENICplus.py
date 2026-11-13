#!/usr/bin/env python
# coding: utf-8

# # Links and prep
# - https://elearning.vib.be/courses/single-cell-rnaseq-analysis/lessons/combination-of-scrnaseq-data-with-other-sc-data/topic/scrnaseq-and-scatacseq-analysis/
# 
# - https://pycistopic.readthedocs.io/en/latest/notebooks/human_cerebellum.html
# 
# - https://scenicplus.readthedocs.io/en/development/human_cerebellum_ctx_db.html
# 
# - https://scenicplus.readthedocs.io/en/development/human_cerebellum.html

# In[1]:


import scanpy as sc
import pandas as pd
import os
import anndata
import pickle
import pycisTopic
os.chdir("/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4")
os.getcwd()


# In[3]:


#os.mkdir("/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4")
os.chdir("/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4")
os.getcwd()


# # SCANPY

# ## Filter

# In[4]:


adataDMSO = sc.read_10x_mtx(
    '/staging/leuven/stg_00041/Sam/MO3-analysis/DATA/GEX/D5DMSO',
    var_names='gene_symbols'
)

adataBAFi = sc.read_10x_mtx(
    '/staging/leuven/stg_00041/Sam/MO3-analysis/DATA/GEX/D5BAFi',
    var_names='gene_symbols'
)


# In[5]:


adataDMSO.obs['Condition'] = 'D5DMSO'
adataDMSO.obs['Sample'] = 'DMSO'


# In[6]:


adataBAFi.obs['Condition'] = 'D5BAFi'
adataBAFi.obs['Sample'] = 'BAFi'


# In[7]:


adataDMSO.var_names_make_unique()
adataBAFi.var_names_make_unique()


# In[8]:


import anndata
adata = anndata.concat([adataDMSO, adataBAFi], label="sample_id", keys=["D5DMSO", "D5BAFi"])


# In[9]:


adata.obs_names_make_unique()


# In[12]:


adata


# In[13]:


sc.pl.highest_expr_genes(adata, n_top=20,save='adatatop20genes1')


# In[18]:


sc.pp.calculate_qc_metrics(
    adata, inplace=True, log1p=True
)
adata.var["mt"] = adata.var_names.str.startswith("MT-")
sc.pp.calculate_qc_metrics(
    adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True
)


# In[19]:


sc.pl.violin(
    adata,
    ["n_genes_by_counts"],
    jitter=0.4,
    log=True,
    multi_panel=False,
    save='ngenesbycounts1'
)
sc.pl.violin(
    adata,
    ["total_counts"],
    jitter=0.4,
    log=True,
    multi_panel=False,
    save='totalcounts1'
)
sc.pl.violin(
    adata,
    ["pct_counts_mt"],
    jitter=0.4,
    log=True,
    multi_panel=False,
    save='mtcounts1'
)


# In[20]:


sc.pl.violin(
    adata,
    ["n_genes_by_counts"],
    jitter=0.4,
    groupby='sample_id',
    log=True,
    multi_panel=False,
    save='ngenesbycounts1sample'
)
sc.pl.violin(
    adata,
    ["total_counts"],
    jitter=0.4,
    groupby='sample_id',
    log=True,
    multi_panel=False,
    save='totalcounts1sample'
)
sc.pl.violin(
    adata,
    ["pct_counts_mt"],
    jitter=0.4,
    groupby='sample_id',
    log=True,
    multi_panel=False,
    save='mtcounts1sample'
)


# In[21]:


pd.crosstab(adata.obs.Sample, adata.obs.sample_id)


# In[22]:


adata= adata[adata.obs.n_genes_by_counts < 12000, :]
adata= adata[adata.obs.total_counts < 75000, :]
adata= adata[adata.obs.pct_counts_mt < 5, :].copy()
sc.pp.filter_cells(adata, min_genes=250)
sc.pp.filter_genes(adata, min_cells=3)


# In[23]:


pd.crosstab(adata.obs.Sample, adata.obs.sample_id)


# In[24]:


sc.pl.violin(
    adata,
    ["n_genes_by_counts"],
    jitter=0.4,
    log=True,
    multi_panel=False,
    save='ngenesbycounts2'
)
sc.pl.violin(
    adata,
    ["total_counts"],
    jitter=0.4,
    log=True,
    multi_panel=False,
    save='totalcounts2'
)
sc.pl.violin(
    adata,
    ["pct_counts_mt"],
    jitter=0.4,
    log=True,
    multi_panel=False,
    save='mtcounts2'
)
sc.pl.violin(
    adata,
    ["n_genes_by_counts"],
    jitter=0.4,
    groupby='sample_id',
    log=True,
    multi_panel=False,
    save='ngenesbycounts2sample'
)
sc.pl.violin(
    adata,
    ["total_counts"],
    jitter=0.4,
    groupby='sample_id',
    log=True,
    multi_panel=False,
    save='totalcounts2sample'
)
sc.pl.violin(
    adata,
    ["pct_counts_mt"],
    jitter=0.4,
    groupby='sample_id',
    log=True,
    multi_panel=False,
    save='mtcounts2sample'
)


# In[25]:


sc.pl.highest_expr_genes(adata, n_top=20, save='adatatop20genes2')


# In[26]:


sc.pl.scatter(adata, "total_counts", "n_genes_by_counts", color="pct_counts_mt")


# In[30]:


# Saving count data
adata.layers["counts"] = adata.X.copy()


# In[50]:


adata.obs


# In[51]:


#adata.write('adatas/adata.h5ad')


# In[75]:


#adata=sc.read_h5ad('/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/adatas/adata.h5ad')


# In[73]:


#adata.raw = adata


# In[1]:


#t=adata.raw.X.toarray()
#pd.DataFrame(data=t, index=adata.raw.obs_names, columns=adata.raw.var_names).to_csv('countmatrix.csv')


# ## Normalise and clustering

# In[76]:


sc.pp.normalize_total(adata, target_sum=1e4)


# In[77]:


sc.pp.log1p(adata)


# In[78]:


adata.write('adatas/adatalog1p.h5ad')


# In[79]:


sc.pp.highly_variable_genes(adata, min_mean=0.0125, max_mean=3, min_disp=0.5)


# In[80]:


sc.pl.highly_variable_genes(adata,save='highlyvariablegenes')


# In[81]:


adata.raw = adata.copy()


# In[82]:


adata = adata[:, adata.var.highly_variable]


# In[83]:


sc.pp.regress_out(adata, ["total_counts", "pct_counts_mt"])


# In[84]:


sc.pp.scale(adata, max_value=10,zero_center=False)


# In[85]:


sc.tl.pca(adata, svd_solver="arpack")


# In[86]:


sc.pl.pca(adata, color=['sample_id'],save='PCA')


# In[87]:


sc.pl.pca_variance_ratio(adata, log=True, save='pcaVariance')


# In[88]:


adata


# In[89]:


adata.obs


# In[90]:


#adata.write('adatas/adatapca.h5ad')


# In[91]:


sc.pp.neighbors(adata, n_neighbors=20, n_pcs=12)


# In[92]:


sc.tl.umap(adata)


# In[3]:


sc.pl.umap(adata, color=['sample_id'],title='Treatment', save='Sample_id-umap.pdf')
sc.pl.umap(adata, color=['GATA3'], save = 'GATA3-umap.pdf')
sc.pl.umap(adata, color=['NANOG'], save = 'NANOG-umap.pdf')
sc.pl.umap(adata, color=['GATA4'], save = 'GATA4-umap.pdf')
sc.pl.umap(adata, color=['GATA2'], save = 'GATA2-umap.pdf')
sc.pl.umap(adata, color=['TEAD1'], save = 'TEAD1-umap.pdf')
sc.pl.umap(adata, color=['POU5F1'], save = 'POU5F1-umap.pdf')
sc.pl.umap(adata, color=['SOX2'], save = 'SOX2-umap.pdf')
sc.pl.umap(adata, color=['DPPA4'], save = 'DPPA4-umap.pdf')
sc.pl.umap(adata, color=['DPPA5'], save = 'DPPA5-umap.pdf')


# In[12]:


sc.pl.umap(adata, color=['sample_id'],title='Treatment', save='Sample_id-umap.pdf')
sc.pl.umap(adata, color=['GATA3'],vmin=0, vmax=4, color_map='viridis',save = 'GATA3-umap.pdf')
sc.pl.umap(adata, color=['NANOG'],vmin=0, vmax=4, color_map='viridis',save = 'NANOG-umap.pdf')
sc.pl.umap(adata, color=['GATA4'],vmin=0, vmax=4, color_map='viridis',save = 'GATA4-umap.pdf')
sc.pl.umap(adata, color=['GATA2'],vmin=0, vmax=4, color_map='viridis',save = 'GATA2-umap.pdf')
sc.pl.umap(adata, color=['TEAD1'],vmin=0, vmax=4, color_map='viridis',save = 'TEAD1-umap.pdf')
sc.pl.umap(adata, color=['POU5F1'],vmin=0, vmax=4, color_map='viridis',save = 'POU5F1-umap.pdf')
sc.pl.umap(adata, color=['SOX2'],vmin=0, vmax=4, color_map='viridis',save = 'SOX2-umap.pdf')
sc.pl.umap(adata, color=['DPPA4'],vmin=0, vmax=4, color_map='viridis',save = 'DPPA4-umap.pdf')
sc.pl.umap(adata, color=['DPPA5'],vmin=0, vmax=4, color_map='viridis',save = 'DPPA5-umap.pdf')
sc.pl.umap(adata, color=['PRDM14'],vmin=0, vmax=4, color_map='viridis',save = 'PRDM14-umap.pdf')
sc.pl.umap(adata, color=['XIST'],vmin=0, vmax=4, color_map='viridis',save = 'XIST-umap.pdf')
sc.pl.umap(adata, color=['XACT'],vmin=0, vmax=4, color_map='viridis',save = 'XACT-umap.pdf')


# In[96]:


sc.tl.leiden(
    adata,
    resolution=0.1,
    random_state=0,
    n_iterations=2,
    directed=False,
)


# In[97]:


sc.pl.umap(adata, color=["leiden",'n_genes_by_counts','sample_id','total_counts','NANOG','GATA3','NR2F2','RPS29','TEAD1','GAPDH'], 
           #save = 'umapplot.pdf'
          )


# In[98]:


#adata.write('adatas/adataumap.h5ad')


# In[2]:


#sc.tl.rank_genes_groups(adata, "leiden", method="t-test")
#sc.pl.rank_genes_groups(adata, n_genes=50, sharey=False)
#adata.write('adatattest.h5ad')


# ## SCANPY DEG

# In[99]:


sc.settings.verbosity = 2  # reduce the verbosity


# In[46]:


sc.tl.rank_genes_groups(adata, "leiden", method="wilcoxon")
sc.pl.rank_genes_groups(adata, n_genes=50, sharey=False, save = True)
#adata.write('adatas/adataWilcox.h5ad')


# In[46]:


adata


# In[47]:


#sc.tl.rank_genes_groups(adata, "leiden", method="logreg", max_iter=1000)
#sc.pl.rank_genes_groups(adata, n_genes=25, sharey=False)
#adata.write('D5MOLogReg.h5ad')


# In[101]:


pd.DataFrame(adata.uns["rank_genes_groups"]["names"]).head(5)


# In[47]:


result = adata.uns["rank_genes_groups"]
groups = result["names"].dtype.names
pd.DataFrame(
    {
        group + "_" + key[:1]: result[key][group]
        for group in groups
        for key in ["names",'pvals_adj','logfoldchanges']
    }
).head(5)


# In[48]:


GenesCluster = pd.DataFrame(
    {
        group + "_" + key[:1]: result[key][group]
        for group in groups
        for key in ["names",'pvals_adj','logfoldchanges']
    }
)

GenesCluster.to_csv('LeidenGenesClusterWilcox2.csv',index=False)


# In[104]:


sc.tl.rank_genes_groups(adata, "leiden", groups=["1"], reference="2", method="wilcoxon")
sc.pl.rank_genes_groups(adata, groups=["1"], n_genes=50, save='TEvsEPI.pdf')


# In[105]:


sc.tl.rank_genes_groups(adata, "leiden", groups=["2"], reference="1", method="wilcoxon")
sc.pl.rank_genes_groups(adata, groups=["2"], n_genes=50, save='EPIvsTE.pdf')


# In[106]:


new_cluster_names = [
    "INT",
    "TE",
    "EPI",
    ]
adata.rename_categories("leiden", new_cluster_names)


# In[107]:


sc.pl.umap(adata, color="leiden", title="Clusters", save="clusters-umap.pdf")


# In[108]:


adata.write('adatas/adataleiden.h5ad')


# In[109]:


adata.obs["Annotation"] = adata.obs["Condition"].astype(str) + "_" + adata.obs["leiden"].astype(str)


# In[110]:


adata.obs


# In[111]:


sc.tl.rank_genes_groups(adata, "Annotation", groups=["D5BAFi_TE"], reference="D5DMSO_TE", method="wilcoxon")
sc.pl.rank_genes_groups(adata, groups=["D5BAFi_TE"], n_genes=50, 
                        #save='TEBvD.pdf'
                       )

result = adata.uns["rank_genes_groups"]
groups = result["names"].dtype.names
pd.DataFrame(
    {
        group + "_" + key[:1]: result[key][group]
        for group in groups
        for key in ["names", "pvals",'pvals_adj','logfoldchanges']
    }
).head(5)
GenesCluster = pd.DataFrame(
    {
        group + "_" + key[:1]: result[key][group]
        for group in groups
        for key in ["names",'pvals_adj','logfoldchanges']
    }
)

GenesCluster.to_csv('BTEvDTEAnnotationWilcoxLFC.csv',index=False)


# In[112]:


sc.tl.rank_genes_groups(adata, "Annotation", groups=["D5BAFi_INT"], reference="D5DMSO_TE", method="wilcoxon")
sc.pl.rank_genes_groups(adata, groups=["D5BAFi_INT"], n_genes=50, 
                        #save='TEBvD.pdf'
                       )

result = adata.uns["rank_genes_groups"]
groups = result["names"].dtype.names
pd.DataFrame(
    {
        group + "_" + key[:1]: result[key][group]
        for group in groups
        for key in ["names", "pvals",'pvals_adj','logfoldchanges']
    }
).head(5)
GenesCluster = pd.DataFrame(
    {
        group + "_" + key[:1]: result[key][group]
        for group in groups
        for key in ["names",'pvals_adj','logfoldchanges']
    }
)

GenesCluster.to_csv('BINTvDTEAnnotationWilcoxLFC.csv',index=False)


# In[113]:


sc.tl.rank_genes_groups(adata, "Annotation", groups=["D5DMSO_INT"], reference="D5DMSO_TE", method="wilcoxon")
sc.pl.rank_genes_groups(adata, groups=["D5DMSO_INT"], n_genes=50, 
                        #save='TEBvD.pdf'
                       )

result = adata.uns["rank_genes_groups"]
groups = result["names"].dtype.names
pd.DataFrame(
    {
        group + "_" + key[:1]: result[key][group]
        for group in groups
        for key in ["names", "pvals",'pvals_adj','logfoldchanges']
    }
).head(5)
GenesCluster = pd.DataFrame(
    {
        group + "_" + key[:1]: result[key][group]
        for group in groups
        for key in ["names",'pvals_adj','logfoldchanges']
    }
)

GenesCluster.to_csv('DINTvDTEAnnotationWilcoxLFC.csv',index=False)


# In[114]:


sc.tl.rank_genes_groups(adata, "Annotation", groups=["D5BAFi_INT"], reference="D5BAFi_TE", method="wilcoxon")
sc.pl.rank_genes_groups(adata, groups=["D5BAFi_INT"], n_genes=50, 
                        #save='TEBvD.pdf'
                       )

result = adata.uns["rank_genes_groups"]
groups = result["names"].dtype.names
pd.DataFrame(
    {
        group + "_" + key[:1]: result[key][group]
        for group in groups
        for key in ["names", "pvals",'pvals_adj','logfoldchanges']
    }
).head(5)
GenesCluster = pd.DataFrame(
    {
        group + "_" + key[:1]: result[key][group]
        for group in groups
        for key in ["names",'pvals_adj','logfoldchanges']
    }
)

GenesCluster.to_csv('BINTvBTEAnnotationWilcoxLFC.csv',index=False)


# In[115]:


sc.tl.rank_genes_groups(adata, "Annotation", groups=["D5BAFi_INT"], reference="D5DMSO_INT", method="wilcoxon")
sc.pl.rank_genes_groups(adata, groups=["D5BAFi_INT"], n_genes=50, 
                        #save='TEBvD.pdf'
                       )

result = adata.uns["rank_genes_groups"]
groups = result["names"].dtype.names
pd.DataFrame(
    {
        group + "_" + key[:1]: result[key][group]
        for group in groups
        for key in ["names", "pvals",'pvals_adj','logfoldchanges']
    }
).head(5)
GenesCluster = pd.DataFrame(
    {
        group + "_" + key[:1]: result[key][group]
        for group in groups
        for key in ["names",'pvals_adj','logfoldchanges']
    }
)

GenesCluster.to_csv('BINTvDINTAnnotationWilcoxLFC.csv',index=False)


# In[116]:


sc.tl.rank_genes_groups(adata, "Annotation", groups=["D5BAFi_EPI"], reference="D5DMSO_EPI", method="wilcoxon")
sc.pl.rank_genes_groups(adata, groups=["D5BAFi_EPI"], n_genes=50, 
                        #save='EPIBvD.pdf'
                       )


# In[117]:


sc.tl.rank_genes_groups(adata, "Annotation", groups=["D5DMSO_TE"], reference="D5BAFi_TE", method="wilcoxon")
sc.pl.rank_genes_groups(adata, groups=["D5DMSO_TE"], n_genes=50, 
                        #save='TEDvB.pdf'
                       )


# In[118]:


sc.tl.rank_genes_groups(adata, "Annotation", groups=["D5DMSO_EPI"], reference="D5BAFi_EPI", method="wilcoxon")
sc.pl.rank_genes_groups(adata, groups=["D5DMSO_EPI"], n_genes=50, 
                        #save='EPIDvB.pdf'
                       )


# In[68]:


sc.tl.rank_genes_groups(adata, "Annotation", groups=["D5BAFi_TE"], reference="D5BAFi_EPI", method="wilcoxon")
sc.pl.rank_genes_groups(adata, groups=["D5BAFi_TE"], n_genes=50, 
                        #save='BAFTEvEPI.pdf'
                       )


# In[119]:


sc.tl.rank_genes_groups(adata, "Annotation", groups=["D5BAFi_EPI"], reference="D5BAFi_TE", method="wilcoxon")
sc.pl.rank_genes_groups(adata, groups=["D5BAFi_EPI"], n_genes=50, 
                        #save='BAFEPIvTE.pdf'
                       )


# In[120]:


sc.tl.rank_genes_groups(adata, "Annotation", groups=["D5DMSO_EPI"], reference="D5DMSO_TE", method="wilcoxon")
sc.pl.rank_genes_groups(adata, groups=["D5DMSO_EPI"], n_genes=50, 
                        #save='DMSOEPIvTE.pdf'
                       )


# In[121]:


sc.tl.rank_genes_groups(adata, "Annotation", groups=["D5DMSO_TE"], reference="D5DMSO_EPI", method="wilcoxon")
sc.pl.rank_genes_groups(adata, groups=["D5DMSO_TE"], n_genes=50, 
                        #save='DMSOTEvEPI.pdf'
                       )


# In[122]:


sc.tl.rank_genes_groups(adata, "Annotation", method="wilcoxon")
sc.pl.rank_genes_groups(adata, n_genes=50, sharey=False, save = True)


# In[225]:


adata=sc.read_h5ad('/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/adatas/SCENICplusD5MO.h5ad')
adata.uns['log1p']["base"] = None
sc.tl.rank_genes_groups(adata, "Annotation", method="wilcoxon")
sc.pl.rank_genes_groups(adata, n_genes=50, sharey=False, save = True)

result = adata.uns["rank_genes_groups"]
groups = result["names"].dtype.names
pd.DataFrame(
    {
        group + "_" + key[:1]: result[key][group]
        for group in groups
        for key in ["names","pvals",'pvals_adj','logfoldchanges']
    }
).head(5)
GenesCluster = pd.DataFrame(
    {
        group + "_" + key[:1]: result[key][group]
        for group in groups
        for key in ["names","pvals",'pvals_adj','logfoldchanges']
    }
)

GenesCluster.to_csv('GenesAnnotationWilcox2.csv',index=False)


# In[124]:


sc.tl.rank_genes_groups(adata, "sample_id", method="wilcoxon")
sc.pl.rank_genes_groups(adata, n_genes=50, sharey=False, save = 'Sample_idWilcox')


# In[125]:


result = adata.uns["rank_genes_groups"]
groups = result["names"].dtype.names
pd.DataFrame(
    {
        group + "_" + key[:1]: result[key][group]
        for group in groups
        for key in ["names", "pvals"]
    }
).head(5)
GenesCluster = pd.DataFrame(
    {
        group + "_" + key[:1]: result[key][group]
        for group in groups
        for key in ["names", "pvals"]
    }
)

GenesCluster.to_csv('GenesSample_idWilcox.csv',index=False)


# In[246]:


marker_genes = {
    "EPI": ["POU5F1",'NANOG','SOX2'],
    "Naive": ["SUSD2", "PRDM14", "DPPA5",'HEY2','UTF1'],
    'Blastocyst':['PBX1','DNMT3L','TFCP2L1','DPPA4','LAMA1','KRT18'],
    "TE": ["GATA2", "GATA3", "TEAD1",'TACSTD2','ENPEP','GRHL2','CDX2'],
    "pTE": ["HAND1",'CGA','NR2F2'],
    "HYPO": ["GATA4",'PDGFRA','SOX17',],
    "Primed": ["OTX2", "ZIC3",'TCF4'],
    'SWI/SNF-ATPase':['SMARCA2','SMARCA4']
}


# In[247]:


#desired_order = ["D5DMSO_INT", "D5BAFi_INT", "D5DMSO_TE", "D5BAFi_TE", "D5DMSO_EPI","D5BAFi_EPI"]
# Reorder the categories
#adata.obs["Annotation"].cat.reorder_categories(desired_order, ordered=True, inplace=True)
sc.pl.dotplot(adata, 
              marker_genes, 
              groupby="Annotation", 
              log=True,
              standard_scale='var',
              save='Markers_AnnotationVAR.pdf'
             )


# ## SCENIC+ PREP

# In[130]:


adata.obs


# In[131]:


adata.obs["barcode"] = adata.obs.index


# In[132]:


adata.obs


# In[133]:


adata.write('adatas/AnnotationD5MO.h5ad')


# In[134]:


adata.obs["Index"] = adata.obs["barcode"].astype(str) + "." + adata.obs["sample_id"].astype(str) + "___" + adata.obs["sample_id"].astype(str)
adata.obs
adata.obs.index = adata.obs['Index']
adata.obs.index.name=None
adata.obs
adata.obs_names
adata.write('SCENICplusD5MO.h5ad')


# In[136]:


adata.obs


# # pycisTopic

# ## PREP

# In[137]:


adata=sc.read_h5ad('/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/adatas/AnnotationD5MO.h5ad')
adata.obs


# In[138]:


import pycisTopic


# In[3]:


import os
WORK_DIR='/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5'
DATA_DIR='/staging/leuven/stg_00041/Sam/MO3-analysis/DATA/'
OUT_DIR=os.path.join(WORK_DIR,'outs')
PLOT_DIR=os.path.join(WORK_DIR,'plots')

os.makedirs(OUT_DIR,exist_ok=True)
os.makedirs(PLOT_DIR,exist_ok=True)


# In[140]:


print('Fragments files and indices:')
print('_________________________________')
for file in os.listdir(os.path.join(DATA_DIR,'ATAC_Fragments')):
    if file.endswith('.tsv.gz') or file.endswith('.tsv.gz.tbi'):
        print(f'\t{file}')


# In[142]:


import pandas as pd
adata.obs
cell_data = adata.obs
cell_data


# ## Pseudobulk ATAC-seq profiles

# In[143]:


cell_data[['sample_id','barcode','Annotation']]


# In[144]:


import pandas as pd
chromsizes = pd.read_table('https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.chrom.sizes',
                           header=None,
                           names=['Chromosome','End']
                          )
chromsizes.insert(1,'Start',0)
chromsizes.head()


# In[145]:


fragments_dict={
    'D5DMSO':'/staging/leuven/stg_00041/Sam/MO3-analysis/DATA/ATAC_Fragments/D5DMSO_atac_fragments.tsv.gz',
    'D5BAFi':'/staging/leuven/stg_00041/Sam/MO3-analysis/DATA/ATAC_Fragments/D5BAFi_atac_fragments.tsv.gz'
}
fragments_dict


# ### Run on server through SLURM as Python script

# ## SLURM:
#!/bin/bash
#SBATCH --cluster=wice
#SBATCH --job-name="pycistopic-pseudobulk"
#SBATCH -A lpasquelab
#SBATCH --time=00:10:00
#SBATCH -N 1
#SBATCH --ntasks-per-node=72
#SBATCH --mem-per-cpu=3400M
#SBATCH --output=%x-%j.log
#SBATCH --get-user-env


#################################

cd /staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SLURM

module --force purge
source /user/leuven/351/vsc35163/.bashrc

source $VSC_DATA/miniconda3/etc/profile.d/conda.sh

source activate scenicplus

python pycistopic-pseudobulking-mo3d5.py

echo 'Joepie, ik ben klaar'
# ## Python Script
#!/data/leuven/351/vsc35163/miniconda3/envs/scenicplus/bin/python

import pycisTopic
import os
import scanpy as sc
import pandas as pd

WORK_DIR='/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5'
DATA_DIR='/staging/leuven/stg_00041/Sam/MO3-analysis/DATA/'
OUT_DIR=os.path.join(WORK_DIR,'outs')
PLOT_DIR=os.path.join(WORK_DIR,'plots')

os.makedirs(OUT_DIR,exist_ok=True)
os.makedirs(PLOT_DIR,exist_ok=True)

print('Fragments files and indices:')
print('_________________________________')
for file in os.listdir(os.path.join(DATA_DIR,'ATAC_Fragments')):
    if file.endswith('.tsv.gz') or file.endswith('.tsv.gz.tbi'):
        print(f'\t{file}')


adata=sc.read_h5ad('/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/adatas/AnnotationD5MO.h5ad')
cell_data = adata.obs

chromsizes = pd.read_table('https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.chrom.sizes',
                           header=None,
                           names=['Chromosome','End']
                          )
chromsizes.insert(1,'Start',0)

fragments_dict={
    'D5DMSO':'/staging/leuven/stg_00041/Sam/MO3-analysis/DATA/ATAC_Fragments/D5DMSO_atac_fragments.tsv.gz',
    'D5BAFi':'/staging/leuven/stg_00041/Sam/MO3-analysis/DATA/ATAC_Fragments/D5BAFi_atac_fragments.tsv.gz'
}
fragments_dict

from pycisTopic.pseudobulk_peak_calling import export_pseudobulk
os.makedirs(os.path.join(OUT_DIR,'consensus_peak_calling'),exist_ok=True)
os.makedirs(os.path.join(OUT_DIR,'consensus_peak_calling/pseudobulk_bed_files'),exist_ok=True)
os.makedirs(os.path.join(OUT_DIR,'consensus_peak_calling/pseudobulk_bw_files'),exist_ok=True)

bw_paths, bed_paths = export_pseudobulk(
    input_data = cell_data,
    variable = "Annotation",
    sample_id_col = "sample_id",
    chromsizes = chromsizes,
    bed_path = os.path.join(OUT_DIR, "consensus_peak_calling/pseudobulk_bed_files"),
    bigwig_path = os.path.join(OUT_DIR, "consensus_peak_calling/pseudobulk_bw_files"),
    path_to_fragments = fragments_dict,
    n_cpu = 10,
    normalize_bigwig = True,
    temp_dir = "/tmp",
    split_pattern = "-"
)
# ## ON SERVER

# cd /staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SLURM
# 
# 
# sbatch pycistopic-pseudobulk-d5mo.slurm
# 
# 
# squeue -M wice
import pycisTopic
import os
import scanpy as sc
import pandas as pd

WORK_DIR='/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5'
DATA_DIR='/staging/leuven/stg_00041/Sam/MO3-analysis/DATA/'
OUT_DIR=os.path.join(WORK_DIR,'outs')
PLOT_DIR=os.path.join(WORK_DIR,'plots')

os.makedirs(OUT_DIR,exist_ok=True)
os.makedirs(PLOT_DIR,exist_ok=True)

print('Fragments files and indices:')
print('_________________________________')
for file in os.listdir(os.path.join(DATA_DIR,'ATAC_Fragments')):
    if file.endswith('.tsv.gz') or file.endswith('.tsv.gz.tbi'):
        print(f'\t{file}')


adata=sc.read_h5ad('/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/adatas/AnnotationD5MO.h5ad')
cell_data = adata.obs

chromsizes = pd.read_table('https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.chrom.sizes',
                           header=None,
                           names=['Chromosome','End']
                          )
chromsizes.insert(1,'Start',0)

fragments_dict={
    'D5DMSO':'/staging/leuven/stg_00041/Sam/MO3-analysis/DATA/ATAC_Fragments/D5DMSO_atac_fragments.tsv.gz',
    'D5BAFi':'/staging/leuven/stg_00041/Sam/MO3-analysis/DATA/ATAC_Fragments/D5BAFi_atac_fragments.tsv.gz'
}
fragments_dict

from pycisTopic.pseudobulk_peak_calling import export_pseudobulk
os.makedirs(os.path.join(OUT_DIR,'consensus_peak_calling'),exist_ok=True)
os.makedirs(os.path.join(OUT_DIR,'consensus_peak_calling/pseudobulk_bed_files'),exist_ok=True)
os.makedirs(os.path.join(OUT_DIR,'consensus_peak_calling/pseudobulk_bw_files'),exist_ok=True)

bw_paths, bed_paths = export_pseudobulk(
    input_data = cell_data,
    variable = "Annotation",
    sample_id_col = "sample_id",
    chromsizes = chromsizes,
    bed_path = os.path.join(OUT_DIR, "consensus_peak_calling/pseudobulk_bed_files"),
    bigwig_path = os.path.join(OUT_DIR, "consensus_peak_calling/pseudobulk_bw_files"),
    path_to_fragments = fragments_dict,
    n_cpu = 10,
    normalize_bigwig = True,
    temp_dir = "/tmp",
    split_pattern = "-"
)
# ### Continue

# In[146]:


bw_paths = {
    'D5BAFi_EPI':'/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/consensus_peak_calling/pseudobulk_bw_files/D5BAFi_EPI.bw',
    'D5BAFi_TE':'/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/consensus_peak_calling/pseudobulk_bw_files/D5BAFi_TE.bw',
    'D5BAFi_INT':'/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/consensus_peak_calling/pseudobulk_bw_files/D5BAFi_INT.bw',
    'D5DMSO_EPI':'/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/consensus_peak_calling/pseudobulk_bw_files/D5DMSO_EPI.bw',
    'D5DMSO_TE':'/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/consensus_peak_calling/pseudobulk_bw_files/D5DMSO_TE.bw',
    'D5DMSO_INT':'/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/consensus_peak_calling/pseudobulk_bw_files/D5DMSO_INT.bw'
}

# Create the necessary directory
output_dir = os.path.join(OUT_DIR, "consensus_peak_calling")
os.makedirs(output_dir, exist_ok=True)

# Write the TSV file
with open(os.path.join(output_dir, "bw_paths.tsv"), "wt") as f:
    for v in bw_paths:
        f.write(f"{v}\t{bw_paths[v]}\n")


# In[147]:


bed_paths = {
    'D5BAFi_EPI':'/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/consensus_peak_calling/pseudobulk_bed_files/D5BAFi_EPI.fragments.tsv.gz',
    'D5BAFi_TE':'/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/consensus_peak_calling/pseudobulk_bed_files/D5BAFi_TE.fragments.tsv.gz',
    'D5BAFi_INT':'/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/consensus_peak_calling/pseudobulk_bed_files/D5BAFi_INT.fragments.tsv.gz',
    'D5DMSO_EPI':'/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/consensus_peak_calling/pseudobulk_bed_files/D5DMSO_EPI.fragments.tsv.gz',
    'D5DMSO_TE':'/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/consensus_peak_calling/pseudobulk_bed_files/D5DMSO_TE.fragments.tsv.gz',
    'D5DMSO_INT':'/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/consensus_peak_calling/pseudobulk_bed_files/D5DMSO_INT.fragments.tsv.gz'
}

# Create the necessary directory
output_dir = os.path.join(OUT_DIR, "consensus_peak_calling")
os.makedirs(output_dir, exist_ok=True)

# Write the TSV file for bed_paths
with open(os.path.join(output_dir, "bed_paths.tsv"), "wt") as f:
    for v in bed_paths:
        f.write(f"{v}\t{bed_paths[v]}\n")


# In[148]:


#runtime: 5 minutes
from pycisTopic.pseudobulk_peak_calling import peak_calling
macs_path = "macs2"

narrow_peak_dict = peak_calling(
    macs_path = macs_path,
    bed_paths = bed_paths,
    outdir = '/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/consensus_peak_calling/MACS',
    genome_size = 'hs',
    n_cpu = 2,
    input_format = 'BEDPE',
    shift = 73,
    ext_size = 146,
    keep_dup = 'all',
    q_value = 0.05,
    _temp_dir = '/scratch/leuven/351/vsc35163'
)


# In[150]:


#runtime: 5 minutes
from pycisTopic.iterative_peak_calling import get_consensus_peaks
# Other param
peak_half_width=250
path_to_blacklist="/staging/leuven/stg_00041/Sam/MO3-analysis/hg38-blacklist.v2.bed"
# Get consensus peaks
consensus_peaks = get_consensus_peaks(
    narrow_peaks_dict = narrow_peak_dict,
    peak_half_width = peak_half_width,
    chromsizes = chromsizes,
    path_to_blacklist = path_to_blacklist)


# In[151]:


consensus_peaks.to_bed(
    path = os.path.join(OUT_DIR, "consensus_peak_calling/consensus_regions.bed"),
    keep =True,
    compression = 'infer',
    chain = False)


# ## QC

# In[4]:


QC_DIR=os.path.join(OUT_DIR,'QC')
os.makedirs(QC_DIR,exist_ok=True)


# In[1]:


get_ipython().system('pycistopic tss gene_annotation_list | grep Human')


# In[155]:


get_ipython().system('pycistopic tss get_tss      --output {QC_DIR}/tss.bed      --name "hsapiens_gene_ensembl"      --to-chrom-source ucsc      --ucsc hg38')


# In[157]:


get_ipython().system('head {QC_DIR}/tss.bed | column -t')


# ## Run on server: runtime: 5 min per sample
tmux
srun -n 1 -c 6 --mem 32G --time=16:00:00 -A lpasquelab -p interactive --cluster wice --pty bash -l
cd /staging/leuven/stg_00041/Sam/MO3-analysis/RUN4
conda activate scenicpluspycistopic qc --fragments /staging/leuven/stg_00041/Sam/MO3-analysis/DATA/ATAC_Fragments/D5DMSO_atac_fragments.tsv.gz --regions /staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/consensus_peak_calling/consensus_regions.bed --tss /staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/QC/tss.bed --output /staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/QC/D5DMSOpycistopic qc --fragments /staging/leuven/stg_00041/Sam/MO3-analysis/DATA/ATAC_Fragments/D5BAFi_atac_fragments.tsv.gz --regions /staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/consensus_peak_calling/consensus_regions.bed --tss /staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/QC/tss.bed --output /staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/QC/D5BAFi
# ## continu

# In[158]:


from pycisTopic.plotting.qc_plot import plot_sample_stats, plot_barcode_stats
import matplotlib.pyplot as plt


# In[159]:


for sample_id in fragments_dict:
    fig = plot_sample_stats(
        sample_id = sample_id,
        pycistopic_qc_output_dir = QC_DIR
    )


# In[160]:


from pycisTopic.qc import get_barcodes_passing_qc_for_sample
sample_id_to_barcodes_passing_filters = {}
sample_id_to_thresholds = {}
for sample_id in fragments_dict:
    (
        sample_id_to_barcodes_passing_filters[sample_id],
        sample_id_to_thresholds[sample_id]
    ) = get_barcodes_passing_qc_for_sample(
            sample_id = sample_id,
            pycistopic_qc_output_dir = QC_DIR,
            unique_fragments_threshold = None, # use automatic thresholding
            tss_enrichment_threshold = None, # use automatic thresholding
            frip_threshold = 0,
            use_automatic_thresholds = True,
    )


# In[161]:


for sample_id in fragments_dict:
    fig = plot_barcode_stats(
        sample_id = sample_id,
        pycistopic_qc_output_dir = QC_DIR,
        bc_passing_filters = sample_id_to_barcodes_passing_filters[sample_id],
        detailed_title = False,
        **sample_id_to_thresholds[sample_id]
    )


# ## Creating Cis-topic object and add meta data

# In[162]:


path_to_regions = os.path.join(OUT_DIR, "consensus_peak_calling/consensus_regions.bed")
path_to_blacklist = "/staging/leuven/stg_00041/Sam/MO3-analysis/hg38-blacklist.v2.bed"
pycistopic_qc_output_dir = QC_DIR


# In[163]:


#runtime: 30 min
from pycisTopic.cistopic_class import create_cistopic_object_from_fragments
import polars as pl

cistopic_obj_list = []
for sample_id in fragments_dict:
    sample_metrics = pl.read_parquet(
        os.path.join(pycistopic_qc_output_dir, f'{sample_id}.fragments_stats_per_cb.parquet')
    ).to_pandas().set_index("CB").loc[ sample_id_to_barcodes_passing_filters[sample_id] ]
    cistopic_obj = create_cistopic_object_from_fragments(
        path_to_fragments = fragments_dict[sample_id],
        path_to_regions = path_to_regions,
        path_to_blacklist = path_to_blacklist,
        metrics = sample_metrics,
        valid_bc = sample_id_to_barcodes_passing_filters[sample_id],
        n_cpu = 2,
        project = sample_id,
        split_pattern = '.'
    )
    cistopic_obj_list.append(cistopic_obj)
    
import pickle
pickle.dump(
    cistopic_obj_list,
    open(os.path.join(OUT_DIR,'cistopic_obj_list.pkl'),'wb')
)

## If you want to restart from this point:

# Replace 'path_to_your_file.pkl' with the actual path to your PKL file
file_path = '/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/cistopic_obj_list.pkl'

# Open the file in binary mode and load the data
with open(file_path, 'rb') as file:
    cistopic_obj_list = pickle.load(file)

# Now 'data' contains the deserialized Python object
print(cistopic_obj_list)
# In[164]:


cistopic_obj_list


# In[165]:


cistopic_obj = cistopic_obj_list[0]
cistopic_obj.merge(cistopic_obj_list[1:])
cistopic_obj.cell_data


# In[166]:


cistopic_obj.cell_data['indexCTO']=cistopic_obj.cell_data.index


# In[167]:


cistopic_obj.cell_data


# In[168]:


cistopic_obj.cell_data.index = cistopic_obj.cell_data['barcode']
cistopic_obj.cell_data.index.name=None
cistopic_obj.cell_data


# In[169]:


cell_data


# In[170]:


cistopic_obj.cell_data = cistopic_obj.cell_data.join(cell_data, rsuffix='_scanpy')


# In[171]:


cistopic_obj.cell_data


# In[172]:


cell_data


# In[173]:


cistopic_obj.cell_data.index = cistopic_obj.cell_data['indexCTO']
cistopic_obj.cell_data.index.name=None
cistopic_obj.cell_data


# In[174]:


import pickle
pickle.dump(
    cistopic_obj,
    open(os.path.join(OUT_DIR,'cistopic_obj-metadata.pkl'),'wb')
)


# ## Running Scrublet: removing doublets (optional)

# In[175]:


import scrublet as scr
scrub = scr.Scrublet(cistopic_obj.fragment_matrix.T, expected_doublet_rate=0.1)
doublet_scores, predicted_doublets = scrub.scrub_doublets()
scrub.plot_histogram();
scrub.call_doublets(threshold=0.22)
scrub.plot_histogram();
scrublet = pd.DataFrame([scrub.doublet_scores_obs_, scrub.predicted_doublets_], columns=cistopic_obj.cell_names, index=['Doublet_scores_fragments', 'Predicted_doublets_fragments']).T


# In[176]:


cistopic_obj.add_cell_data(scrublet, split_pattern = '--')
sum(cistopic_obj.cell_data.Predicted_doublets_fragments == True)


# In[177]:


pd.crosstab(cistopic_obj.cell_data.sample_id, cistopic_obj.cell_data.Predicted_doublets_fragments)


# In[178]:


cistopic_obj.cell_data


# In[179]:


pickle.dump(
    cistopic_obj,
    open(os.path.join(OUT_DIR, "cistopic_obj-DR.pkl"), "wb")
)


# In[180]:


# Remove doublets
singlets = cistopic_obj.cell_data[cistopic_obj.cell_data.Predicted_doublets_fragments == False].index.tolist()
# Subset cisTopic object
cistopic_obj_noDBL = cistopic_obj.subset(singlets, copy=True, split_pattern='--')
print(cistopic_obj_noDBL)


# In[181]:


pd.crosstab(cistopic_obj_noDBL.cell_data.sample_id,cistopic_obj_noDBL.cell_data.Predicted_doublets_fragments)


# In[182]:


pickle.dump(
    cistopic_obj_noDBL,
    open(os.path.join(OUT_DIR, "cistopic_objDoubletsRemoved.pkl"), "wb")
)


# In[183]:


cistopic_obj = cistopic_obj_noDBL


# In[184]:


cistopic_obj.cell_data
pd.crosstab(cistopic_obj.cell_data.sample_id,cistopic_obj.cell_data.Predicted_doublets_fragments)


# ## Run models
!wget https://github.com/mimno/Mallet/releases/download/v202108/Mallet-202108-bin.tar.gz
!tar -xf Mallet-202108-bin.tar.gz
# In[189]:


get_ipython().system('mkdir -p /scratch/leuven/351/vsc35163/ray_spill/mallet_run4/tutorial/')


# ## Run on Server

# ### SLURM
#!/bin/bash
#SBATCH --cluster=wice
#SBATCH --job-name="RunPyCisTopicModels"
#SBATCH -A lpasquelab
#SBATCH --time=16:00:00
#SBATCH -N 1
#SBATCH --ntasks-per-node=72
#SBATCH --mem-per-cpu=3400M
#SBATCH --output=%x-%j.log
#SBATCH --get-user-env


#################################

cd /staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SLURM

module --force purge
source /user/leuven/351/vsc35163/.bashrc

source $VSC_DATA/miniconda3/etc/profile.d/conda.sh

source activate scenicplus

python RunPyCisTopicModels.py

echo 'Joepie, ik ben klaar'
# ### Python SCRIPT
#!/data/leuven/351/vsc35163/miniconda3/envs/scenicplus/bin/python

import pickle
import pycisTopic
import os

WORK_DIR='/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5'
DATA_DIR='/staging/leuven/stg_00041/Sam/MO3-analysis/DATA/'
OUT_DIR=os.path.join(WORK_DIR,'outs')
PLOT_DIR=os.path.join(WORK_DIR,'plots')

with open('/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/cistopic_objDoubletsRemoved.pkl','rb') as file:
    cistopic_obj=pickle.load(file)

os.environ['MALLET_MEMORY'] = '200G'
from pycisTopic.lda_models import run_cgs_models_mallet
# Configure path Mallet
mallet_path="/staging/leuven/stg_00041/Sam/MO3-analysis/Mallet-202108/bin/mallet"
# Run models
models=run_cgs_models_mallet(
    cistopic_obj,
    n_topics=[2, 5, 10, 15, 20, 25, 30, 35, 40, 45, 50],
    n_cpu=2,
    n_iter=500,
    random_state=555,
    alpha=50,
    alpha_by_topic=True,
    eta=0.1,
    eta_by_topic=False,
    tmp_path="/scratch/leuven/351/vsc35163/ray_spill/mallet_run4/tutorial",
    save_path="/scratch/leuven/351/vsc35163/ray_spill/mallet_run4/tutorial",
    mallet_path=mallet_path,
)

pickle.dump(
    models,
    open(os.path.join(OUT_DIR, "cistopic-models.pkl"), "wb")
)
# ### On Server
cd /staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SLURM/

ls

sbatch RunPyCisTopicModels.slurm

squeue -M wice

# ### Continue

# In[6]:


with open('/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/cistopic_objDoubletsRemoved.pkl','rb') as file:
    cistopic_obj=pickle.load(file)
    
# Replace 'path_to_your_file.pkl' with the actual path to your PKL file
file_path = '/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/cistopic-models.pkl'

# Open the file in binary mode and load the data
with open(file_path, 'rb') as file:
    models = pickle.load(file)

# Now 'data' contains the deserialized Python object
print(models)


# In[7]:


cistopic_obj


# ## Model Selection

# In[9]:


from pycisTopic.lda_models import evaluate_models
model = evaluate_models(
    models,
    select_model = 20,
    return_model = True
)


# In[10]:


cistopic_obj.add_LDA_model(model)


# In[11]:


pickle.dump(
    cistopic_obj,
    open(os.path.join(OUT_DIR, "cistopic_obj-model-selected.pkl"), "wb")
)


# ## Clustering and Visualisation

# In[12]:


# Replace 'path_to_your_file.pkl' with the actual path to your PKL file
file_path = '/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/cistopic_obj-model-selected.pkl'

# Open the file in binary mode and load the data
with open(file_path, 'rb') as file:
    cistopic_obj = pickle.load(file)

# Now 'data' contains the deserialized Python object
cistopic_obj.cell_data


# In[6]:


from pycisTopic.clust_vis import (
    find_clusters,
    run_umap,
    run_tsne,
    plot_metadata,
    plot_topic,
    cell_topic_heatmap
)


# In[14]:


find_clusters(
    cistopic_obj,
    target  = 'cell',
    k = 10,
    res = [0.1,0.15,0.2,0.6, 1.2, 2],
    prefix = 'pycisTopic_',
    scale = True,
    split_pattern = '-'
)


# In[15]:


cistopic_obj.projections["cell"] = {}
run_umap(
    cistopic_obj,
    target  = 'cell', scale=True)


# In[16]:


run_tsne(
    cistopic_obj,
    target  = 'cell', scale=True)


# In[17]:


pd.DataFrame(cistopic_obj.cell_data).to_csv('/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/cistopicmodelsmetadata.csv')


# In[18]:


plot_metadata(
    cistopic_obj,
    reduction_name='UMAP',
    variables=['sample_id','pycisTopic_leiden_10_0.1','pycisTopic_leiden_10_0.15','pycisTopic_leiden_10_0.2','pycisTopic_leiden_10_0.6', 'pycisTopic_leiden_10_1.2', 'pycisTopic_leiden_10_2'],
    target='cell', num_columns=4,
    text_size=10,
    dot_size=5)


# In[20]:


plot_metadata(
    cistopic_obj,
    reduction_name='UMAP',
    variables=['leiden'],
    target='cell', num_columns=4,
    text_size=10,
    remove_nan= False,
    show_label=False,
    show_legend=True,
    dot_size=5,
    save ='ATACannotion-umap.pdf'
)
plot_metadata(
    cistopic_obj,
    reduction_name='UMAP',
    variables=['sample_id'],
    target='cell', num_columns=4,
    text_size=10,
    remove_nan= False,
    show_label=False,
    show_legend=True,
    dot_size=5,
    save ='ATACsample_id-umap.pdf'
)
plot_metadata(
    cistopic_obj,
    reduction_name='UMAP',
    variables=['pycisTopic_leiden_10_0.1'],
    target='cell', num_columns=4,
    text_size=10,
    remove_nan= False,
    show_label=False,
    show_legend=True,
    dot_size=5,
    save ='ATAC-0_1-umap.pdf')

plot_metadata(
    cistopic_obj,
    reduction_name='UMAP',
    variables=['pycisTopic_leiden_10_0.2'],
    target='cell', num_columns=4,
    text_size=10,
    remove_nan= False,
    show_label=False,
    show_legend=True,
    dot_size=5,
    save ='ATAC-0_2-umap.pdf')


# In[21]:


cistopic_obj.cell_data


# In[23]:


annot_dict = {}
for resolution in [0.1,0.15,0.2,0.6, 1.2, 2]:
    annot_dict[f"pycisTopic_leiden_10_{resolution}"] = {}
    for cluster in set(cistopic_obj.cell_data[f"pycisTopic_leiden_10_{resolution}"]):
        counts = cistopic_obj.cell_data.loc[
            cistopic_obj.cell_data.loc[cistopic_obj.cell_data[f"pycisTopic_leiden_10_{resolution}"] == cluster].index,
            "leiden"].value_counts()
        annot_dict[f"pycisTopic_leiden_10_{resolution}"][cluster] = f"{counts.index[counts.argmax()]}({cluster})"


# In[24]:


annot_dict


# In[25]:


for resolution in [0.1,0.15,0.2,0.6, 1.2, 2]:
    cistopic_obj.cell_data[f'pycisTopic_leiden_10_{resolution}'] = [
        annot_dict[f'pycisTopic_leiden_10_{resolution}'][x] for x in cistopic_obj.cell_data[f'pycisTopic_leiden_10_{resolution}'].tolist()
    ]


# In[27]:


plot_metadata(
    cistopic_obj,
    reduction_name='UMAP',
    variables=['sample_id', 'pycisTopic_leiden_10_0.1', 'pycisTopic_leiden_10_0.15', 'pycisTopic_leiden_10_0.2','pycisTopic_leiden_10_0.6', 'pycisTopic_leiden_10_1.2', 'pycisTopic_leiden_10_2'],
    target='cell', num_columns=3,
    show_label=False,
    show_legend=True,
    text_size=10,
    dot_size=5)


# In[32]:


from pycisTopic.clust_vis import (
    plot_metadata
)
plot_metadata(
    cistopic_obj,
    reduction_name='UMAP',
    variables=['sample_id'],
    target='cell', num_columns=4,
    text_size=10,
    remove_nan= False,
    show_label=False,
    show_legend=True,
    dot_size=3,
    save ='ATAC-sample_id-umap.pdf')


# In[28]:


cistopic_obj.cell_data.columns


# In[29]:


plot_metadata(
    cistopic_obj,
    reduction_name='UMAP',
    variables=['log10_unique_fragments_count', 'tss_enrichment', 'fraction_of_fragments_in_peaks'],
    target='cell', num_columns=4,
    text_size=10,
    dot_size=5,
    save='umap-l10-tss-ffp.pdf')


# In[30]:


plot_topic(
    cistopic_obj,
    reduction_name = 'UMAP',
    target = 'cell',
    num_columns=5,
    save='topics-umap.pdf'
)


# In[31]:


cell_topic_heatmap(
    cistopic_obj,
    variables = [
        'pycisTopic_leiden_10_0.1',
        'sample_id'
        ],
    scale = True,
    cluster_topics = True,
    legend_loc_x = 1.0,
    legend_loc_y = -1.2,
    legend_dist_y = -1,
    figsize = (10, 10),
    color_dictionary=
    #save = 'topicheatmaps.pdf'
)
cell_topic_heatmap(
    cistopic_obj,
    variables = [
        'pycisTopic_leiden_10_0.1',
        #'sample_id'
        ],
    scale = True,
    cluster_topics = True,
    legend_loc_x = 1.0,
    legend_loc_y = -1.2,
    legend_dist_y = -1,
    figsize = (10, 10),
    save = 'topic-topicheatmaps.pdf'
)
cell_topic_heatmap(
    cistopic_obj,
    variables = [
        #'pycisTopic_leiden_10_0.1',
        'sample_id'
        ],
    scale = True,
    cluster_topics = True,
    legend_loc_x = 1.0,
    legend_loc_y = -1.2,
    legend_dist_y = -1,
    figsize = (10, 10),
    save = 'sample-topicheatmaps.pdf'
)


# In[8]:


from pycisTopic.clust_vis import (
    plot_metadata,
    cell_topic_heatmap
)
cell_topic_heatmap(
    cistopic_obj,
    variables = [
        'pycisTopic_leiden_10_0.1',
        'sample_id'
        ],
    scale = False,
    cluster_topics = False,
    legend_loc_x = 1.0,
    legend_loc_y = -1.2,
    legend_dist_y = -1,
    figsize = (10, 10),
    #save = 'order-topicheatmaps.pdf'
)
cell_topic_heatmap(
    cistopic_obj,
    variables = [
        'pycisTopic_leiden_10_0.1',
        #'sample_id'
        ],
    scale = True,
    cluster_topics = False,
    legend_loc_x = 1.0,
    legend_loc_y = -1.2,
    legend_dist_y = -1,
    figsize = (10, 10),
    save = 'order-topic-topicheatmaps.pdf'
)
cell_topic_heatmap(
    cistopic_obj,
    variables = [
        #'pycisTopic_leiden_10_0.1',
        'sample_id'
        ],
    scale = True,
    cluster_topics = False,
    legend_loc_x = 1.0,
    legend_loc_y = -1.2,
    legend_dist_y = -1,
    figsize = (10, 10),
    save = 'order-sample-topicheatmaps.pdf'
)


# In[33]:


pickle.dump(
    cistopic_obj,
    open(os.path.join(OUT_DIR, "cistopic_obj-annotated-topics.pkl"), "wb")
)


# ## Topic Binarization & QC
with open("/staging/leuven/stg_00041/Sam/MO3-analysis/SCENICplus/D5/outs/cistopic_obj_GeneActivity.pkl", "rb") as f:
    cistopic_obj = pickle.load(f)
cistopic_obj.cell_names[-5:]
# In[34]:


from pycisTopic.topic_binarization import binarize_topics


# In[35]:


region_bin_topics_top_3k = binarize_topics(
    cistopic_obj, method='ntop', ntop = 3_000,
    plot=True, num_columns=5
)


# In[36]:


region_bin_topics_otsu = binarize_topics(
    cistopic_obj, method='otsu',
    plot=True, num_columns=5
)


# In[37]:


binarized_cell_topic = binarize_topics(
    cistopic_obj,
    target='cell',
    method='li',
    plot=True,
    num_columns=5, nbins=100)


# In[38]:


from pycisTopic.topic_qc import compute_topic_metrics, plot_topic_qc, topic_annotation
import matplotlib.pyplot as plt
from pycisTopic.utils import fig2img


# In[39]:


topic_qc_metrics = compute_topic_metrics(cistopic_obj)


# In[40]:


fig_dict={}
fig_dict['CoherenceVSAssignments']=plot_topic_qc(topic_qc_metrics, var_x='Coherence', var_y='Log10_Assignments', var_color='Gini_index', plot=False, return_fig=True)
fig_dict['AssignmentsVSCells_in_bin']=plot_topic_qc(topic_qc_metrics, var_x='Log10_Assignments', var_y='Cells_in_binarized_topic', var_color='Gini_index', plot=False, return_fig=True)
fig_dict['CoherenceVSCells_in_bin']=plot_topic_qc(topic_qc_metrics, var_x='Coherence', var_y='Cells_in_binarized_topic', var_color='Gini_index', plot=False, return_fig=True)
fig_dict['CoherenceVSRegions_in_bin']=plot_topic_qc(topic_qc_metrics, var_x='Coherence', var_y='Regions_in_binarized_topic', var_color='Gini_index', plot=False, return_fig=True)
fig_dict['CoherenceVSMarginal_dist']=plot_topic_qc(topic_qc_metrics, var_x='Coherence', var_y='Marginal_topic_dist', var_color='Gini_index', plot=False, return_fig=True)
fig_dict['CoherenceVSGini_index']=plot_topic_qc(topic_qc_metrics, var_x='Coherence', var_y='Gini_index', var_color='Gini_index', plot=False, return_fig=True)


# In[41]:


# Plot topic stats in one figure
fig=plt.figure(figsize=(40, 43))
i = 1
for fig_ in fig_dict.keys():
    plt.subplot(2, 3, i)
    img = fig2img(fig_dict[fig_]) #Toconvert figures to png to plot together, see .utils.py. This converts the figure to png.
    plt.imshow(img)
    plt.axis('off')
    i += 1
plt.subplots_adjust(wspace=0, hspace=-0.70)
plt.show()


# In[42]:


topic_annot = topic_annotation(
    cistopic_obj,
    annot_var='Annotation',
    binarized_cell_topic=binarized_cell_topic,
    general_topic_thr = 0.2
)


# In[43]:


topic_annot


# In[44]:


topic_annot.to_csv('topic_annot.csv', index=True)


# In[45]:


pickle.dump(
    cistopic_obj,
    open(os.path.join(OUT_DIR, "cistopic_obj-annotated-topics.pkl"), "wb")
)


# ## Differentially Accessible Regions

# In[46]:


from pycisTopic.diff_features import (
    impute_accessibility,
    normalize_scores,
    find_highly_variable_features,
    find_diff_features
)
import numpy as np


# In[47]:


#runtime: 2 minutes
imputed_acc_obj = impute_accessibility(
    cistopic_obj,
    selected_cells=None,
    selected_regions=None,
    scale_factor=10**6
)


# In[48]:


normalized_imputed_acc_obj = normalize_scores(imputed_acc_obj, scale_factor=10**4)


# In[49]:


#runtime: 1 minute
variable_regions = find_highly_variable_features(
    normalized_imputed_acc_obj,
    min_disp = 0.05,
    min_mean = 0.0125,
    max_mean = 3,
    max_disp = np.inf,
    n_bins=20,
    n_top_features=None,
    plot=True
)


# In[50]:


len(variable_regions)


# In[51]:


#runtime: 3 minutes
markers_dict= find_diff_features(
    cistopic_obj,
    imputed_acc_obj,
    variable='Annotation',
    var_features=variable_regions,
    contrasts=None,
    adjpval_thr=0.05,
    log2fc_thr=np.log2(1.5),
    n_cpu=2,
    _temp_dir='/scratch/leuven/351/vsc35163/ray_spill',
    split_pattern = '-',
    ignore_reinit_error=True
)


# In[52]:


from pycisTopic.clust_vis import plot_imputed_features


# In[55]:


plot_imputed_features(
    cistopic_obj,
    reduction_name='UMAP',
    imputed_data=imputed_acc_obj,
    features=[markers_dict[x].index.tolist()[0] for x in ['D5BAFi_TE', 'D5BAFi_EPI', 'D5DMSO_TE', 'D5DMSO_EPI','D5BAFi_INT', 'D5DMSO_INT']],
    scale=False,
    num_columns=4
)


# In[56]:


print("Number of DARs found:")
print("---------------------")
for x in markers_dict:
    print(f"  {x}: {len(markers_dict[x])}")


# In[57]:


pickle.dump(
   cistopic_obj,
    open(os.path.join(OUT_DIR, "cistopic_obj_DARs.pkl"), "wb")
)


# In[58]:


pickle.dump(
   markers_dict,
    open(os.path.join(OUT_DIR, "markers_dict.pkl"), "wb")
)


# In[66]:


markers_dict["D5BAFi_EPI"].to_csv("D5BAFi_EPI-markers.csv")
markers_dict["D5DMSO_EPI"].to_csv("D5DMSO_EPI-markers.csv")
markers_dict["D5BAFi_TE"].to_csv("D5BAFi_TE-markers.csv")
markers_dict["D5DMSO_TE"].to_csv("D5DMSO_TE-markers.csv")
markers_dict["D5BAFi_INT"].to_csv("D5BAFi_INT-markers.csv")
markers_dict["D5DMSO_INT"].to_csv("D5DMSO_INT-markers.csv")


# ## Save region sets

# In[59]:


os.makedirs(os.path.join(OUT_DIR, "region_sets"), exist_ok = True)
os.makedirs(os.path.join(OUT_DIR, "region_sets", "Topics_otsu"), exist_ok = True)
os.makedirs(os.path.join(OUT_DIR, "region_sets", "Topics_top_3k"), exist_ok = True)
os.makedirs(os.path.join(OUT_DIR, "region_sets", "DARs_cell_type"), exist_ok = True)


# In[60]:


from pycisTopic.utils import region_names_to_coordinates


# In[61]:


for topic in region_bin_topics_otsu:
    region_names_to_coordinates(
        region_bin_topics_otsu[topic].index
    ).sort_values(
        ["Chromosome", "Start", "End"]
    ).to_csv(
        os.path.join(OUT_DIR, "region_sets", "Topics_otsu", f"{topic}.bed"),
        sep = "\t",
        header = False, index = False
    )


# In[62]:


for topic in region_bin_topics_top_3k:
    region_names_to_coordinates(
        region_bin_topics_top_3k[topic].index
    ).sort_values(
        ["Chromosome", "Start", "End"]
    ).to_csv(
        os.path.join(OUT_DIR, "region_sets", "Topics_top_3k", f"{topic}.bed"),
        sep = "\t",
        header = False, index = False
    )


# In[63]:


for cell_type in markers_dict:
    region_names_to_coordinates(
        markers_dict[cell_type].index
    ).sort_values(
        ["Chromosome", "Start", "End"]
    ).to_csv(
        os.path.join(OUT_DIR, "region_sets", "DARs_cell_type", f"{cell_type}.bed"),
        sep = "\t",
        header = False, index = False
    )


# ## Gene activity

# In[67]:


import pyranges as pr
from pycisTopic.gene_activity import get_gene_activity


# In[68]:


chromsizes = pd.read_table(os.path.join(OUT_DIR, "QC", "hg38.chrom_sizes_and_alias.tsv"))
chromsizes


# In[69]:


chromsizes.rename({"# ucsc": "Chromosome", "length": "End"}, axis = 1, inplace = True)
chromsizes["Start"] = 0
chromsizes = pr.PyRanges(chromsizes[["Chromosome", "Start", "End"]])


# In[70]:


chromsizes


# In[71]:


pr_annotation = pd.read_table(
        os.path.join(OUT_DIR, "QC", "tss.bed")
    ).rename(
        {"Name": "Gene", "# Chromosome": "Chromosome"}, axis = 1)
pr_annotation["Transcription_Start_Site"] = pr_annotation["Start"]
pr_annotation = pr.PyRanges(pr_annotation)
pr_annotation


# In[72]:


#runtime: 5 min
gene_act, weigths = get_gene_activity(
    imputed_acc_obj,
    pr_annotation,
    chromsizes,
    use_gene_boundaries=True, # Whether to use the whole search space or stop when encountering another gene
    upstream=[1000, 100000], # Search space upstream. The minimum means that even if there is a gene right next to it
                             # these bp will be taken (1kbp here)
    downstream=[1000,100000], # Search space downstream
    distance_weight=True, # Whether to add a distance weight (an exponential function, the weight will decrease with distance)
    decay_rate=1, # Exponent for the distance exponential funciton (the higher the faster will be the decrease)
    extend_gene_body_upstream=10000, # Number of bp upstream immune to the distance weight (their value will be maximum for
                          #this weight)
    extend_gene_body_downstream=500, # Number of bp downstream immune to the distance weight
    gene_size_weight=False, # Whether to add a weights based on the length of the gene
    gene_size_scale_factor='median', # Dividend to calculate the gene size weigth. Default is the median value of all genes
                          #in the genome
    remove_promoters=False, # Whether to remove promoters when computing gene activity scores
    average_scores=True, # Whether to divide by the total number of region assigned to a gene when calculating the gene
                          #activity score
    scale_factor=1, # Value to multiply for the final gene activity matrix
    extend_tss=[10,10], # Space to consider a promoter
    gini_weight = True, # Whether to add a gini index weigth. The more unique the region is, the higher this weight will be
    return_weights= True, # Whether to return the final weights
    project='Gene_activity') # Project name for the gene activity object


# In[73]:


pickle.dump(
   gene_act,
    open("/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/gene_act_dict.pkl", "wb")
)


# In[74]:


#runtime: 2 minutes
DAG_markers_dict= find_diff_features(
    cistopic_obj,
    gene_act,
    variable='Annotation',
    var_features=None,
    contrasts=None,
    adjpval_thr=0.05,
    log2fc_thr=np.log2(1.5),
    n_cpu=5,
    _temp_dir='/scratch/leuven/351/vsc35163/ray_spill',
    split_pattern = '-')


# In[75]:


plot_imputed_features(
    cistopic_obj,
    reduction_name='UMAP',
    imputed_data=gene_act,
    features=['GATA3'], 
    scale=True,
    num_columns=1,
    #save='GATA3gene-activity.pdf'
)
plot_imputed_features(
    cistopic_obj,
    reduction_name='UMAP',
    imputed_data=gene_act,
    features=['GATA2'], 
    scale=True,
    num_columns=1,
   # save='GATA2gene-activity.pdf'
)
plot_imputed_features(
    cistopic_obj,
    reduction_name='UMAP',
    imputed_data=gene_act,
    features=['NANOG'], 
    scale=True,
    num_columns=1,
   # save='NANOGgene-activity.pdf'
)


# In[76]:


plot_imputed_features(
    cistopic_obj,
    reduction_name='UMAP',
    imputed_data=gene_act,
    features=['GATA3'], 
    scale=True,
    num_columns=1,
    save='GATA3gene-activity.pdf'
)
plot_imputed_features(
    cistopic_obj,
    reduction_name='UMAP',
    imputed_data=gene_act,
    features=['NANOG'], 
    scale=True,
    num_columns=1,
    save='NANOGgene-activity.pdf'
)
plot_imputed_features(
    cistopic_obj,
    reduction_name='UMAP',
    imputed_data=gene_act,
    features=['TEAD1'], 
    scale=True,
    num_columns=1,
    save='TEAD1gene-activity.pdf'
)
plot_imputed_features(
    cistopic_obj,
    reduction_name='UMAP',
    imputed_data=gene_act,
    features=['GAPDH'], 
    scale=True,
    num_columns=1,
    save='GAPDHgene-activity.pdf'
)


# In[77]:


print("Number of DAGs found:")
print("---------------------")
for x in markers_dict:
    print(f"  {x}: {len(DAG_markers_dict[x])}")


# In[78]:


pickle.dump(
    cistopic_obj,
    open(os.path.join(OUT_DIR, "cistopic_obj_GeneActivity.pkl"), "wb")
)


# In[79]:


pickle.dump(
   DAG_markers_dict,
    open(os.path.join(OUT_DIR, "DAG_markers_dict.pkl"), "wb")
)


# ## Label transfer (optional)

# In[263]:


# Load cistopic_obj
with open("/staging/leuven/stg_00041/Sam/MO3-analysis/SCENICplus/D5/outs/cistopic_obj_GeneActivity.pkl", "rb") as f:
    cistopic_obj = pickle.load(f)
    


# In[264]:


cistopic_obj.cell_data


# In[265]:


cistopic_obj.cell_data = cistopic_obj.cell_data.dropna()
cistopic_obj.cell_data


# In[296]:


cistopic_obj.cell_data.index = cistopic_obj.cell_data['barcode']
cistopic_obj.cell_data.index.name=None
cistopic_obj.cell_data


# In[295]:


cistopic_obj.cell_data.index.values.tolist()[:5]


# In[297]:


cistopic_obj.cell_names = cistopic_obj.cell_data.index.values.tolist()
cistopic_obj.cell_names[:5]


# In[287]:


from pycisTopic.label_transfer import label_transfer 


# In[288]:


import scanpy as sc
rna_anndata = sc.read_h5ad(
   '/staging/leuven/stg_00041/Sam/MO3-analysis/SCENICplus/D5/AnnotationD5MO.h5ad'
).raw.to_adata()
atac_anndata = sc.AnnData(gene_act.mtx.T, obs = pd.DataFrame(index = gene_act.cell_names), var = pd.DataFrame(index = gene_act.feature_names))


# In[289]:


atac_anndata.obs["sample_id"] = "D5MO"
rna_anndata.obs["sample_id"] = "D5MO"


# In[290]:


label_dict = label_transfer(
    rna_anndata,
    atac_anndata,
    labels_to_transfer = ['Annotation'],
    variable_genes = True,
    methods = ['ingest', 'harmony', 'bbknn', 'scanorama', 'cca'],
    return_label_weights = False,
    _temp_dir= '/scratch/leuven/351/vsc35163/ray_spill/'
)


# In[291]:


label_dict_x=[label_dict[key] for key in label_dict.keys()]
label_pd = pd.concat(label_dict_x, axis=1, sort=False)
label_pd.index = cistopic_obj.cell_names
label_pd.columns = ['pycisTopic_' + x for x in label_pd.columns]
cistopic_obj.add_cell_data(label_pd, split_pattern = '-')


# In[292]:


plot_metadata(
    cistopic_obj,
    reduction_name='UMAP',
    variables=['Annotation'] + label_pd.columns.to_list(),
    remove_nan=True,
    seed=555,
    num_columns=3)


# In[ ]:


import seaborn as sns
fig, axs = plt.subplots(ncols = 3, nrows = 2, figsize = (3 * 5, 2 * 5))
for method, ax in zip(label_pd.columns.to_list(), axs.ravel()):
    conf_mat = pd.crosstab(cistopic_obj.cell_data["Annotation"], cistopic_obj.cell_data[method])
    conf_mat = conf_mat / conf_mat.sum()
    sns.heatmap(conf_mat.loc[conf_mat.columns], ax = ax)
fig.tight_layout()
fig.show()


# # PyCisTarget: find enriched motifs (on the server)
#cd /staging/leuven/stg_00041/Sam/MO3-analysis
#conda activate scenicplus
#git clone https://github.com/aertslab/create_cisTarget_databases
#wget https://resources.aertslab.org/cistarget/programs/cbust
#chmod a+x cbust
#mkdir -p aertslab_motif_colleciton
#wget -O aertslab_motif_colleciton/v10nr_clust_public.zip https://resources.aertslab.org/cistarget/motif_collections/v10nr_clust_public/v10nr_clust_public.zip
#cd aertslab_motif_colleciton','unzip -q v10nr_clust_public.zip
#cd ..
#ls aertslab_motif_colleciton/v10nr_clust_public/snapshots/
#ls -l aertslab_motif_colleciton/v10nr_clust_public/singletons | head
#cat aertslab_motif_colleciton/v10nr_clust_public/singletons/bergman__Adf1.cb#cd /data/leuven/351/vsc35163/miniconda3/envs/scenicplus/bin
#wget https://resources.aertslab.org/cistarget/programs/cbust
#chmod a+x cbust

#conda activate scenicplus
#conda install -c conda-forge python-flatbuffers

## run this on ther server: runtime: 1 min
module load cluster/wice/bigmem
module load BEDTools/2.30.0-GCC-10.3.0

REGION_BED="/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/consensus_peak_calling/consensus_regions.bed"
#cd /staging/leuven/stg_00041/genomes 
#wget --timestamping 'ftp://hgdownload.cse.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz' -O hg38.fa.gz
#gunzip hg38.fa.gz

cd /staging/leuven/stg_00041/Sam/MO3-analysis/RUN4

GENOME_FASTA="/staging/leuven/stg_00041/genomes/hg38.fa"

#cd /staging/leuven/stg_00041/genomes
#wget --timestamping 'ftp://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.chrom.sizes' -O hg38.chrom.sizes
cd /staging/leuven/stg_00041/Sam/MO3-analysis/RUN4
CHROMSIZES="/staging/leuven/stg_00041/genomes/hg38.chrom.sizes"
DATABASE_PREFIX="D5_MO3_withmask2"
SCRIPT_DIR="/staging/leuven/stg_00041/Sam/MO3-analysis/create_cisTarget_databases"

${SCRIPT_DIR}/create_fasta_with_padded_bg_from_bed.sh ${GENOME_FASTA} ${CHROMSIZES} ${REGION_BED} hg38.D5_MO3_withmask2.fa 1000 yes

ls aertslab_motif_colleciton/v10nr_clust_public/singletons > motifs.txt
# ## run this as slurm script: runtime: 7h
#!/bin/bash
#SBATCH --cluster=wice
#SBATCH --job-name="CreateCisTargetDatabase"
#SBATCH -A lpasquelab
#SBATCH --time=24:00:00
#SBATCH -N 1
#SBATCH --ntasks-per-node=72
#SBATCH --mem-per-cpu=3400M
#SBATCH --output=%x-%j.log
#SBATCH --get-user-env


#################################

cd /staging/leuven/stg_00041/Sam/MO3-analysis/RUN4

module --force purge
source /user/leuven/351/vsc35163/.bashrc
source $VSC_DATA/miniconda3/etc/profile.d/conda.sh
source activate scenicplus

REGION_BED="/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/outs/consensus_peak_calling/consensus_regions.bed"
GENOME_FASTA="/staging/leuven/stg_00041/genomes/hg38.fa"
CHROMSIZES="/staging/leuven/stg_00041/genomes/hg38.chrom.sizes"
DATABASE_PREFIX="D5_MO3_withmask2"
SCRIPT_DIR="/staging/leuven/stg_00041/Sam/MO3-analysis/create_cisTarget_databases"

OUT_DIR=""${PWD}""
CBDIR="/staging/leuven/stg_00041/Sam/MO3-analysis/aertslab_motif_colleciton/v10nr_clust_public/singletons"
FASTA_FILE="${OUT_DIR}/hg38.D5_MO3_withmask2.fa"
MOTIF_LIST="/staging/leuven/stg_00041/Sam/MO3-analysis/motifs.txt"

"${SCRIPT_DIR}/create_cistarget_motif_databases.py" \
    -f ${FASTA_FILE} \
    -M ${CBDIR} \
    -m ${MOTIF_LIST} \
    -o ${OUT_DIR}/${DATABASE_PREFIX} \
    --bgpadding 1000 \
    -t 20


echo 'Joepie, ik ben klaar'
# # SCENIC PLUS

# ## prep

# In[80]:


import os
os.chdir("/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5")


# In[4]:


with open("/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/cistopic_obj_GeneActivity.pkl", "rb") as f:
    cistopic_obj = pickle.load(f)
cistopic_obj.cell_data


# In[7]:


pd.crosstab(cistopic_obj.cell_data.sample_id, cistopic_obj.cell_data["pycisTopic_leiden_10_0.1"])


# In[89]:


get_ipython().system('scenicplus')


# In[ ]:


adata.raw = adata


# In[ ]:


sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)


# In[90]:


get_ipython().system('mkdir -p scplus_pipeline')


# In[91]:


get_ipython().system('scenicplus init_snakemake --out_dir scplus_pipeline')


# In[92]:


get_ipython().system('tree scplus_pipeline/')


# In[93]:


get_ipython().system('mkdir -p outs')
get_ipython().system('mkdir -p tmp')


# ## change config.yaml file
input_data:
  cisTopic_obj_fname: "/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/cistopic_obj_GeneActivity.pkl"
  GEX_anndata_fname: "/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/adatas/SCENICplusD5MO.h5ad"
  region_set_folder: "/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/region_sets"
  ctx_db_fname: "/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/D5_MO3_withmask2.regions_vs_motifs.rankings.feather"
  dem_db_fname: "/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/D5_MO3_withmask2.regions_vs_motifs.scores.feather"
  path_to_motif_annotations: "/staging/leuven/stg_00041/Sam/MO3-analysis/aertslab_motif_colleciton/v10nr_clust_public/snapshots/motifs-v10-nr.hgnc-m0.00001-o0.0.tbl"

output_data:
  # output for prepare_GEX_ACC .h5mu
  combined_GEX_ACC_mudata: "/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/SCENICplus-outs/ACC_GEX.h5mu"
  # output for motif enrichment results .hdf5
  dem_result_fname: "/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/SCENICplus-outs/dem_results.hdf5"
  ctx_result_fname: "/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/SCENICplus-outs/ctx_results.hdf5"
  # output html for motif enrichment results .html
  output_fname_dem_html: "/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/SCENICplus-outs/dem_results.html"
  output_fname_ctx_html: "/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/SCENICplus-outs/ctx_results.html"
  # output for prepare_menr .h5ad
  cistromes_direct: "/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/SCENICplus-outs/cistromes_direct.h5ad"
  cistromes_extended: "/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/SCENICplus-outs/cistromes_extended.h5ad"
  # output tf names .txt
  tf_names: "/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/SCENICplus-outs/tf_names.txt"
  # output for download_genome_annotations .tsv
  genome_annotation: "/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/SCENICplus-outs/genome_annotation.tsv"
  chromsizes: "/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/SCENICplus-outs/chromsizes.tsv"
  # output for search_space .tsb
  search_space: "/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/SCENICplus-outs/search_space.tsv"
  # output tf_to_gene .tsv
  tf_to_gene_adjacencies: "/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/SCENICplus-outs/tf_to_gene_adj.tsv"
  # output region_to_gene .tsv
  region_to_gene_adjacencies: "/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/SCENICplus-outs/region_to_gene_adj.tsv"
  # output eGRN .tsv
  eRegulons_direct: "/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/SCENICplus-outs/eRegulon_direct.tsv"
  eRegulons_extended: "/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/SCENICplus-outs/eRegulons_extended.tsv"
  # output AUCell .h5mu
  AUCell_direct: "/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/SCENICplus-outs/AUCell_direct.h5mu"
  AUCell_extended: "/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/SCENICplus-outs/AUCell_extended.h5mu"
  # output scplus mudata .h5mu
  scplus_mdata: "/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/SCENICplus-outs/scplusmdata.h5mu"

params_general:
  temp_dir: "/scratch/leuven/351/vsc35163/"
  n_cpu: 40
  seed: 666

params_data_preparation:
  # Params for prepare_GEX_ACC
  bc_transform_func: "\"lambda x: f'{x}'\""
  is_multiome: True
  key_to_group_by: ""
  nr_cells_per_metacells: 10
  # Params for prepare_menr
  direct_annotation: "Direct_annot"
  extended_annotation: "Orthology_annot"
  # Params for download_genome_annotations
  species: "hsapiens"
  biomart_host: "http://www.ensembl.org"
  # Params for search_space
  search_space_upstream: "1000 150000"
  search_space_downstream: "1000 150000"
  search_space_extend_tss: "10 10"

params_motif_enrichment:
  species: "homo_sapiens"
  annotation_version: "v10nr_clust"
  motif_similarity_fdr: 0.001
  orthologous_identity_threshold: 0.0
  annotations_to_use: "Direct_annot Orthology_annot"
  fraction_overlap_w_dem_database: 0.4
  dem_max_bg_regions: 500
  dem_balance_number_of_promoters: True
  dem_promoter_space: 1_000
  dem_adj_pval_thr: 0.05
  dem_log2fc_thr: 1.0
  dem_mean_fg_thr: 0.0
  dem_motif_hit_thr: 3.0
  fraction_overlap_w_ctx_database: 0.4
  ctx_auc_threshold: 0.005
  ctx_nes_threshold: 3.0
  ctx_rank_threshold: 0.05




params_inference:
  # Params for tf_to_gene
  tf_to_gene_importance_method: "GBM"
  # Params regions_to_gene
  region_to_gene_importance_method: "GBM"
  region_to_gene_correlation_method: "SR"
  # Params for eGRN inference
  order_regions_to_genes_by: "importance"
  order_TFs_to_genes_by: "importance"
  gsea_n_perm: 1000
  quantile_thresholds_region_to_gene: "0.85 0.90 0.95"
  top_n_regionTogenes_per_gene: "5 10 15"
  top_n_regionTogenes_per_region: ""
  min_regions_per_gene: 0
  rho_threshold: 0.05
  min_target_genes: 10
# In[94]:


get_ipython().system('tree /staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/region_sets')


# In[97]:


get_ipython().system('cat /staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/scplus_pipeline/Snakemake/config/config.yaml')


# ## run this as a slurm script (runtime: 2h)
#!/bin/bash
#SBATCH --cluster=wice
#SBATCH --job-name="RunSCENICplus"
#SBATCH -A lpasquelab
#SBATCH --time=24:00:00
#SBATCH -N 1
#SBATCH --ntasks-per-node=72
#SBATCH --mem-per-cpu=3400M
#SBATCH --output=%x-%j.log
#SBATCH --get-user-env


#################################

cd /staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/scplus_pipeline/Snakemake/
source $VSC_DATA/miniconda3/etc/profile.d/conda.sh
conda activate scenicplus
snakemake --cores 20 

echo 'Joepie, ik ben klaar'
# ## Main outputs

# In[2]:


os.getcwd()


# In[8]:


import mudata
scplus_mdata = mudata.read("/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/SCENICplus-outs/1/scplusmdata.h5mu")


# In[11]:


scplus_mdata.obsm["direct_gene_based_AUC"]


# In[7]:


gene_auc = scplus_mdata.obsm["direct_gene_based_AUC"]
#print(gene_auc.shape)   # (n_cells, n_regulons)
#print(gene_auc[:5, :5]) # see first few values


# In[12]:


scplus_mdata.uns["direct_e_regulon_metadata"]


# In[18]:


scplus_mdata.uns["extended_e_regulon_metadata"]


# ## Downstream analysis

# ### eRegulon Dimensionality Reduction

# In[32]:


import scanpy as sc
import anndata
eRegulon_gene_AUC = anndata.concat(
    [scplus_mdata["direct_gene_based_AUC"],
     scplus_mdata["extended_gene_based_AUC"]
    ],
    axis = 1,
)


# In[33]:


eRegulon_gene_AUC.obs = scplus_mdata.obs.loc[eRegulon_gene_AUC.obs_names]


# In[34]:


eRegulon_gene_AUC.obs


# In[19]:


eRegulon_gene_AUC.obs.to_csv('ScenicPlusCells.csv', index=True)


# In[16]:


eRegulon_gene_AUC


# In[17]:


pd.crosstab(eRegulon_gene_AUC.obs["scRNA_counts:sample_id"], eRegulon_gene_AUC.obs["scRNA_counts:Annotation"])


# In[18]:


sc.pp.neighbors(eRegulon_gene_AUC, use_rep = "X")


# In[10]:


sc.tl.umap(eRegulon_gene_AUC)


# In[11]:


sc.pl.umap(eRegulon_gene_AUC, color = "scRNA_counts:sample_id", 
           #save='SPsampleUMAP.pdf'
          )


# ### eRegulon specificity score

# In[12]:


from scenicplus.RSS import (regulon_specificity_scores, plot_rss)


# In[13]:


rss = regulon_specificity_scores(
    scplus_mudata = scplus_mdata,
    variable = "scRNA_counts:Annotation",
    modalities = ["direct_gene_based_AUC",
                  #"extended_gene_based_AUC"
                 ]
)


# In[14]:


scplus_mdata


# In[129]:


rss.to_csv('rss-dir-ex.csv')


# In[15]:


plot_rss(
    data_matrix = rss,
    top_n = 10,
    num_columns = 3,
    fontsize=5,
    #save='Regulon-specificity-score-direct.pdf'
)


# In[131]:


SIDrss = regulon_specificity_scores(
    scplus_mudata = scplus_mdata,
    variable = "scRNA_counts:sample_id",
    modalities = ["direct_gene_based_AUC",
                  "extended_gene_based_AUC"
                 ]
)


# In[132]:


plot_rss(
    data_matrix = SIDrss,
    top_n = 5,
    num_columns = 2,
    fontsize=10,
    save='Regulon-specificity-scoreSID2-dir-ex.pdf'
)


# ### Plot eRegulon enrichment scores

# In[133]:


set([x for xs in [rss.loc[ct].sort_values()[0:2].index for ct in rss.index] for x in xs ])


# In[134]:


sc.pl.umap(eRegulon_gene_AUC, color =list(rss.columns),
           save='UMAP-eregulons-dir-ex.pdf'
          )


# In[64]:


list(rss.columns)


# In[ ]:





# ### Heatmap Dotplot

# In[16]:


from scenicplus.plotting.dotplot import heatmap_dotplot


# In[17]:


heatmap_dotplot(
    scplus_mudata = scplus_mdata,
    color_modality = "direct_gene_based_AUC",
    size_modality = "direct_region_based_AUC",
    group_variable = "scRNA_counts:Annotation",
    eRegulon_metadata_key = "direct_e_regulon_metadata",
    color_feature_key = "Gene_signature_name",
    size_feature_key = "Region_signature_name",
    feature_name_key = "eRegulon_name",
    sort_data_by = "direct_gene_based_AUC",
    orientation = "horizontal",
    figsize = (16, 5),
    #save='eregulonheatmap.pdf'
)

#heatmap_dotplot(
#    scplus_mudata = scplus_mdata,
#    color_modality = "extended_gene_based_AUC",
#    size_modality = "extended_region_based_AUC",
#    group_variable = "scRNA_counts:Annotation",
#    eRegulon_metadata_key = "extended_e_regulon_metadata",
#    color_feature_key = "Gene_signature_name",
#    size_feature_key = "Region_signature_name",
#    feature_name_key = "eRegulon_name",
#    sort_data_by = "extended_gene_based_AUC",
#    orientation = "horizontal",
#    figsize = (16, 5),
#   # save='eregulonheatmap.pdf'
#)


# In[26]:


from scenicplus.eregulon_enrichment import binarize_AUC
binarize_AUC(scplus_obj=scplus_mdata)


# In[ ]:





# In[99]:


gene_auc = scplus_mdata.obsm["scATAC_counts"]
print(gene_auc.shape)   # (n_cells, n_regulons)


# In[93]:


scplus_mdata.obsm['direct_gene_based_AUC']


# ### Multiomics
# https://scenicplus.readthedocs.io/en/stable/pbmc_multiome_tutorial.html#Tutorial:-10x-multiome-pbmc

# In[ ]:





# In[67]:


adata=sc.read_h5ad('/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/adatas/SCENICplusD5MO.h5ad')
#adata.uns['log1p']["base"] = None


# In[68]:


adata


# In[69]:


with open("/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/gene_act_dict.pkl", "rb") as f:
    gene_act = pickle.load(f)


# In[70]:


# Extract gene activity scores from cistopic object
gene_activity = gene_act # Adjust if different
gene_activity


# In[71]:


# Convert to DataFrame if needed
if not isinstance(gene_activity, pd.DataFrame):
    gene_activity = pd.DataFrame(gene_activity.mtx.transpose(), index=gene_activity.cell_names, columns=gene_activity.feature_names)


# In[72]:


gene_activity


# In[73]:


accessibility_scores = gene_activity.reindex(index=adata.obs_names, columns=adata.var_names)
accessibility_scores


# In[88]:


bw_paths = {
    'D5DMSO_INT':'/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/consensus_peak_calling/pseudobulk_bw_files/D5DMSO_UK.bw',
    'D5BAFi_INT':'/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/consensus_peak_calling/pseudobulk_bw_files/D5DMSO_UK.bw',
    'D5DMSO_TE':'/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/consensus_peak_calling/pseudobulk_bw_files/D5DMSO_TE.bw',
    'D5BAFi_TE':'/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/consensus_peak_calling/pseudobulk_bw_files/D5BAFi_TE.bw',
    'D5DMSO_EPI':'/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/consensus_peak_calling/pseudobulk_bw_files/D5DMSO_EPI.bw',
    'D5BAFi_EPI':'/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/consensus_peak_calling/pseudobulk_bw_files/D5BAFi_EPI.bw'
}


# In[102]:


from scenicplus.plotting.coverageplot import coverage_plot
coverage_plot(scplus_mdata, 
              bw_dict=bw_paths,
              region ='chr3:128476219-128509691',
             )


# In[101]:


scplus_mdata.obs


# ### REST

# In[6]:


adata=sc.read_h5ad('/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/adatas/SCENICplusD5MO.h5ad')


# In[232]:


sc.pl.rank_genes_groups_dotplot(adata, n_genes=10, standard_scale='var')


# ## SCENIC PLUS ITERATIONS

# In[4]:


import scanpy as sc
import pandas as pd
import os
import anndata
import pickle
import pycisTopic
import mudata
import scanpy as sc
import anndata
from scenicplus.RSS import (regulon_specificity_scores, plot_rss)
from scenicplus.plotting.dotplot import heatmap_dotplot
os.chdir("/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4")
os.getcwd()


# In[2]:


#scplus_mdata1 = mudata.read("/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/SCENICplus-outs/1/scplusmdata.h5mu")
#scplus_mdata2 = mudata.read("/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/SCENICplus-outs/2/scplusmdata2.h5mu")
#scplus_mdata3 = mudata.read("/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/SCENICplus-outs/3/scplusmdata3.h5mu")
#scplus_mdata4 = mudata.read("/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/SCENICplus-outs/4/scplusmdata4.h5mu")
#scplus_mdata5 = mudata.read("/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/SCENICplus-outs/5/scplusmdata5.h5mu")
scplus_mdata6 = mudata.read("/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/SCENICplus-outs/6/scplusmdata6.h5mu")
scplus_mdata7 = mudata.read("/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/SCENICplus-outs/7/scplusmdata7.h5mu")
scplus_mdata8 = mudata.read("/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/SCENICplus-outs/8/scplusmdata8.h5mu")
scplus_mdata9 = mudata.read("/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/SCENICplus-outs/9/scplusmdata9.h5mu")
scplus_mdata10 = mudata.read("/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/SCENICplus/D5/outs/SCENICplus-outs/10/scplusmdata10.h5mu")


# In[3]:


#scplus_mdata1.uns["direct_e_regulon_metadata"]
#scplus_mdata1.uns["extended_e_regulon_metadata"]

#scplus_mdata2.uns["direct_e_regulon_metadata"]
#scplus_mdata2.uns["extended_e_regulon_metadata"]

#scplus_mdata3.uns["direct_e_regulon_metadata"]
#scplus_mdata3.uns["extended_e_regulon_metadata"]

#scplus_mdata4.uns["direct_e_regulon_metadata"]
#scplus_mdata4.uns["extended_e_regulon_metadata"]

#scplus_mdata5.uns["direct_e_regulon_metadata"]
#scplus_mdata5.uns["extended_e_regulon_metadata"]

scplus_mdata6.uns["direct_e_regulon_metadata"]
scplus_mdata6.uns["extended_e_regulon_metadata"]

#scplus_mdata7.uns["direct_e_regulon_metadata"]
#scplus_mdata7.uns["extended_e_regulon_metadata"]

#scplus_mdata8.uns["direct_e_regulon_metadata"]
#scplus_mdata8.uns["extended_e_regulon_metadata"]

#scplus_mdata9.uns["direct_e_regulon_metadata"]
#scplus_mdata9.uns["extended_e_regulon_metadata"]

#scplus_mdata10.uns["direct_e_regulon_metadata"]
#scplus_mdata10.uns["extended_e_regulon_metadata"]


# In[4]:


#eRegulon_gene_AUC1 = anndata.concat([scplus_mdata1["direct_gene_based_AUC"],scplus_mdata1["extended_gene_based_AUC"]],axis = 1,)
#eRegulon_gene_AUC2 = anndata.concat([scplus_mdata2["direct_gene_based_AUC"],scplus_mdata2["extended_gene_based_AUC"]],axis = 1,)
#eRegulon_gene_AUC3 = anndata.concat([scplus_mdata3["direct_gene_based_AUC"],scplus_mdata3["extended_gene_based_AUC"]],axis = 1,)
#eRegulon_gene_AUC4 = anndata.concat([scplus_mdata4["direct_gene_based_AUC"],scplus_mdata4["extended_gene_based_AUC"]],axis = 1,)
#eRegulon_gene_AUC5 = anndata.concat([scplus_mdata5["direct_gene_based_AUC"],scplus_mdata5["extended_gene_based_AUC"]],axis = 1,)
eRegulon_gene_AUC6 = anndata.concat([scplus_mdata6["direct_gene_based_AUC"],scplus_mdata6["extended_gene_based_AUC"]],axis = 1,)
eRegulon_gene_AUC7 = anndata.concat([scplus_mdata7["direct_gene_based_AUC"],scplus_mdata7["extended_gene_based_AUC"]],axis = 1,)
eRegulon_gene_AUC8 = anndata.concat([scplus_mdata8["direct_gene_based_AUC"],scplus_mdata8["extended_gene_based_AUC"]],axis = 1,)
eRegulon_gene_AUC9 = anndata.concat([scplus_mdata9["direct_gene_based_AUC"],scplus_mdata9["extended_gene_based_AUC"]],axis = 1,)
eRegulon_gene_AUC10 = anndata.concat([scplus_mdata10["direct_gene_based_AUC"],scplus_mdata10["extended_gene_based_AUC"]],axis = 1,)


# In[5]:


#eRegulon_gene_AUC1.obs = scplus_mdata1.obs.loc[eRegulon_gene_AUC1.obs_names]
#eRegulon_gene_AUC2.obs = scplus_mdata2.obs.loc[eRegulon_gene_AUC2.obs_names]
#eRegulon_gene_AUC3.obs = scplus_mdata3.obs.loc[eRegulon_gene_AUC3.obs_names]
#eRegulon_gene_AUC4.obs = scplus_mdata4.obs.loc[eRegulon_gene_AUC4.obs_names]
#eRegulon_gene_AUC5.obs = scplus_mdata5.obs.loc[eRegulon_gene_AUC5.obs_names]
eRegulon_gene_AUC6.obs = scplus_mdata6.obs.loc[eRegulon_gene_AUC6.obs_names]
eRegulon_gene_AUC7.obs = scplus_mdata7.obs.loc[eRegulon_gene_AUC7.obs_names]
eRegulon_gene_AUC8.obs = scplus_mdata8.obs.loc[eRegulon_gene_AUC8.obs_names]
eRegulon_gene_AUC9.obs = scplus_mdata9.obs.loc[eRegulon_gene_AUC9.obs_names]
eRegulon_gene_AUC10.obs = scplus_mdata10.obs.loc[eRegulon_gene_AUC10.obs_names]


# In[6]:


#eRegulon_gene_AUC1.obs
#eRegulon_gene_AUC2.obs
#eRegulon_gene_AUC3.obs
#eRegulon_gene_AUC4.obs
#eRegulon_gene_AUC5.obs
eRegulon_gene_AUC6.obs
#eRegulon_gene_AUC7.obs
#eRegulon_gene_AUC8.obs
#eRegulon_gene_AUC9.obs
#eRegulon_gene_AUC10.obs


# In[7]:


#sc.pp.neighbors(eRegulon_gene_AUC1, use_rep = "X")
#sc.pp.neighbors(eRegulon_gene_AUC2, use_rep = "X")
#sc.pp.neighbors(eRegulon_gene_AUC3, use_rep = "X")
#sc.pp.neighbors(eRegulon_gene_AUC4, use_rep = "X")
#sc.pp.neighbors(eRegulon_gene_AUC5, use_rep = "X")
sc.pp.neighbors(eRegulon_gene_AUC6, use_rep = "X")
sc.pp.neighbors(eRegulon_gene_AUC7, use_rep = "X")
sc.pp.neighbors(eRegulon_gene_AUC8, use_rep = "X")
sc.pp.neighbors(eRegulon_gene_AUC9, use_rep = "X")
sc.pp.neighbors(eRegulon_gene_AUC10, use_rep = "X")


# In[8]:


#sc.tl.umap(eRegulon_gene_AUC1)
#sc.tl.umap(eRegulon_gene_AUC2)
#sc.tl.umap(eRegulon_gene_AUC3)
#sc.tl.umap(eRegulon_gene_AUC4)
#sc.tl.umap(eRegulon_gene_AUC5)
sc.tl.umap(eRegulon_gene_AUC6)
sc.tl.umap(eRegulon_gene_AUC7)
sc.tl.umap(eRegulon_gene_AUC8)
sc.tl.umap(eRegulon_gene_AUC9)
sc.tl.umap(eRegulon_gene_AUC10)


# In[9]:


os.chdir("/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/Iterations")
os.getcwd()

#sc.pl.umap(eRegulon_gene_AUC1, color = "scRNA_counts:sample_id", save='SPsampleUMAP1.pdf')
#sc.pl.umap(eRegulon_gene_AUC1, color = "scRNA_counts:Annotation", save='SPannotationUMAP1.pdf')

#sc.pl.umap(eRegulon_gene_AUC2, color = "scRNA_counts:sample_id", save='SPsampleUMAP2.pdf')
#sc.pl.umap(eRegulon_gene_AUC2, color = "scRNA_counts:Annotation", save='SPannotationUMAP2.pdf')

#sc.pl.umap(eRegulon_gene_AUC3, color = "scRNA_counts:sample_id", save='SPsampleUMAP3.pdf')
#sc.pl.umap(eRegulon_gene_AUC3, color = "scRNA_counts:Annotation", save='SPannotationUMAP3.pdf')

#sc.pl.umap(eRegulon_gene_AUC4, color = "scRNA_counts:sample_id", save='SPsampleUMAP4.pdf')
#sc.pl.umap(eRegulon_gene_AUC4, color = "scRNA_counts:Annotation", save='SPannotationUMAP4.pdf')

#sc.pl.umap(eRegulon_gene_AUC5, color = "scRNA_counts:sample_id", save='SPsampleUMAP5.pdf')
#sc.pl.umap(eRegulon_gene_AUC5, color = "scRNA_counts:Annotation", save='SPannotationUMAP5.pdf')

sc.pl.umap(eRegulon_gene_AUC6, color = "scRNA_counts:sample_id", save='SPsampleUMAP6.pdf')
sc.pl.umap(eRegulon_gene_AUC6, color = "scRNA_counts:Annotation", save='SPannotationUMAP6.pdf')

sc.pl.umap(eRegulon_gene_AUC7, color = "scRNA_counts:sample_id", save='SPsampleUMAP7.pdf')
sc.pl.umap(eRegulon_gene_AUC7, color = "scRNA_counts:Annotation", save='SPannotationUMAP7.pdf')

sc.pl.umap(eRegulon_gene_AUC8, color = "scRNA_counts:sample_id", save='SPsampleUMAP8.pdf')
sc.pl.umap(eRegulon_gene_AUC8, color = "scRNA_counts:Annotation", save='SPannotationUMAP8.pdf')

sc.pl.umap(eRegulon_gene_AUC9, color = "scRNA_counts:sample_id", save='SPsampleUMAP9.pdf')
sc.pl.umap(eRegulon_gene_AUC9, color = "scRNA_counts:Annotation", save='SPannotationUMAP9.pdf')

sc.pl.umap(eRegulon_gene_AUC10, color = "scRNA_counts:sample_id", save='SPsampleUMAP10.pdf')
sc.pl.umap(eRegulon_gene_AUC10, color = "scRNA_counts:Annotation", save='SPannotationUMAP10.pdf')

os.chdir("/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4")
os.getcwd()


# In[11]:


#rss1 = regulon_specificity_scores(scplus_mudata = scplus_mdata1, variable = "scRNA_counts:Annotation", modalities = ["direct_gene_based_AUC"])
#rss2 = regulon_specificity_scores(scplus_mudata = scplus_mdata2, variable = "scRNA_counts:Annotation", modalities = ["direct_gene_based_AUC"])
#rss3 = regulon_specificity_scores(scplus_mudata = scplus_mdata3, variable = "scRNA_counts:Annotation", modalities = ["direct_gene_based_AUC"])
#rss4 = regulon_specificity_scores(scplus_mudata = scplus_mdata4, variable = "scRNA_counts:Annotation", modalities = ["direct_gene_based_AUC"])
#rss5 = regulon_specificity_scores(scplus_mudata = scplus_mdata5, variable = "scRNA_counts:Annotation", modalities = ["direct_gene_based_AUC"])
rss6 = regulon_specificity_scores(scplus_mudata = scplus_mdata6, variable = "scRNA_counts:Annotation", modalities = ["direct_gene_based_AUC"])
rss7 = regulon_specificity_scores(scplus_mudata = scplus_mdata7, variable = "scRNA_counts:Annotation", modalities = ["direct_gene_based_AUC"])
rss8 = regulon_specificity_scores(scplus_mudata = scplus_mdata8, variable = "scRNA_counts:Annotation", modalities = ["direct_gene_based_AUC"])
rss9 = regulon_specificity_scores(scplus_mudata = scplus_mdata9, variable = "scRNA_counts:Annotation", modalities = ["direct_gene_based_AUC"])
rss10 = regulon_specificity_scores(scplus_mudata = scplus_mdata10, variable = "scRNA_counts:Annotation", modalities = ["direct_gene_based_AUC"])


# In[12]:


os.chdir("/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/Iterations")
os.getcwd()
#rss1.to_csv('rss1-dir.csv')
#rss2.to_csv('rss2-dir.csv')
#rss3.to_csv('rss3-dir.csv')
#rss4.to_csv('rss4-dir.csv')
#rss5.to_csv('rss5-dir.csv')
rss6.to_csv('rss6-dir.csv')
rss7.to_csv('rss7-dir.csv')
rss8.to_csv('rss8-dir.csv')
rss9.to_csv('rss9-dir.csv')
rss10.to_csv('rss10-dir.csv')
os.chdir("/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4")
os.getcwd()


# In[13]:


os.chdir("/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/Iterations")
os.getcwd()
#plot_rss(data_matrix = rss1, top_n = 10, num_columns = 3, fontsize=5, save='Regulon-specificity-score-direct1.pdf')
#plot_rss(data_matrix = rss2, top_n = 10, num_columns = 3, fontsize=5, save='Regulon-specificity-score-direct2.pdf')
#plot_rss(data_matrix = rss3, top_n = 10, num_columns = 3, fontsize=5, save='Regulon-specificity-score-direct3.pdf')
#plot_rss(data_matrix = rss4, top_n = 10, num_columns = 3, fontsize=5, save='Regulon-specificity-score-direct4.pdf')
#plot_rss(data_matrix = rss5, top_n = 10, num_columns = 3, fontsize=5, save='Regulon-specificity-score-direct5.pdf')
plot_rss(data_matrix = rss6, top_n = 10, num_columns = 3, fontsize=5, save='Regulon-specificity-score-direct6.pdf')
plot_rss(data_matrix = rss7, top_n = 10, num_columns = 3, fontsize=5, save='Regulon-specificity-score-direct7.pdf')
plot_rss(data_matrix = rss8, top_n = 10, num_columns = 3, fontsize=5, save='Regulon-specificity-score-direct8.pdf')
plot_rss(data_matrix = rss9, top_n = 10, num_columns = 3, fontsize=5, save='Regulon-specificity-score-direct9.pdf')
plot_rss(data_matrix = rss10, top_n = 10, num_columns = 3, fontsize=5, save='Regulon-specificity-score-direct10.pdf')
os.chdir("/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4")
os.getcwd()


# In[14]:


#set([x for xs in [rss1.loc[ct].sort_values()[0:2].index for ct in rss1.index] for x in xs ])
#set([x for xs in [rss2.loc[ct].sort_values()[0:2].index for ct in rss2.index] for x in xs ])
#set([x for xs in [rss3.loc[ct].sort_values()[0:2].index for ct in rss3.index] for x in xs ])
#set([x for xs in [rss4.loc[ct].sort_values()[0:2].index for ct in rss4.index] for x in xs ])
#set([x for xs in [rss5.loc[ct].sort_values()[0:2].index for ct in rss5.index] for x in xs ])
set([x for xs in [rss6.loc[ct].sort_values()[0:2].index for ct in rss6.index] for x in xs ])
set([x for xs in [rss7.loc[ct].sort_values()[0:2].index for ct in rss7.index] for x in xs ])
set([x for xs in [rss8.loc[ct].sort_values()[0:2].index for ct in rss8.index] for x in xs ])
set([x for xs in [rss9.loc[ct].sort_values()[0:2].index for ct in rss9.index] for x in xs ])
set([x for xs in [rss10.loc[ct].sort_values()[0:2].index for ct in rss10.index] for x in xs ])


# In[15]:


os.chdir("/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/Iterations")
os.getcwd()
#sc.pl.umap(eRegulon_gene_AUC1, color =list(rss1.columns), save='UMAP-eregulons-dir-ex1.pdf')
#sc.pl.umap(eRegulon_gene_AUC2, color =list(rss2.columns), save='UMAP-eregulons-dir-ex2.pdf')
#sc.pl.umap(eRegulon_gene_AUC3, color =list(rss3.columns), save='UMAP-eregulons-dir-ex3.pdf')
#sc.pl.umap(eRegulon_gene_AUC4, color =list(rss4.columns), save='UMAP-eregulons-dir-ex4.pdf')
#sc.pl.umap(eRegulon_gene_AUC5, color =list(rss5.columns), save='UMAP-eregulons-dir-ex5.pdf')
sc.pl.umap(eRegulon_gene_AUC6, color =list(rss6.columns), save='UMAP-eregulons-dir-ex6.pdf')
sc.pl.umap(eRegulon_gene_AUC7, color =list(rss7.columns), save='UMAP-eregulons-dir-ex7.pdf')
sc.pl.umap(eRegulon_gene_AUC8, color =list(rss8.columns), save='UMAP-eregulons-dir-ex8.pdf')
sc.pl.umap(eRegulon_gene_AUC9, color =list(rss9.columns), save='UMAP-eregulons-dir-ex9.pdf')
sc.pl.umap(eRegulon_gene_AUC10, color =list(rss10.columns), save='UMAP-eregulons-dir-ex10.pdf')
os.chdir("/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4")
os.getcwd()


# In[16]:


os.chdir("/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/Iterations")
os.getcwd()
#heatmap_dotplot(
#    scplus_mudata = scplus_mdata1,
#    color_modality = "direct_gene_based_AUC",
#    size_modality = "direct_region_based_AUC",
#    group_variable = "scRNA_counts:Annotation",
#    eRegulon_metadata_key = "direct_e_regulon_metadata",
#    color_feature_key = "Gene_signature_name",
#    size_feature_key = "Region_signature_name",
#    feature_name_key = "eRegulon_name",
#    sort_data_by = "direct_gene_based_AUC",
#    orientation = "horizontal",
#    figsize = (16, 5),
#    save='eregulonheatmapa1.pdf'
#)

#heatmap_dotplot(
#    scplus_mudata = scplus_mdata2,
#    color_modality = "direct_gene_based_AUC",
#    size_modality = "direct_region_based_AUC",
#    group_variable = "scRNA_counts:Annotation",
#    eRegulon_metadata_key = "direct_e_regulon_metadata",
#    color_feature_key = "Gene_signature_name",
#    size_feature_key = "Region_signature_name",
#    feature_name_key = "eRegulon_name",
#    sort_data_by = "direct_gene_based_AUC",
#    orientation = "horizontal",
#    figsize = (16, 5),
#    save='eregulonheatmapa2.pdf'
#)

#heatmap_dotplot(
#    scplus_mudata = scplus_mdata3,
#    color_modality = "direct_gene_based_AUC",
#    size_modality = "direct_region_based_AUC",
#    group_variable = "scRNA_counts:Annotation",
#    eRegulon_metadata_key = "direct_e_regulon_metadata",
#    color_feature_key = "Gene_signature_name",
#    size_feature_key = "Region_signature_name",
#    feature_name_key = "eRegulon_name",
#    sort_data_by = "direct_gene_based_AUC",
#    orientation = "horizontal",
#    figsize = (16, 5),
#    save='eregulonheatmapa3.pdf'
#)

#heatmap_dotplot(
#    scplus_mudata = scplus_mdata4,
#    color_modality = "direct_gene_based_AUC",
#    size_modality = "direct_region_based_AUC",
#    group_variable = "scRNA_counts:Annotation",
#    eRegulon_metadata_key = "direct_e_regulon_metadata",
#    color_feature_key = "Gene_signature_name",
#    size_feature_key = "Region_signature_name",
#    feature_name_key = "eRegulon_name",
#    sort_data_by = "direct_gene_based_AUC",
#    orientation = "horizontal",
#    figsize = (16, 5),
#    save='eregulonheatmapa4.pdf'
#)

#heatmap_dotplot(
#    scplus_mudata = scplus_mdata5,
#    color_modality = "direct_gene_based_AUC",
#    size_modality = "direct_region_based_AUC",
#    group_variable = "scRNA_counts:Annotation",
#    eRegulon_metadata_key = "direct_e_regulon_metadata",
#    color_feature_key = "Gene_signature_name",
#    size_feature_key = "Region_signature_name",
#    feature_name_key = "eRegulon_name",
#    sort_data_by = "direct_gene_based_AUC",
#    orientation = "horizontal",
#    figsize = (16, 5),
#    save='eregulonheatmapa5.pdf'
#)

heatmap_dotplot(
    scplus_mudata = scplus_mdata6,
    color_modality = "direct_gene_based_AUC",
    size_modality = "direct_region_based_AUC",
    group_variable = "scRNA_counts:Annotation",
    eRegulon_metadata_key = "direct_e_regulon_metadata",
    color_feature_key = "Gene_signature_name",
    size_feature_key = "Region_signature_name",
    feature_name_key = "eRegulon_name",
    sort_data_by = "direct_gene_based_AUC",
    orientation = "horizontal",
    figsize = (16, 5),
    save='eregulonheatmapa6.pdf'
)
#
heatmap_dotplot(
    scplus_mudata = scplus_mdata7,
    color_modality = "direct_gene_based_AUC",
    size_modality = "direct_region_based_AUC",
    group_variable = "scRNA_counts:Annotation",
    eRegulon_metadata_key = "direct_e_regulon_metadata",
    color_feature_key = "Gene_signature_name",
    size_feature_key = "Region_signature_name",
    feature_name_key = "eRegulon_name",
    sort_data_by = "direct_gene_based_AUC",
    orientation = "horizontal",
    figsize = (16, 5),
    save='eregulonheatmapa7.pdf'
)
#
heatmap_dotplot(
    scplus_mudata = scplus_mdata8,
    color_modality = "direct_gene_based_AUC",
    size_modality = "direct_region_based_AUC",
    group_variable = "scRNA_counts:Annotation",
    eRegulon_metadata_key = "direct_e_regulon_metadata",
    color_feature_key = "Gene_signature_name",
    size_feature_key = "Region_signature_name",
    feature_name_key = "eRegulon_name",
    sort_data_by = "direct_gene_based_AUC",
    orientation = "horizontal",
    figsize = (16, 5),
    save='eregulonheatmapa8.pdf'
)

heatmap_dotplot(
    scplus_mudata = scplus_mdata9,
    color_modality = "direct_gene_based_AUC",
    size_modality = "direct_region_based_AUC",
    group_variable = "scRNA_counts:Annotation",
    eRegulon_metadata_key = "direct_e_regulon_metadata",
    color_feature_key = "Gene_signature_name",
    size_feature_key = "Region_signature_name",
    feature_name_key = "eRegulon_name",
    sort_data_by = "direct_gene_based_AUC",
    orientation = "horizontal",
    figsize = (16, 5),
    save='eregulonheatmapa9.pdf'
)
#
heatmap_dotplot(
    scplus_mudata = scplus_mdata10,
    color_modality = "direct_gene_based_AUC",
    size_modality = "direct_region_based_AUC",
    group_variable = "scRNA_counts:Annotation",
    eRegulon_metadata_key = "direct_e_regulon_metadata",
    color_feature_key = "Gene_signature_name",
    size_feature_key = "Region_signature_name",
    feature_name_key = "eRegulon_name",
    sort_data_by = "direct_gene_based_AUC",
    orientation = "horizontal",
    figsize = (16, 5),
    save='eregulonheatmapa10.pdf'
)
os.chdir("/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4")
os.getcwd()


# In[23]:


import pandas as pd
import networkx as nx
import glob

# Initialize a directed graph
G = nx.DiGraph()

# Path to your CSV files
csv_files = glob.glob("/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/Iterations/CSV/*.csv")  # Change the path accordingly

for file in csv_files:
    df = pd.read_csv(file, sep='\t')

    # Drop duplicates within the file
    df_unique = df.drop_duplicates(subset=["eRegulon_name", "Gene"])

    for _, row in df_unique.iterrows():
        eRegulon_name = row["eRegulon_name"]
        Gene = row["Gene"]

        if G.has_edge(eRegulon_name, Gene):
            G[eRegulon_name][Gene]["weight"] += 1
        else:
            G.add_edge(eRegulon_name, Gene, weight=1)

# Example: print edges with weights
#for u, v, data in G.edges(data=True):
#    print(f"{u} -> {v}, weight = {data['weight']}")
    
# Convert the graph edges to a DataFrame
edges_data = [
    {"eRegulon_name": u, "Gene": v, "weight": data["weight"]}
    for u, v, data in G.edges(data=True)
]

# Create DataFrame
edges_df = pd.DataFrame(edges_data)

# Save to TSV
edges_df.to_csv("network_MO3.tsv", sep='\t', index=False)

nx.write_graphml(G, "network.graphml")


# In[24]:


os.chdir("/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/Iterations")
os.getcwd()

import pandas as pd
import glob
import re

# Step 1: Load all CSV files and normalize column names
file_paths = glob.glob("/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/Iterations/*.csv")  # Adjust as needed
dfs = []

for fp in file_paths:
    df = pd.read_csv(fp, index_col=0)  # Assumes first column is the row name
    # Clean column names: remove '_(XXg)' using regex
    df.columns = [re.sub(r'_\(\w+g\)$', '', col) for col in df.columns]
    dfs.append(df)

# Step 2: Get full union of column names and full union of all rownames
all_columns = sorted(set(col for df in dfs for col in df.columns))
all_indices = sorted(set(idx for df in dfs for idx in df.index))

# Step 3: Reindex both rows and columns for all DataFrames
dfs = [df.reindex(index=all_indices, columns=all_columns) for df in dfs]

# Step 4: Stack and compute mean per cell (skipping NAs)
stacked = pd.concat(dfs, axis=0, keys=range(len(dfs)))
averaged = stacked.groupby(level=1).mean(numeric_only=True)

# Step 5: Save to CSV with rownames
averaged.to_csv("avRegulon.csv", index=True)

os.chdir("/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4")
os.getcwd()


# In[17]:


os.chdir("/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/Iterations")
os.getcwd()

# Load the averaged CSV
rssAV = pd.read_csv("/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/Iterations/avRegulon.csv", index_col=0)
rssAV

rssAVfil = rssAV.drop(columns=[col for col in rssAV.columns if '+/-' in col])

plot_rss(data_matrix = rssAV, top_n = 12, num_columns = 3, fontsize=5, 
         save='12-Regulon-specificity-score-directAV.pdf')
plot_rss(data_matrix = rssAVfil, top_n = 12, num_columns = 3, fontsize=5, 
         save='12-Regulon-specificity-score-directAVfil.pdf')

os.chdir("/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4")
os.getcwd()


# In[18]:


# Get top 10 column-value pairs per row
top_12_colval_per_row = rssAV.apply(lambda row: row.nlargest(12).to_dict(), axis=1)

# Convert each row to a string for CSV
csv_rows = top_12_colval_per_row.apply(lambda d: ', '.join([f"{k}: {v}" for k, v in d.items()]))

# Convert to DataFrame
result_rssAV = pd.DataFrame({'Top_12_Columns_Values': csv_rows})

# Save to CSV
result_rssAV.to_csv('/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/Sam-top_12_column_values_per_row.csv', index_label='Row')


# In[3]:


os.chdir("/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4")
os.getcwd()

import pandas as pd

# Load the CSV files
df1 = pd.read_csv('/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/network_MO3.csv', sep='\t')
df2 = pd.read_csv('/staging/leuven/stg_00041/Sam/Chloe/Blastoids_MO/outs/Iterations/Network/network_MO3-Chloe.csv', sep='\t')

# Rename 'Weight' columns to distinguish sources
df1 = df1.rename(columns={'weight': 'weight-MO3'})
df2 = df2.rename(columns={'weight': 'weight-DMSO'})

# Merge on 'Regulon' and 'Genes'
merged = pd.merge(df1, df2, on=['eRegulon_name', 'Gene'], how='outer')

# Fill missing weights with 0
merged['weight-MO3'] = merged['weight-MO3'].fillna(0)
merged['weight-DMSO'] = merged['weight-DMSO'].fillna(0)

# Save to a new CSV
merged.to_csv('MO3-DMSO-Network_output.csv', index=False)


# In[7]:


import pandas as pd
os.chdir("/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4")
os.getcwd()

# Load the CSV files
RegulonCounts = pd.read_csv('/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/GO/Iterations/eRegulon_Target_weight_sum.csv',sep=';')  # Contains columns 'A' and 'B'
avRegulon = pd.read_csv('Iterations/avRegulon.csv', index_col=0)  # Contains various columns

#os.mkdir("/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/Iterations/Threshold")
os.chdir("/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/Iterations/Threshold")

for threshold in range(0, 9):
    # Filter 'A' values where 'B' > threshold
    Counts = RegulonCounts[RegulonCounts['weight-MO3'] > threshold]['eRegulon_name'].unique()

    # Filter df2 columns based on filtered 'A'
    avRegulonPass = avRegulon.loc[:, avRegulon.columns.isin(Counts)]

    # Save the result
    filename = f'avRSS_Regulon_threshold_{threshold}.csv'
    avRegulonPass.to_csv(filename)
    
    filename2 = f'rankRSS_Regulon_threshold_{threshold}.pdf'
    plot_rss(data_matrix = avRegulonPass, top_n = 10, num_columns = 3, fontsize=5, 
             save=filename2)

os.chdir("/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/")


# In[8]:


rssAV4 = pd.read_csv('/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/Iterations/Threshold/avRSS_Regulon_threshold_4.csv',index_col=0)  # Contains columns 'A' and 'B'
# Get top 10 column-value pairs per row
top_10_colval_per_row = rssAV4.apply(lambda row: row.nlargest(10).to_dict(), axis=1)

# Convert each row to a string for CSV
csv_rows = top_10_colval_per_row.apply(lambda d: ', '.join([f"{k}: {v}" for k, v in d.items()]))

# Convert to DataFrame
result_rssAV4 = pd.DataFrame({'Top_10_Columns_Values': csv_rows})

# Save to CSV
result_rssAV4.to_csv('/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/Iterations/Threshold/MO3-top_4_column_values_per_row.csv', index_label='Row')


# In[16]:


import pandas as pd
import glob

# Step 1: List all CSV files (change path as needed)
csv_files = glob.glob('/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/Iterations/CSV/*.csv')  # e.g., 'data/*.csv'

# Step 2: Read and filter relevant columns
dfs = []
for file in csv_files:
    df = pd.read_csv(file, usecols=['Region','TF', 'Gene','triplet_rank'],sep='\t')
    dfs.append(df)

# Step 3: Combine all dataframes
combined_df = pd.concat(dfs, ignore_index=True)

# Step 4: Group by TF, Gene, Region and average the triplet_rank
grouped = combined_df.groupby(['TF', 'Gene', 'Region'], as_index=False)['triplet_rank'].mean()

# Step 5: Save to new CSV
grouped.to_csv('merged_averaged_triplets.csv', index=False, sep='\t')

grouped.sort_values('triplet_rank').head(500).loc[:,['TF','Gene','Region']].to_csv('grouped-500-toptriplet.tsv',sep='\t')


# ## Iterations GEX

# In[4]:


import scanpy as sc
import pandas as pd
import os
import anndata
import pickle
import pycisTopic
import mudata
import scanpy as sc
import anndata

from scenicplus.RSS import (regulon_specificity_scores, plot_rss)
from scenicplus.plotting.dotplot import heatmap_dotplot
os.chdir("/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4")
os.getcwd()


# In[5]:


adata=sc.read_h5ad('/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/adatas/SCENICplusD5MO.h5ad')


# In[6]:


pd.crosstab(adata.obs.Sample, adata.obs.Annotation)


# In[8]:


scplus_Regulons = pd.read_csv('/staging/leuven/stg_00041/Sam/MO3-analysis/RUN4/GO/Iterations/eRegulon_Target_weight_sum.csv',sep=';')
scplus_Regulons


# In[9]:


#Set a cut-off for how many iterations
scplus_Regulons
CombinedRegulons = scplus_Regulons[scplus_Regulons['weight_sum'] > 5]
CombinedRegulons


MO3Regulons = scplus_Regulons[scplus_Regulons['weight-MO3'] > 4]
MO3Regulons

DMSORegulons = scplus_Regulons[scplus_Regulons['weight-DMSO'] > 4]
DMSORegulons


# In[ ]:


DriverGenes={
    'EPI-Driver':['BNC2','RORA','BACH2','NANOG','GTF2I','PBX1',
                  #'ZNF90','MTA3','ZNF589','ZNF565','ELF2','MLLT10','MTF2','ZNF148','RCOR1'
                 ],
    'EPI-Inh':['GATA3','KLF6','TCF7L1'],
    'INT-Driver':['KLF10','POU5F1','KLF16','DRAP1','E2F2','SOX4','NANOG','GATA3'
                #'PBX1','ZNF90','RXOR1'
                 ],
    'INT-Inh':['NRF1','CHD2','ZNF148','NR2C2','TEAD1','UBE2K'
               #'ELF2','E2F3','POU2F1'
              ],
    'TE-Driver':['NR2F2','JDP2','GATA6','TCF7L1','GRHL2','GATA2','TEAD1','GATA3','MLLT10','SMAD2',
                #'NR2C2','TCFP2','SREBF2','POU2F1','ZNF565','ZNF148'
                ],
    'TE-Inh':['NANOG'],
}

DriverGenes2={
    'EPI-Driver':['BNC2','RORA','BACH2','NANOG','GTF2I','PBX1',
                  'ZNF90','MTA3','ZNF589','ZNF565','ELF2','MLLT10','MTF2','ZNF148','RCOR1',
                 ],
    'EPI-Inh':['GATA3','KLF6','TCF7L1'],
    'INT-Driver':['KLF10','POU5F1','KLF16','DRAP1','E2F2','SOX4','NANOG','GATA3',
                'PBX1','ZNF90','RCOR1',
                 ],
    'INT-Inh':['NRF1','CHD2','ZNF148','NR2C2','TEAD1','UBE2K',
               'ELF2','E2F3','POU2F1',
              ],
    'TE-Driver':['NR2F2','JDP2','GATA6','TCF7L1','GRHL2','GATA2','TEAD1','GATA3','MLLT10','SMAD2',
                'NR2C2','TFCP2','SREBF2','POU2F1','ZNF565','ZNF148',
                ],
    'TE-Inh':['NANOG'],
}


sc.pl.heatmap(adata, DriverGenes,
            groupby="Annotation",
              log=True,
              standard_scale='var',
              show_gene_labels=True,
              #save='Heatmap-DrivergenesVAR.pdf'
             )
sc.pl.dotplot(adata, DriverGenes,
            groupby="Annotation",
              log=True,
              standard_scale='var',
              #show_gene_labels=True,
              #save='dotplot-DrivergenesVAR.pdf'
             )

#sc.pl.heatmap(adata, DriverGenes2,
#            groupby="Annotation",
#              log=True,
#              show_gene_labels=True,
#              save='Heatmap-Drivergenes2.pdf'
#             )
#sc.pl.dotplot(adata, DriverGenes2,
#            groupby="Annotation",
#              log=True,
#              #show_gene_labels=True,
#              save='dotplot-Drivergenes2.pdf'
#             )


# In[11]:


mo3Regulons = {
'NANOG +/+': MO3Regulons[MO3Regulons['eRegulon_name'] =='NANOG_direct_+/+']["Gene"],
'PBX1 +/+': MO3Regulons[MO3Regulons['eRegulon_name'] =='PBX1_direct_+/+']["Gene"],
'CHD2 -/+': MO3Regulons[MO3Regulons['eRegulon_name'] =='CHD2_direct_-/+']["Gene"],
'ZNF148 -/+': MO3Regulons[MO3Regulons['eRegulon_name'] =='ZNF148_direct_-/+']["Gene"],
'NR2C2 -/-': MO3Regulons[MO3Regulons['eRegulon_name'] =='NR2C2_direct_-/-']["Gene"],
'TEAD1 -/-': MO3Regulons[MO3Regulons['eRegulon_name'] =='TEAD1_direct_-/-']["Gene"],
'UBE2K -/+': MO3Regulons[MO3Regulons['eRegulon_name'] =='UBE2K_direct_-/+']["Gene"],
'SOX4+/-': MO3Regulons[MO3Regulons['eRegulon_name'] =='SOX4_direct_+/-']["Gene"],
'GATA3+/-': MO3Regulons[MO3Regulons['eRegulon_name'] =='GATA3_direct_+/-']["Gene"],
'GRHL2 +/+': MO3Regulons[MO3Regulons['eRegulon_name'] =='GRHL2_direct_+/+']["Gene"],
'TEAD1 +/-': MO3Regulons[MO3Regulons['eRegulon_name'] =='TEAD1_direct_+/-']["Gene"],
'TEAD1 +/+': MO3Regulons[MO3Regulons['eRegulon_name'] =='TEAD1_direct_+/+']["Gene"],
'MLLT10 +/-': MO3Regulons[MO3Regulons['eRegulon_name'] =='MLLT10_direct_+/-']["Gene"],
'NR2C2+/+': MO3Regulons[MO3Regulons['eRegulon_name'] =='NR2C2_direct_+/+']["Gene"],
'SMAD2 +/+': MO3Regulons[MO3Regulons['eRegulon_name'] =='SMAD2_direct_+/+']["Gene"],
}

#' +/-': MO3Regulons[MO3Regulons['eRegulon_name'] =='_direct_+/-']["Gene"],
#' -/+': MO3Regulons[MO3Regulons['eRegulon_name'] =='_direct_-/+']["Gene"],
#' -/-': MO3Regulons[MO3Regulons['eRegulon_name'] =='_direct_-/-']["Gene"],
#' +/+': MO3Regulons[MO3Regulons['eRegulon_name'] =='_direct_+/+']["Gene"],

#' +/-*': DMSORegulons[DMSORegulons['eRegulon_name'] =='_direct_+/-']["Gene"],
#' -/+*': DMSORegulons[DMSORegulons['eRegulon_name'] =='_direct_-/+']["Gene"],
#' -/-*': DMSORegulons[DMSORegulons['eRegulon_name'] =='_direct_-/-']["Gene"],
#' +/+*': DMSORegulons[DMSORegulons['eRegulon_name'] =='_direct_+/+']["Gene"],

dmsoRegulons ={
'BNC2 +/-*': DMSORegulons[DMSORegulons['eRegulon_name'] =='BNC2_direct_+/-']["Gene"],
'RORA +/-*': DMSORegulons[DMSORegulons['eRegulon_name'] =='RORA_direct_+/-']["Gene"],
'GATA3 -/-*': DMSORegulons[DMSORegulons['eRegulon_name'] =='GATA3_direct_-/-']["Gene"],
'BACH2 +/-*': DMSORegulons[DMSORegulons['eRegulon_name'] =='BACH2_direct_+/-']["Gene"],
'NANOG +/+*': DMSORegulons[DMSORegulons['eRegulon_name'] =='NANOG_direct_+/+']["Gene"],  
'GTF2I +/+*': DMSORegulons[DMSORegulons['eRegulon_name'] =='GTF2I_direct_+/+']["Gene"],
'KLF6 -/-*': DMSORegulons[DMSORegulons['eRegulon_name'] =='KLF6_direct_-/-']["Gene"],
'TCF7L1 -/+*': DMSORegulons[DMSORegulons['eRegulon_name'] =='TCF7L1_direct_-/+']["Gene"],
'KLF10 +/-*': DMSORegulons[DMSORegulons['eRegulon_name'] =='KLF10_direct_+/-']["Gene"],
'POU5F1 +/-*': DMSORegulons[DMSORegulons['eRegulon_name'] =='POU5F1_direct_+/-']["Gene"],
'KLF16 +/-*': DMSORegulons[DMSORegulons['eRegulon_name'] =='KLF16_direct_+/-']["Gene"],
'DRAP1 +/-*': DMSORegulons[DMSORegulons['eRegulon_name'] =='DRAP1_direct_+/-']["Gene"],
'E2F2 +/-*': DMSORegulons[DMSORegulons['eRegulon_name'] =='E2F2_direct_+/-']["Gene"],
'NRF1 -/+*': DMSORegulons[DMSORegulons['eRegulon_name'] =='NRF1_direct_-/+']["Gene"],
'NR2F2 +/+*': DMSORegulons[DMSORegulons['eRegulon_name'] =='NR2F2_direct_+/+']["Gene"],
'JDP2 +/+*': DMSORegulons[DMSORegulons['eRegulon_name'] =='JDP2_direct_+/+']["Gene"],
'GATA6 +/+*': DMSORegulons[DMSORegulons['eRegulon_name'] =='GATA6_direct_+/+']["Gene"],
'NANOG -/-*': DMSORegulons[DMSORegulons['eRegulon_name'] =='NANOG_direct_-/-']["Gene"],
'TCF7L1 +/-*': DMSORegulons[DMSORegulons['eRegulon_name'] =='TCF7L1_direct_+/-']["Gene"],
'GRHL2 +/+*': DMSORegulons[DMSORegulons['eRegulon_name'] =='GRHL2_direct_+/+']["Gene"],
'GATA2 +/+*': DMSORegulons[DMSORegulons['eRegulon_name'] =='GATA2_direct_+/+']["Gene"],
'TEAD1 +/-*': DMSORegulons[DMSORegulons['eRegulon_name'] =='TEAD1_direct_+/-']["Gene"],
'TEAD1 +/+*': DMSORegulons[DMSORegulons['eRegulon_name'] =='TEAD1_direct_+/+']["Gene"],
'GATA3 +/+*': DMSORegulons[DMSORegulons['eRegulon_name'] =='GATA3_direct_+/+']["Gene"],
}


# In[12]:


INTmo3Regulons = {
#'NANOG +/+': MO3Regulons[MO3Regulons['eRegulon_name'] =='NANOG_direct_+/+']["Gene"],
#'PBX1 +/+': MO3Regulons[MO3Regulons['eRegulon_name'] =='PBX1_direct_+/+']["Gene"],
'CHD2 -/+': MO3Regulons[MO3Regulons['eRegulon_name'] =='CHD2_direct_-/+']["Gene"],
'NANOG +/+': MO3Regulons[MO3Regulons['eRegulon_name'] =='NANOG_direct_+/+']["Gene"],
'ZNF148 -/+': MO3Regulons[MO3Regulons['eRegulon_name'] =='ZNF148_direct_-/+']["Gene"],
'NR2C2 -/-': MO3Regulons[MO3Regulons['eRegulon_name'] =='NR2C2_direct_-/-']["Gene"],
'TEAD1 -/-': MO3Regulons[MO3Regulons['eRegulon_name'] =='TEAD1_direct_-/-']["Gene"],
'UBE2K -/+': MO3Regulons[MO3Regulons['eRegulon_name'] =='UBE2K_direct_-/+']["Gene"],
'SOX4+/-': MO3Regulons[MO3Regulons['eRegulon_name'] =='SOX4_direct_+/-']["Gene"],
'GATA3+/-': MO3Regulons[MO3Regulons['eRegulon_name'] =='GATA3_direct_+/-']["Gene"],
#'GRHL2 +/+': MO3Regulons[MO3Regulons['eRegulon_name'] =='GRHL2_direct_+/+']["Gene"],
#'TEAD1 +/-': MO3Regulons[MO3Regulons['eRegulon_name'] =='TEAD1_direct_+/-']["Gene"],
#'TEAD1 +/+': MO3Regulons[MO3Regulons['eRegulon_name'] =='TEAD1_direct_+/+']["Gene"],
#'MLLT10 +/-': MO3Regulons[MO3Regulons['eRegulon_name'] =='MLLT10_direct_+/-']["Gene"],
#'NR2C2+/+': MO3Regulons[MO3Regulons['eRegulon_name'] =='NR2C2_direct_+/+']["Gene"],
#'SMAD2 +/+': MO3Regulons[MO3Regulons['eRegulon_name'] =='SMAD2_direct_+/+']["Gene"],
}

#' +/-': MO3Regulons[MO3Regulons['eRegulon_name'] =='_direct_+/-']["Gene"],
#' -/+': MO3Regulons[MO3Regulons['eRegulon_name'] =='_direct_-/+']["Gene"],
#' -/-': MO3Regulons[MO3Regulons['eRegulon_name'] =='_direct_-/-']["Gene"],
#' +/+': MO3Regulons[MO3Regulons['eRegulon_name'] =='_direct_+/+']["Gene"],

#' +/-*': DMSORegulons[DMSORegulons['eRegulon_name'] =='_direct_+/-']["Gene"],
#' -/+*': DMSORegulons[DMSORegulons['eRegulon_name'] =='_direct_-/+']["Gene"],
#' -/-*': DMSORegulons[DMSORegulons['eRegulon_name'] =='_direct_-/-']["Gene"],
#' +/+*': DMSORegulons[DMSORegulons['eRegulon_name'] =='_direct_+/+']["Gene"],

INTdmsoRegulons ={
#'BNC2 +/-*': DMSORegulons[DMSORegulons['eRegulon_name'] =='BNC2_direct_+/-']["Gene"],
#'RORA +/-*': DMSORegulons[DMSORegulons['eRegulon_name'] =='RORA_direct_+/-']["Gene"],
#'GATA3 -/-*': DMSORegulons[DMSORegulons['eRegulon_name'] =='GATA3_direct_-/-']["Gene"],
#'BACH2 +/-*': DMSORegulons[DMSORegulons['eRegulon_name'] =='BACH2_direct_+/-']["Gene"],
#'NANOG +/+*': DMSORegulons[DMSORegulons['eRegulon_name'] =='NANOG_direct_+/+']["Gene"],  
#'GTF2I +/+*': DMSORegulons[DMSORegulons['eRegulon_name'] =='GTF2I_direct_+/+']["Gene"],
#'KLF6 -/-*': DMSORegulons[DMSORegulons['eRegulon_name'] =='KLF6_direct_-/-']["Gene"],
#'TCF7L1 -/+*': DMSORegulons[DMSORegulons['eRegulon_name'] =='TCF7L1_direct_-/+']["Gene"],
'KLF10 +/-*': DMSORegulons[DMSORegulons['eRegulon_name'] =='KLF10_direct_+/-']["Gene"],
'POU5F1 +/-*': DMSORegulons[DMSORegulons['eRegulon_name'] =='POU5F1_direct_+/-']["Gene"],
'KLF16 +/-*': DMSORegulons[DMSORegulons['eRegulon_name'] =='KLF16_direct_+/-']["Gene"],
'DRAP1 +/-*': DMSORegulons[DMSORegulons['eRegulon_name'] =='DRAP1_direct_+/-']["Gene"],
'E2F2 +/-*': DMSORegulons[DMSORegulons['eRegulon_name'] =='E2F2_direct_+/-']["Gene"],
'NRF1 -/+*': DMSORegulons[DMSORegulons['eRegulon_name'] =='NRF1_direct_-/+']["Gene"],
#'NR2F2 +/+*': DMSORegulons[DMSORegulons['eRegulon_name'] =='NR2F2_direct_+/+']["Gene"],
#'JDP2 +/+*': DMSORegulons[DMSORegulons['eRegulon_name'] =='JDP2_direct_+/+']["Gene"],
#'GATA6 +/+*': DMSORegulons[DMSORegulons['eRegulon_name'] =='GATA6_direct_+/+']["Gene"],
#'NANOG -/-*': DMSORegulons[DMSORegulons['eRegulon_name'] =='NANOG_direct_-/-']["Gene"],
#'TCF7L1 +/-*': DMSORegulons[DMSORegulons['eRegulon_name'] =='TCF7L1_direct_+/-']["Gene"],
#'GRHL2 +/+*': DMSORegulons[DMSORegulons['eRegulon_name'] =='GRHL2_direct_+/+']["Gene"],
#'GATA2 +/+*': DMSORegulons[DMSORegulons['eRegulon_name'] =='GATA2_direct_+/+']["Gene"],
#'TEAD1 +/-*': DMSORegulons[DMSORegulons['eRegulon_name'] =='TEAD1_direct_+/-']["Gene"],
#'TEAD1 +/+*': DMSORegulons[DMSORegulons['eRegulon_name'] =='TEAD1_direct_+/+']["Gene"],
#'GATA3 +/+*': DMSORegulons[DMSORegulons['eRegulon_name'] =='GATA3_direct_+/+']["Gene"],
}

