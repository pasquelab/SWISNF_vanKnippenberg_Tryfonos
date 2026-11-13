#!/usr/bin/env python
# coding: utf-8

# # Setup
https://scanpy.readthedocs.io/en/stable/tutorials/basics/integrating-data-using-ingest.html
https://cellrank.readthedocs.io/en/latest/notebooks/tutorials/general/100_getting_started.html
# In[1]:


import os
os.chdir("/staging/leuven/stg_00041/Sam/PIPseq1/CellRank")
os.getcwd()


# In[2]:


get_ipython().run_line_magic('load_ext', 'autoreload')
get_ipython().run_line_magic('autoreload', '2')


# In[3]:


import sys

if "google.colab" in sys.modules:
    get_ipython().system('pip install -q git+https://github.com/scverse/cellrank')


# In[4]:


import cellrank as cr
import scanpy as sc
import session_info2

sc.set_figure_params(frameon=False, dpi=100)
cr.settings.logging_level = "INFO"


# In[5]:


import warnings

warnings.simplefilter("ignore", category=UserWarning)


# In[6]:


import numpy as np
import pandas as pd
import matplotlib.pyplot as pl
import scanpy as sc
import anndata
import os
import harmonypy as hm
import scanpy.external as sce
from cellrank.kernels import PseudotimeKernel
import scvelo as scv


# # SCANPY INTEGRATION

# ### Setup

# In[74]:


import numpy as np
import pandas as pd
import matplotlib.pyplot as pl
import scanpy as sc
import anndata
import os


# In[75]:


sc.settings.verbosity = 1  # verbosity: errors (0), warnings (1), info (2), hints (3)
sc.logging.print_versions()
sc.settings.set_figure_params(dpi=80, frameon=False, figsize=(5, 5), facecolor="white")


# In[76]:


D3Dadata = sc.read_mtx('/staging/leuven/stg_00041/Sam/PIPseq1/PIPseeker/D3DMSO-results/filtered_matrix/sensitivity_5/matrix.mtx.gz').T
D3Dbarcodes = pd.read_csv("/staging/leuven/stg_00041/Sam/PIPseq1/PIPseeker/D3DMSO-results/filtered_matrix/sensitivity_5/barcodes.tsv.gz", header=None, sep="\t")
D3Dadata.obs_names = D3Dbarcodes[0].values
D3Dfeatures = pd.read_csv("/staging/leuven/stg_00041/Sam/PIPseq1/PIPseeker/D3DMSO-results/filtered_matrix/sensitivity_5/features.tsv.gz", header=None, sep="\t")
D3Dadata.var_names = D3Dfeatures[1].values   # column 1 = gene symbol; column 0 = gene ID
D3Dadata.var["gene_ids"] = D3Dfeatures[0].values

D3A0adata = sc.read_mtx('/staging/leuven/stg_00041/Sam/PIPseq1/PIPseeker/D3A10-results/filtered_matrix/sensitivity_5/matrix.mtx.gz').T
D3A0barcodes = pd.read_csv("/staging/leuven/stg_00041/Sam/PIPseq1/PIPseeker/D3A10-results/filtered_matrix/sensitivity_5/barcodes.tsv.gz", header=None, sep="\t")
D3A0adata.obs_names = D3A0barcodes[0].values
D3A0features = pd.read_csv("/staging/leuven/stg_00041/Sam/PIPseq1/PIPseeker/D3A10-results/filtered_matrix/sensitivity_5/features.tsv.gz", header=None, sep="\t")
D3A0adata.var_names = D3A0features[1].values   # column 1 = gene symbol; column 0 = gene ID
D3A0adata.var["gene_ids"] = D3A0features[0].values

D3Aadata = sc.read_mtx('/staging/leuven/stg_00041/Sam/PIPseq1/PIPseeker/D3ACBI1-results/filtered_matrix/sensitivity_5/matrix.mtx.gz').T
D3Abarcodes = pd.read_csv("/staging/leuven/stg_00041/Sam/PIPseq1/PIPseeker/D3ACBI1-results/filtered_matrix/sensitivity_5/barcodes.tsv.gz", header=None, sep="\t")
D3Aadata.obs_names = D3Abarcodes[0].values
D3Afeatures = pd.read_csv("/staging/leuven/stg_00041/Sam/PIPseq1/PIPseeker/D3ACBI1-results/filtered_matrix/sensitivity_5/features.tsv.gz", header=None, sep="\t")
D3Aadata.var_names = D3Afeatures[1].values   # column 1 = gene symbol; column 0 = gene ID
D3Aadata.var["gene_ids"] = D3Afeatures[0].values

D5Dadata = sc.read_mtx('/staging/leuven/stg_00041/Sam/PIPseq1/PIPseeker/D5DMSO-results/filtered_matrix/sensitivity_5/matrix.mtx.gz').T
D5Dbarcodes = pd.read_csv("/staging/leuven/stg_00041/Sam/PIPseq1/PIPseeker/D5DMSO-results/filtered_matrix/sensitivity_5/barcodes.tsv.gz", header=None, sep="\t")
D5Dadata.obs_names = D5Dbarcodes[0].values
D5Dfeatures = pd.read_csv("/staging/leuven/stg_00041/Sam/PIPseq1/PIPseeker/D5DMSO-results/filtered_matrix/sensitivity_5/features.tsv.gz", header=None, sep="\t")
D5Dadata.var_names = D5Dfeatures[1].values   # column 1 = gene symbol; column 0 = gene ID
D5Dadata.var["gene_ids"] = D5Dfeatures[0].values

D5A0adata = sc.read_mtx('/staging/leuven/stg_00041/Sam/PIPseq1/PIPseeker/D5A10-results/filtered_matrix/sensitivity_5/matrix.mtx.gz').T
D5A0barcodes = pd.read_csv("/staging/leuven/stg_00041/Sam/PIPseq1/PIPseeker/D5A10-results/filtered_matrix/sensitivity_5/barcodes.tsv.gz", header=None, sep="\t")
D5A0adata.obs_names = D5A0barcodes[0].values
D5A0features = pd.read_csv("/staging/leuven/stg_00041/Sam/PIPseq1/PIPseeker/D5A10-results/filtered_matrix/sensitivity_5/features.tsv.gz", header=None, sep="\t")
D5A0adata.var_names = D5A0features[1].values   # column 1 = gene symbol; column 0 = gene ID
D5A0adata.var["gene_ids"] = D5A0features[0].values

D5A3adata = sc.read_mtx('/staging/leuven/stg_00041/Sam/PIPseq1/PIPseeker/D5A13-results/filtered_matrix/sensitivity_5/matrix.mtx.gz').T
D5A3barcodes = pd.read_csv("/staging/leuven/stg_00041/Sam/PIPseq1/PIPseeker/D5A13-results/filtered_matrix/sensitivity_5/barcodes.tsv.gz", header=None, sep="\t")
D5A3adata.obs_names = D5A3barcodes[0].values
D5A3features = pd.read_csv("/staging/leuven/stg_00041/Sam/PIPseq1/PIPseeker/D5A13-results/filtered_matrix/sensitivity_5/features.tsv.gz", header=None, sep="\t")
D5A3adata.var_names = D5A3features[1].values   # column 1 = gene symbol; column 0 = gene ID
D5A3adata.var["gene_ids"] = D5A3features[0].values

D5A5adata = sc.read_mtx('/staging/leuven/stg_00041/Sam/PIPseq1/PIPseeker/D5A35-results/filtered_matrix/sensitivity_5/matrix.mtx.gz').T
D5A5barcodes = pd.read_csv("/staging/leuven/stg_00041/Sam/PIPseq1/PIPseeker/D5A35-results/filtered_matrix/sensitivity_5/barcodes.tsv.gz", header=None, sep="\t")
D5A5adata.obs_names = D5A5barcodes[0].values
D5A5features = pd.read_csv("/staging/leuven/stg_00041/Sam/PIPseq1/PIPseeker/D5A35-results/filtered_matrix/sensitivity_5/features.tsv.gz", header=None, sep="\t")
D5A5adata.var_names = D5A5features[1].values   # column 1 = gene symbol; column 0 = gene ID
D5A5adata.var["gene_ids"] = D5A5features[0].values

D5Aadata = sc.read_mtx('/staging/leuven/stg_00041/Sam/PIPseq1/PIPseeker/D5ACBI1-results/filtered_matrix/sensitivity_5/matrix.mtx.gz').T
D5Abarcodes = pd.read_csv("/staging/leuven/stg_00041/Sam/PIPseq1/PIPseeker/D5ACBI1-results/filtered_matrix/sensitivity_5/barcodes.tsv.gz", header=None, sep="\t")
D5Aadata.obs_names = D5Abarcodes[0].values
D5Afeatures = pd.read_csv("/staging/leuven/stg_00041/Sam/PIPseq1/PIPseeker/D5ACBI1-results/filtered_matrix/sensitivity_5/features.tsv.gz", header=None, sep="\t")
D5Aadata.var_names = D5Afeatures[1].values   # column 1 = gene symbol; column 0 = gene ID
D5Aadata.var["gene_ids"] = D5Afeatures[0].values

DMSOadata = sc.read_10x_mtx(
    '/staging/leuven/stg_00041/Sam/MO3-analysis/DATA/GEX/DMSO',
    var_names='gene_symbols'
)

ACBI1adata = sc.read_10x_mtx(
    '/staging/leuven/stg_00041/Sam/MO3-analysis/DATA/GEX/ACBI1',
    var_names='gene_symbols'
)
# In[77]:


D3Dadata

DMSOadata
# In[79]:


Mergemd = pd.read_csv("/staging/leuven/stg_00041/Sam/PIPseq1/CellRank/MergeMetaData.csv",index_col=0)
Mergemd.head()['Barcode']
#barcode.tail()


# In[80]:


Mergemd['SampleIndex'] = Mergemd.index
Mergemd


# In[81]:


barcode = Mergemd["SampleIndex"].str.split("_", n=2, expand=True)
barcode


# In[82]:


# making separate first name column from new data frame
barcode["Barcode"] = barcode[2]
# Dropping old Name columns
barcode.drop(columns=[0,1,2], inplace=True)
barcode


# In[85]:


barcode['Sample'] = Mergemd['Sample']
barcode['celltype'] = Mergemd['celltype']
barcode['Library']=Mergemd['Library']
barcode['Day']=Mergemd['Day']
barcode['Annotation']=Mergemd['Mannotation']
barcode


# In[86]:


D3Dmd = barcode[barcode['Sample'] == 'D3D']
D3A0md = barcode[barcode['Sample'] == 'D3A0']
D3Amd = barcode[barcode['Sample'] == 'D3A']
D5Dmd = barcode[barcode['Sample'] == 'D5D']
D5A0md = barcode[barcode['Sample'] == 'D5A0']
D5A3md = barcode[barcode['Sample'] == 'D5A3']
D5A5md = barcode[barcode['Sample'] == 'D5A5']
D5Amd = barcode[barcode['Sample'] == 'D5A']
#DMSOmd = barcode[barcode['Sample'] == 'DMSO']
#ACBI1md = barcode[barcode['Sample'] == 'ACBI1']


# In[87]:


D3Dmd.index=D3Dmd['Barcode']
D3Dmd.index.name=None

D3A0md.index=D3A0md['Barcode']
D3A0md.index.name=None

D3Amd.index=D3Amd['Barcode']
D3Amd.index.name=None

D5Dmd.index=D5Dmd['Barcode']
D5Dmd.index.name=None

D5A0md.index=D5A0md['Barcode']
D5A0md.index.name=None

D5A3md.index=D5A3md['Barcode']
D5A3md.index.name=None

D5A5md.index=D5A5md['Barcode']
D5A5md.index.name=None

D5Amd.index=D5Amd['Barcode']
D5Amd.index.name=None

#DMSOmd.index=DMSOmd['Barcode']
#DMSOmd.index.name=None

#ACBI1md.index=ACBI1md['Barcode']
#ACBI1md.index.name=None


# In[88]:


# Find common cells
D3Dcommon_cells = D3Dadata.obs_names.intersection(D3Dmd.index)
print(f"Common cells: {len(D3Dcommon_cells)}")
# Subset both to the common set, in matching order
D3Dadata = D3Dadata[D3Dcommon_cells].copy()
D3Dmd = D3Dmd.loc[D3Dcommon_cells]
# Now this should work
D3Dadata.obs = D3Dmd

# Find common cells
D3A0common_cells = D3A0adata.obs_names.intersection(D3A0md.index)
print(f"Common cells: {len(D3A0common_cells)}")
# Subset both to the common set, in matching order
D3A0adata = D3A0adata[D3A0common_cells].copy()
D3A0md = D3A0md.loc[D3A0common_cells]
# Now this should work
D3A0adata.obs = D3A0md

# Find common cells
D3Acommon_cells = D3Aadata.obs_names.intersection(D3Amd.index)
print(f"Common cells: {len(D3Acommon_cells)}")
# Subset both to the common set, in matching order
D3Aadata = D3Aadata[D3Acommon_cells].copy()
D3Amd = D3Amd.loc[D3Acommon_cells]
# Now this should work
D3Aadata.obs = D3Amd

# Find common cells
D5Dcommon_cells = D5Dadata.obs_names.intersection(D5Dmd.index)
print(f"Common cells: {len(D5Dcommon_cells)}")
# Subset both to the common set, in matching order
D5Dadata = D5Dadata[D5Dcommon_cells].copy()
D5Dmd = D5Dmd.loc[D5Dcommon_cells]
# Now this should work
D5Dadata.obs = D5Dmd

# Find common cells
D5A0common_cells = D5A0adata.obs_names.intersection(D5A0md.index)
print(f"Common cells: {len(D5A0common_cells)}")
# Subset both to the common set, in matching order
D5A0adata = D5A0adata[D5A0common_cells].copy()
D5A0md = D5A0md.loc[D5A0common_cells]
# Now this should work
D5A0adata.obs = D5A0md

# Find common cells
D5A3common_cells = D5A3adata.obs_names.intersection(D5A3md.index)
print(f"Common cells: {len(D5A3common_cells)}")
# Subset both to the common set, in matching order
D5A3adata = D5A3adata[D5A3common_cells].copy()
D5A3md = D5A3md.loc[D5A3common_cells]
# Now this should work
D5A3adata.obs = D5A3md

# Find common cells
D5A5common_cells = D5A5adata.obs_names.intersection(D5A5md.index)
print(f"Common cells: {len(D5A5common_cells)}")
# Subset both to the common set, in matching order
D5A5adata = D5A5adata[D5A5common_cells].copy()
D5A5md = D5A5md.loc[D5A5common_cells]
# Now this should work
D5A5adata.obs = D5A5md

# Find common cells
D5Acommon_cells = D5Aadata.obs_names.intersection(D5Amd.index)
print(f"Common cells: {len(D5Acommon_cells)}")
# Subset both to the common set, in matching order
D5Aadata = D5Aadata[D5Acommon_cells].copy()
D5Amd = D5Amd.loc[D5Acommon_cells]
# Now this should work
D5Aadata.obs = D5Amd

#  # Find common cells
#  DMSOcommon_cells = DMSOadata.obs_names.intersection(DMSOmd.index)
#  print(f"Common cells: {len(DMSOcommon_cells)}")
#  # Subset both to the common set, in matching order
#  DMSOadata = DMSOadata[DMSOcommon_cells].copy()
#  DMSOmd = DMSOmd.loc[DMSOcommon_cells]
#  # Now this should work
#  DMSOadata.obs = DMSOmd

#  # Find common cells
#  ACBI1common_cells = ACBI1adata.obs_names.intersection(ACBI1md.index)
#  print(f"Common cells: {len(ACBI1common_cells)}")
#  # Subset both to the common set, in matching order
#  ACBI1adata = ACBI1adata[ACBI1common_cells].copy()
#  ACBI1md = ACBI1md.loc[ACBI1common_cells]
#  # Now this should work
#  ACBI1adata.obs = ACBI1md


# In[89]:


D3Dadata.var_names_make_unique()
D3A0adata.var_names_make_unique()
D3Aadata.var_names_make_unique()
D5Dadata.var_names_make_unique()
D5A0adata.var_names_make_unique()
D5A3adata.var_names_make_unique()
D5A5adata.var_names_make_unique()
D5Aadata.var_names_make_unique()
#DMSOadata.var_names_make_unique()
#ACBI1adata.var_names_make_unique()


# In[90]:


D3Dt = anndata.concat([D3Dadata,D5Dadata,D5A5adata], 
                      label="scanpyID", 
                      keys=['D3D','D5D','D5A5'])
D3Dt

D3A0t = anndata.concat([D3A0adata,D5A0adata], 
                       label="scanpyID", 
                       keys=['D3A0','D5A0'])
D3A0t

D3At = anndata.concat([D3Aadata,D5A3adata,D5Aadata], 
                      label="scanpyID", 
                      keys=['D3A','D5A3','D5A'])
D3At


# In[91]:


n = [D3Dt,D3A0t,D3At]
for i in n:
    i.obs_names_make_unique()


# In[92]:


n = [D3Dt,D3A0t,D3At]
for i in n:
    print(sc.pl.highest_expr_genes(i, n_top=20))


# In[95]:


n = [D3Dt,D3A0t,D3At]
for i in n:
    sc.pp.calculate_qc_metrics(i, inplace=True, log1p=True)
    i.var["mt"] = i.var_names.str.startswith("MT-")
    sc.pp.calculate_qc_metrics(i, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)


# In[96]:


n = [D3Dt,D3A0t,D3At]
for i in n:
    sc.pl.violin(i,["n_genes_by_counts"],jitter=0.4,log=True,multi_panel=False)
    sc.pl.violin(i,["total_counts"],jitter=0.4,log=True,multi_panel=False)
    sc.pl.violin(i,["pct_counts_mt"],jitter=0.4,log=True,multi_panel=False)


# In[97]:


n = [D3Dt,D3A0t,D3At]
for i in n:
    sc.pl.violin(i,["n_genes_by_counts"],jitter=0.4,groupby='scanpyID',log=True,multi_panel=False)
    sc.pl.violin(i,["total_counts"],jitter=0.4,groupby='scanpyID',log=True,multi_panel=False)
    sc.pl.violin(i,["pct_counts_mt"],jitter=0.4,groupby='scanpyID',log=True,multi_panel=False)


# In[98]:


n = [D3Dt,D3A0t,D3At]
for i in n:
    i.layers["counts"] = i.X.copy()


# In[99]:


n = [D3Dt,D3A0t,D3At]
for i in n:
    sc.pp.normalize_total(i, target_sum=1e4)


# In[100]:


n = [D3Dt,D3A0t,D3At]
for i in n:
    sc.pp.log1p(i)


# In[101]:


n = [D3Dt,D3A0t,D3At]
for i in n:
    sc.pp.highly_variable_genes(i, min_mean=0.0125, max_mean=3, min_disp=0.5)


# In[102]:


n = [D3Dt,D3A0t,D3At]
for i in n:
    sc.pl.highly_variable_genes(i)


# In[103]:


n = [D3Dt,D3A0t,D3At]
for i in n:
    i.raw = i.copy()


# In[104]:


n = [D3Dt,D3A0t,D3At]
for i in n:
    i = i[:, i.var.highly_variable]


# In[105]:


n = [D3Dt,D3A0t,D3At]
for i in n:
    sc.pp.scale(i, max_value=10,zero_center=False)
    sc.tl.pca(i, svd_solver="arpack")
    sc.pl.pca(i, color=['scanpyID'])


# In[106]:


n = [D3Dt,D3A0t,D3At]
for i in n:
    sc.pl.pca_variance_ratio(i, log=True)


# ### PIP ONLY

# In[107]:


n = [D3Dt,D3A0t,D3At]
for i in n:
    sc.pp.neighbors(i, n_neighbors=30, n_pcs=11)


# In[108]:


n = [D3Dt,D3A0t,D3At]
for i in n:
    sc.tl.umap(i)


# In[109]:


n = [D3Dt,D3A0t,D3At]
for i in n:
    sc.pl.umap(i, color=['Sample','celltype','Annotation'])


# In[110]:


D3Dt.write('adataD3Dt.h5ad')
D3A0t.write('adataD3A0t.h5ad')
D3At.write('adataD3At.h5ad')


# # Palantir Pseudotime Calculation

# ### PIP only

# In[111]:


D3Dt=sc.read_h5ad('adataD3Dt.h5ad')
D3A0t=sc.read_h5ad('adataD3A0t.h5ad')
D3At=sc.read_h5ad('adataD3At.h5ad')


# In[112]:


import scanpy.external as sce
n=[D3Dt,D3A0t,D3At]
for i in n:
    sce.tl.palantir(i, n_components=11, knn=30)


# In[113]:


n=[D3Dt,D3A0t,D3At]
for i in n:
    print(pd.crosstab(i.obs['Sample'], i.obs['celltype']))
    sc.tl.tsne(i, n_pcs=2, use_rep="X_palantir_multiscale", perplexity=150)
    sc.pl.tsne(i, color=["celltype",'Sample','Annotation'])


# In[114]:


n=[D3Dt,D3A0t,D3At]
for i in n:
    g='TEAD1'
    sc.pl.tsne(i, gene_symbols=[g], layer="palantir_imp", color=[g])


# In[124]:


print(D3Dt.obs[D3Dt.obs['Sample'] == 'D3D']['celltype'].head(20))
print('-------------------------------------------------------')
print(D3A0t.obs[D3A0t.obs['Sample'] == 'D5A0']['celltype'].head(10))
print('-------------------------------------------------------')
print(D3At.obs[D3At.obs['Sample'] == 'D5A']['celltype'].head(10))

adata.obs[adata.obs['Sample']=='D5D'][adata.obs[adata.obs['Sample']=='D5D']['celltype']=='HYPO']
# In[125]:


pr_resD3Dt = sce.tl.palantir_results(
    D3Dt,
    early_cell='AAAAAAGTGGCGTTAT',
    #terminal_states=['AAAAAAACACGATGGA','AAAAAATCGTTATTTA','AAAAAATCGTTATTTA'],
    ms_data="X_palantir_multiscale",
    num_waypoints=500,
)

pr_resD3A0t = sce.tl.palantir_results(
    D3A0t,
    early_cell='AAAAAAAAGAATATCA',
    #terminal_states=['AAAAACAGCGGGTCCA','AAAAACCAGACGAAGT'],
    ms_data="X_palantir_multiscale",
    num_waypoints=500,
)

pr_resD3At = sce.tl.palantir_results(
    D3At,
    early_cell='AAAAAAAAAATCCTGT',
    #terminal_states=['AAAAAAGAGGAGGTGT','AAAAAAAACGTTCCAA',],
    ms_data="X_palantir_multiscale",
    num_waypoints=500,
)


# In[126]:


D3Dt.obs['palantir_pseudotime'] = pr_resD3Dt.pseudotime
D3A0t.obs['palantir_pseudotime'] = pr_resD3A0t.pseudotime
D3At.obs['palantir_pseudotime'] = pr_resD3At.pseudotime


# In[127]:


n=[D3Dt,D3A0t,D3At]
for i in n:
    sc.pl.embedding(i, basis="tsne", color=['Sample',"celltype", "palantir_pseudotime"])


# In[128]:


D3Dt.write('D3DtPalantirPIP.h5ad')
D3A0t.write('D3A0tPalantirPIP.h5ad')
D3At.write('D3AtPalantirPIP.h5ad')


# # scVELO

# ## Run VELO.slurm
#!/data/leuven/351/vsc35163/miniconda3/envs/scvelo/bin/python
import numpy as np
import pandas as pd
import matplotlib.pyplot as pl
import scanpy as sc
import igraph
import scvelo as scv
import loompy as lmp
import anndata
import os
os.chdir("/staging/leuven/stg_00041/Sam/PIPseq1/CellRank")
os.getcwd()

scv.settings.verbosity = 3
anndata.settings.allow_write_nullable_strings = True

D3Dt=sc.read_h5ad('D3DtPalantirPIP.h5ad')
D3A0t=sc.read_h5ad('D3A0tPalantirPIP.h5ad')
D3At=sc.read_h5ad('D3AtPalantirPIP.h5ad')

D3D = D3Dt[D3Dt.obs['Sample'] == 'D3D']
D3A0 = D3A0t[D3A0t.obs['Sample'] == 'D3A0']
D3A = D3At[D3At.obs['Sample'] == 'D3A']
D5D = D3Dt[D3Dt.obs['Sample'] == 'D5D']
D5A0 = D3A0t[D3A0t.obs['Sample'] == 'D5A0']
D5A3 = D3At[D3At.obs['Sample'] == 'D5A3']
D5A5 = D3Dt[D3Dt.obs['Sample'] == 'D5A5']
D5A = D3At[D3At.obs['Sample'] == 'D5A']

VelD3D = sc.read_loom('/staging/leuven/stg_00041/Sam/PIPseq1/Velocity/velocyto_D3D/starsolo_sorted_RFOLK.loom')
VelD3A0 = sc.read_loom('/staging/leuven/stg_00041/Sam/PIPseq1/Velocity/velocyto_D3A0/starsolo_sorted_002RS.loom')
VelD3A = sc.read_loom('/staging/leuven/stg_00041/Sam/PIPseq1/Velocity/velocyto_D3A/starsolo_sorted_XY8Z2.loom')
VelD5D = sc.read_loom('/staging/leuven/stg_00041/Sam/PIPseq1/Velocity/velocyto_D5D/starsolo_sorted_D68OP.loom')
VelD5A0 = sc.read_loom('/staging/leuven/stg_00041/Sam/PIPseq1/Velocity/velocyto_D5A0/starsolo_sorted_DQD36.loom')
VelD5A3 = sc.read_loom('/staging/leuven/stg_00041/Sam/PIPseq1/Velocity/velocyto_D5A3/starsolo_sorted_5QWJ4.loom')
VelD5A5 = sc.read_loom('/staging/leuven/stg_00041/Sam/PIPseq1/Velocity/velocyto_D5A5/starsolo_sorted_HM4AR.loom')
VelD5A = sc.read_loom('/staging/leuven/stg_00041/Sam/PIPseq1/Velocity/velocyto_D5A/starsolo_sorted_CM50N.loom')
VelDMSO = sc.read_loom('/staging/leuven/stg_00041/Sam/MO3-analysis/velocity/velocyto_DMSO/D5-GEX-counts_DMSO.loom')
VelACBI1 = sc.read_loom('/staging/leuven/stg_00041/Sam/MO3-analysis/velocity/velocyto_BAFi/D5-GEX-counts_BAFi.loom')

velD3D=scv.utils.merge(D3D, VelD3D, id_length=16)
velD3A0=scv.utils.merge(D3A0, VelD3A0, id_length=16)
velD3A=scv.utils.merge(D3A, VelD3A, id_length=16)
velD5D=scv.utils.merge(D5D, VelD5D, id_length=16)
velD5A0=scv.utils.merge(D5A0, VelD5A0, id_length=16)
velD5A3=scv.utils.merge(D5A3, VelD5A3, id_length=16)
velD5A5=scv.utils.merge(D5A5, VelD5A5, id_length=16)
velD5A=scv.utils.merge(D5A, VelD5A, id_length=16)

velD3D.write('velD3D2.h5ad')
velD3A0.write('velD3A02.h5ad')
velD3A.write('velD3A2.h5ad')
velD5D.write('velD5D2.h5ad')
velD5A0.write('velD5A02.h5ad')
velD5A3.write('velD5A32.h5ad')
velD5A5.write('velD5A52.h5ad')
velD5A.write('velD5A2.h5ad')

veloD3Dt = sc.concat([velD3D, velD5D, velD5A5], label='veloID', join='inner')
veloD3A0t = sc.concat([velD3A0, velD5A0], label='veloID', join='inner')
veloD3At = sc.concat([velD3A, velD5A, velD5A3], label='veloID', join='inner')

n = [veloD3Dt, veloD3A0t, veloD3At]
for i in n:
    scv.pp.filter_genes(i, min_shared_counts=20)
    scv.pp.normalize_per_cell(i)
    sc.pp.log1p(i)
    sc.pp.highly_variable_genes(i, n_top_genes=2000)
    sc.tl.pca(i)
    sc.pp.neighbors(i, n_pcs=11, n_neighbors=30, random_state=0)
    scv.pp.moments(i, n_pcs=None, n_neighbors=None)
    scv.tl.recover_dynamics(i, n_jobs=8)
    scv.tl.velocity(i, mode="dynamical")

veloD3Dt.write('veloD3Dt.h5ad')
veloD3A0t.write('veloD3A0t.h5ad')
veloD3At.write('veloD3At.h5ad')
# # Set up Kernels: The real start Cellrank

# In[7]:


D3Dt=sc.read_h5ad('D3DtPalantirPIP.h5ad')
D3A0t=sc.read_h5ad('D3A0tPalantirPIP.h5ad')
D3At=sc.read_h5ad('D3AtPalantirPIP.h5ad')

veloD3Dt= sc.read_h5ad('veloD3Dt.h5ad')
veloD3A0t= sc.read_h5ad('veloD3A0t.h5ad')
veloD3At= sc.read_h5ad('veloD3At.h5ad')


# ## CellRank Meets Pseudotime

# In[8]:


vkD3Dt = cr.kernels.VelocityKernel(veloD3Dt)
vkD3A0t = cr.kernels.VelocityKernel(veloD3A0t)
vkD3At = cr.kernels.VelocityKernel(veloD3At)
n=[vkD3Dt, vkD3A0t, vkD3At]
for i in n:
    i.compute_transition_matrix()


# In[9]:


n=[vkD3Dt, vkD3A0t, vkD3At]
for i in n:
    i.plot_projection(basis="tsne",
                   color=['Day','celltype','Sample'],
                   legend_loc ='right',
                   recompute=True)

n=[veloD3Dt, veloD3A0t, veloD3At]
for i in n:
    top_genes = i.var["fit_likelihood"].sort_values(ascending=False).index
    scv.pl.scatter(i, basis=top_genes[:10], ncols=5, frameon=False)
# In[10]:


n=[veloD3Dt, veloD3A0t, veloD3At]
for i in n:
    sc.tl.diffmap(i)


# In[11]:


n=[veloD3Dt, veloD3A0t, veloD3At]
for i in n:
    print(i.obsm['X_diffmap'][:, 3].argmax())


# In[12]:


root_ixsD = 1419  # has been found using `adata.obsm['X_diffmap'][:, 3].argmax()`
scv.pl.scatter(
    veloD3Dt,
    basis="diffmap",
    c=["celltype", root_ixsD],
    legend_loc="right",
    components=["2, 3"],
)

veloD3Dt.uns["iroot"] = root_ixsD

root_ixs0 = 138  # has been found using `adata.obsm['X_diffmap'][:, 3].argmax()`
scv.pl.scatter(
    veloD3A0t,
    basis="diffmap",
    c=["celltype", root_ixs0],
    legend_loc="right",
    components=["2, 3"],
)

veloD3A0t.uns["iroot"] = root_ixs0

root_ixsA = 971  # has been found using `adata.obsm['X_diffmap'][:, 3].argmax()`
scv.pl.scatter(
    veloD3At,
    basis="diffmap",
    c=["celltype", root_ixsA],
    legend_loc="right",
    components=["2, 3"],
)

veloD3At.uns["iroot"] = root_ixsA


# In[13]:


n=[veloD3Dt, veloD3A0t, veloD3At]
for i in n:
    sc.tl.dpt(i)
    sc.pl.embedding(
        i,
        basis="tsne",
        color=["dpt_pseudotime", "palantir_pseudotime",'celltype','Sample'],
        color_map="gnuplot2")


# In[14]:


pkD3Dt = cr.kernels.PseudotimeKernel(veloD3Dt, time_key="palantir_pseudotime")
pkD3A0t = cr.kernels.PseudotimeKernel(veloD3A0t, time_key="palantir_pseudotime")
pkD3At = cr.kernels.PseudotimeKernel(veloD3At, time_key="palantir_pseudotime")

n=[pkD3Dt, pkD3A0t, pkD3At]
for i in n:
    i.compute_transition_matrix()


# In[15]:


n=[pkD3Dt, pkD3A0t, pkD3At]
for i in n:
    i.plot_projection(basis="palantir_multiscale",
                   color=['Day','celltype','Sample'],
                   legend_loc ='right',
                    #figsize=(5,5),
                   recompute=True)


# In[22]:


pkD3Dt.plot_projection(basis="tsne",
                   color=['Day','celltype','Sample'],
                   legend_loc ='right',
                    #figsize=(5,5),
                   recompute=True,
                      save='D3Dt-trajectoryTSNE.svg')

pkD3A0t.plot_projection(basis="tsne",
                   color=['Day','celltype','Sample'],
                   legend_loc ='right',
                    #figsize=(5,5),
                   recompute=True,
                      save='D3A0t-trajectoryTSNE.svg')

pkD3At.plot_projection(basis="tsne",
                   color=['Day','celltype','Sample'],
                   legend_loc ='right',
                    #figsize=(5,5),
                   recompute=True,
                      save='D3At-trajectoryTSNE.svg')

pkD3Dt.plot_projection(basis="umap",
                   color=['Day','celltype','Sample'],
                   legend_loc ='right',
                    #figsize=(5,5),
                   recompute=True,
                      save='D3Dt-trajectoryUMAP.svg')

pkD3A0t.plot_projection(basis="umap",
                   color=['Day','celltype','Sample'],
                   legend_loc ='right',
                    #figsize=(5,5),
                   recompute=True,
                      save='D3A0t-trajectoryUMAP.svg')

pkD3At.plot_projection(basis="umap",
                   color=['Day','celltype','Sample'],
                   legend_loc ='right',
                    #figsize=(5,5),
                   recompute=True,
                      save='D3At-trajectoryUMAP.svg')

pkD3Dt.plot_projection(basis="palantir_multiscale",
                   color=['Day','celltype','Sample'],
                   legend_loc ='right',
                    #figsize=(5,5),
                   recompute=True,
                      save='D3Dt-trajectoryPALAN.svg')

pkD3A0t.plot_projection(basis="palantir_multiscale",
                   color=['Day','celltype','Sample'],
                   legend_loc ='right',
                    #figsize=(5,5),
                   recompute=True,
                      save='D3A0t-trajectoryPALAN.svg')

pkD3At.plot_projection(basis="palantir_multiscale",
                   color=['Day','celltype','Sample'],
                   legend_loc ='right',
                    #figsize=(5,5),
                   recompute=True,
                      save='D3At-trajectoryPALAN.svg')


# ## CellRank Pseudotime > Estimators

# ### Cell states

# In[16]:


gD = cr.estimators.GPCCA(pkD3Dt)
print(gD)

g0 = cr.estimators.GPCCA(pkD3A0t)
print(gD)

gA = cr.estimators.GPCCA(pkD3At)
print(gA)


# In[17]:


n= [gD, g0, gA]
for i in n:
    i.compute_schur()
    i.plot_spectrum(real_only=True)


# In[18]:


n = 10
for i in range (1,n):
    print('---------------------------------------------------------')
    print(i)
    gD.compute_macrostates(n_states=i, cluster_key="celltype")
    gD.plot_macrostates(which="all", legend_loc="right", s=100)
    gD.plot_macrostate_composition(key="Sample", figsize=(7, 4))
    print('---------------------------------------------------------')


# In[19]:


n = 10
for i in range (1,n):
    print('---------------------------------------------------------')
    print(i)
    g0.compute_macrostates(n_states=i, cluster_key="celltype")
    g0.plot_macrostates(which="all", legend_loc="right", s=100)
    g0.plot_macrostate_composition(key="Sample", figsize=(7, 4))
    print('---------------------------------------------------------')


# In[20]:


n = 10
for i in range (1,n):
    print('---------------------------------------------------------')
    print(i)
    gA.compute_macrostates(n_states=i, cluster_key="celltype")
    gA.plot_macrostates(which="all", legend_loc="right", s=100)
    gA.plot_macrostate_composition(key="Sample", figsize=(7, 4))
    print('---------------------------------------------------------')


# In[21]:


gD.compute_macrostates(n_states=8, cluster_key="celltype")
g0.compute_macrostates(n_states=5, cluster_key="celltype")
gA.compute_macrostates(n_states=6, cluster_key="celltype")


# In[47]:


gD.plot_macrostates(which="all", legend_loc="right",basis='tsne', s=100, save='D3DtmacrostatesTSNE.svg')
gD.plot_macrostates(which="all", legend_loc="right",basis='umap', s=100, save='D3DtmacrostatesUMAP.svg')
gD.plot_macrostates(which="all", legend_loc="right",basis='palantir_multiscale', s=100, save='D3DtmacrostatesPALAN.svg')
gD.plot_macrostate_composition(key="Sample", figsize=(5, 3), save='D3DtmacroCon.svg')
print('---------------------------------------------------------')
g0.plot_macrostates(which="all", legend_loc="right",basis='tsne', s=100, save='D3A0tmacrostatesTSNE.svg')
g0.plot_macrostates(which="all", legend_loc="right",basis='umap', s=100, save='D3A0tmacrostatesUMAP.svg')
g0.plot_macrostates(which="all", legend_loc="right",basis='palantir_multiscale', s=100, save='D3A0tmacrostatesPALAN.svg')
g0.plot_macrostate_composition(key="Sample", figsize=(5, 3), save='D3A0tmacroCon.svg')
print('---------------------------------------------------------')
gA.plot_macrostates(which="all", legend_loc="right",basis='tsne', s=100, save='D3AtmacrostatesTSNE.svg')
gA.plot_macrostates(which="all", legend_loc="right",basis='umap', s=100, save='D3AtmacrostatesUMAP.svg')
gA.plot_macrostates(which="all", legend_loc="right",basis='palantir_multiscale', s=100, save='D3AtmacrostatesPALAN.svg')
gA.plot_macrostate_composition(key="Sample", figsize=(5, 3), save='D3AtmacroCon.svg')
print('---------------------------------------------------------')


# In[24]:


n=[gD, g0, gA]
for i in n:
    i.plot_coarse_T(annotate=False)


# In[25]:


n=[gD, g0, gA]
for i in n:
    i.predict_terminal_states()
    i.plot_macrostates(which="terminal", legend_loc="right", s=100)


# In[26]:


n=[veloD3Dt, veloD3A0t, veloD3At]
for i in n:
    sc.pl.embedding(i,basis="umap",color=["TEAD1", "GATA2", "POU5F1",'NANOG'],ncols=4,size=50)


# In[27]:


gD.set_terminal_states(states=["EPI_1",'EPI_4','TE','missTE_1','missTE_3'])
gD.plot_macrostates(which="terminal", legend_loc="right", s=100)


# In[28]:


g0.set_terminal_states(states=["EPI_3",'TE','missTE'])
g0.plot_macrostates(which="terminal", legend_loc="right", s=100)


# In[29]:


gA.set_terminal_states(states=['missTE','TE_1','TE_2'])
gA.plot_macrostates(which="terminal", legend_loc="right", s=100)


# In[30]:


n=[gD, g0, gA]
for i in n:
    i.predict_initial_states(allow_overlap=True)
    i.plot_macrostates(which="initial", s=100)


# In[31]:


gD.set_initial_states(states=['EPI_2'])
gD.plot_macrostates(which="initial", legend_loc="right", s=100)


# In[32]:


g0.set_initial_states(states=['EPI_2'])
g0.plot_macrostates(which="initial", legend_loc="right", s=100)


# In[33]:


gA.set_initial_states(states=['EPI_3'])
gA.plot_macrostates(which="initial", legend_loc="right", s=100)


# ### Cell fates

# In[34]:


n=[gD, g0, gA]
for i in n:
    i.compute_fate_probabilities()
    i.plot_fate_probabilities(same_plot=False,
                             basis='umap')
    i.plot_fate_probabilities(same_plot=False,
                             basis='tsne')


# In[35]:


n=[gD, g0, gA]
for i in n:
    i.plot_fate_probabilities(same_plot=True,
                             basis='umap')
    i.plot_fate_probabilities(same_plot=True,
                             basis='tsne')


# In[36]:


gD.plot_fate_probabilities(same_plot=True, basis='umap', save='D3DtfateprobTSNE.svg')
gD.plot_fate_probabilities(same_plot=True, basis='tsne', save='D3DtfateprobUMAP.svg')
gD.plot_fate_probabilities(same_plot=True, basis='palantir_multiscale', save='D3DtfateprobPALAN.svg')

g0.plot_fate_probabilities(same_plot=True, basis='umap', save='D3A0tfateprobTSNE.svg')
g0.plot_fate_probabilities(same_plot=True, basis='tsne', save='D3A0tfateprobUMAP.svg')
g0.plot_fate_probabilities(same_plot=True, basis='palantir_multiscale', save='D3A0tfateprobPALAN.svg')

gA.plot_fate_probabilities(same_plot=True, basis='umap', save='D3AtfateprobTSNE.svg')
gA.plot_fate_probabilities(same_plot=True, basis='tsne', save='D3AtfateprobUMAP.svg')
gA.plot_fate_probabilities(same_plot=True, basis='palantir_multiscale', save='D3AtfateprobPALAN.svg')


# #### RUN VELO.SLURN
#!/data/leuven/351/vsc35163/miniconda3/envs/scvelo/bin/python
import numpy as np
import pandas as pd
import matplotlib.pyplot as pl
import scanpy as sc
import igraph
import scvelo as scv
import loompy as lmp
import anndata
import os
os.chdir("/staging/leuven/stg_00041/Sam/PIPseq1/CellRank/DMSO")
os.getcwd()

scv.settings.verbosity = 3
anndata.settings.allow_write_nullable_strings = True

D3Dt=sc.read_h5ad('D3-5DtPalantirPIP.h5ad')

D3D = D3Dt[D3Dt.obs['Sample'] == 'D3D']
D5D = D3Dt[D3Dt.obs['Sample'] == 'D5D']

VelD3D = sc.read_loom('/staging/leuven/stg_00041/Sam/PIPseq1/Velocity/velocyto_D3D/starsolo_sorted_RFOLK.loom')
VelD5D = sc.read_loom('/staging/leuven/stg_00041/Sam/PIPseq1/Velocity/velocyto_D5D/starsolo_sorted_D68OP.loom')

velD3D=scv.utils.merge(D3D, VelD3D, id_length=16)
velD5D=scv.utils.merge(D5D, VelD5D, id_length=16)

velD3D.write('velD3D2.h5ad')
velD5D.write('velD5D2.h5ad')

veloD3Dt = sc.concat([velD3D, velD5D], label='veloID', join='inner')

scv.pp.filter_genes(veloD3Dt, min_shared_counts=20)
scv.pp.normalize_per_cell(veloD3Dt)
sc.pp.log1p(veloD3Dt)
sc.pp.highly_variable_genes(veloD3Dt, n_top_genes=2000)
sc.tl.pca(veloD3Dt)
sc.pp.neighbors(veloD3Dt, n_pcs=11, n_neighbors=30, random_state=0)
scv.pp.moments(veloD3Dt, n_pcs=None, n_neighbors=None)
scv.tl.recover_dynamics(veloD3Dt, n_jobs=8)
scv.tl.velocity(veloD3Dt, mode="dynamical")

veloD3Dt.write('veloD3-5Dt.h5ad')