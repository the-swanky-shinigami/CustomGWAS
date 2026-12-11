import nbformat as nbf

nb = nbf.v4.new_notebook()

nb['cells'] = [
    nbf.v4.new_markdown_cell("""\
# 🚀 GWAS Performance Benchmark Suite: Phase 2 (Mixed Models)
Comparing the execution times, memory scaling, and mathematical parity of **CustomGWAS LMM** against the native C++ **GEMMA** Executable.

## 1. Goal
1. Prove **Mathematical Parity**: Does CustomGWAS LMM math exactly equal GEMMA `-lmm 1`?
2. Prove **Scalability**: How does memory use scale linearly for LMMs compared to C++?
"""),
    
    nbf.v4.new_code_cell("""\
import os, subprocess, time, tracemalloc
import pandas as pd
import numpy as np
import plotly.graph_objects as go
from scipy import stats

# Re-use the dataset pointers
DATASETS = [
    {'name': 'BAAP 50k',   'prefix': 'BAAP_50k',   'snps': 50377},
    {'name': 'BAAP 500k',  'prefix': 'BAAP_500k',  'snps': 501230}
]

# Temporary arrays to hold benchmarking results
results = {
    'Dataset': [],
    'SNPs': [],
    'GEMMA_Time_sec': [],
    'GEMMA_Mem_MB': [],
    'CustomGWAS_Time_sec': [],
    'CustomGWAS_Mem_MB': []
}
"""),
    
    nbf.v4.new_markdown_cell("## 2. Core Execution Kernels"),
    
    nbf.v4.new_code_cell("""\
def run_gemma(dataset_prefix):
    cwd = os.getcwd()
    
    # 1. Compute Centered Kinship Matrix (-gk 1)
    # Output goes to output/prefix_kin.cXX.txt
    cmd_kin = [
        './GEMMA/bin/gemma', '-bfile', dataset_prefix, '-p', 'pheno_gemma.txt',
        '-gk', '1', '-o', f'{dataset_prefix}_kin'
    ]
    subprocess.run(cmd_kin, capture_output=True)
    
    # 2. Run LMM (-lmm 1) using Wald Test
    cmd_lmm = [
        '/usr/bin/time', '-l', 
        './GEMMA/bin/gemma', '-bfile', dataset_prefix, '-p', 'pheno_gemma.txt',
        '-k', f'output/{dataset_prefix}_kin.cXX.txt', '-lmm', '1', '-o', f'{dataset_prefix}_lmm'
    ]
    
    start_time = time.time()
    res = subprocess.run(cmd_lmm, capture_output=True, text=True)
    end_time = time.time()
    
    # Parse memory from time -l (Mac format)
    peak_mem_bytes = 0
    for line in res.stderr.split('\\n'):
        if 'maximum resident set size' in line:
            parts = line.strip().split()
            peak_mem_bytes = int(parts[0])
            break
            
    wall_time = end_time - start_time
    mem_mb = peak_mem_bytes / (1024 * 1024)
    return wall_time, mem_mb

# ---------------------------------------------------------
# CustomGWAS Minimal LMM Runner (Using native pipeline methods)
# ---------------------------------------------------------
from pandas_plink import read_plink1_bin
import test_pipeline_v3 as cp

def run_custom_lmm(dataset_prefix):
    tracemalloc.start()
    start_time = time.time()
    
    # 1. Load Genotypes
    geno_path = f"{dataset_prefix}.bed"
    G = read_plink1_bin(geno_path, verbose=False)
    G_vals = G.values
    
    # 2. Load Phenotypes
    pheno_df = pd.read_csv('pheno_benchmark.csv').set_index('Sample_ID')
    Y = pheno_df['Mn1_AWD_Grain'].values
    
    # Filter NAs
    y_mask = ~np.isnan(Y)
    Y_clean = Y[y_mask]
    G_clean = G_vals[y_mask, :]
    
    # 3. CustomGWAS Core LMM Architecture
    PCs = np.zeros((len(Y_clean), 0))
    
    # We must mock snp_metadata matching pandas_plink indexing
    snp_metadata = pd.DataFrame({
        'snp': G.snp.values,
        'chrom': G.chrom.values,
        'pos': G.pos.values
    })
    
    # Run exact Native CustomGWAS LMM Pipeline Module
    p_vals, b_out, se_out = cp.run_gwas_lmm(G_clean, Y_clean, PCs, snp_metadata, loco=False)
    
    end_time = time.time()
    _, peak_mem_bytes = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    
    wall_time = end_time - start_time
    mem_mb = peak_mem_bytes / (1024 * 1024)
    
    # Save Custom outputs
    out_df = pd.DataFrame({'SNP': G.snp.values, 'P': p_vals})
    out_df.to_csv(f"custom_lmm_{dataset_prefix}.csv", index=False)
    
    G_clean = None; G_vals = None; G = None
    import gc; gc.collect()
    
    return wall_time, mem_mb
"""),
    
    nbf.v4.new_markdown_cell("## 3. Run Benchmark Suite (LMM)"),
    
    nbf.v4.new_code_cell("""\
print("Initializing LMM Benchmark...")

for dt in DATASETS:
    print(f"\\nEvaluating {dt['name']}...")
    
    g_time, g_mem = run_gemma(dt['prefix'])
    print(f" > GEMMA LMM:  {g_time:.2f}s | {g_mem:.2f} MB")
    
    c_time, c_mem = run_custom_lmm(dt['prefix'])
    print(f" > CustomGWAS: {c_time:.2f}s | {c_mem:.2f} MB")
    
    results['Dataset'].append(dt['name'])
    results['SNPs'].append(dt['snps'])
    results['GEMMA_Time_sec'].append(g_time)
    results['GEMMA_Mem_MB'].append(g_mem)
    results['CustomGWAS_Time_sec'].append(c_time)
    results['CustomGWAS_Mem_MB'].append(c_mem)

df_res = pd.DataFrame(results)
"""),
    
    nbf.v4.new_markdown_cell("## 4. Analytical Visualization (LMM)"),
    
    nbf.v4.new_code_cell("""\
# --- 1. Memory Scalability Plot ---
fig1 = go.Figure()
fig1.add_trace(go.Scatter(x=df_res['SNPs'], y=df_res['GEMMA_Mem_MB'], mode='lines+markers', name='GEMMA (-lmm)'))
fig1.add_trace(go.Scatter(x=df_res['SNPs'], y=df_res['CustomGWAS_Mem_MB'], mode='lines+markers', name='CustomGWAS LMM'))
fig1.update_layout(title="Peak Memory Ceiling (LMM Scability)", xaxis_title="Total SNPs Processed", yaxis_title="Peak Memory (MB)", template="plotly_white")
fig1.show()

# --- 2. Compute Time Plot ---
fig2 = go.Figure()
fig2.add_trace(go.Scatter(x=df_res['SNPs'], y=df_res['GEMMA_Time_sec'], mode='lines+markers', name='GEMMA (-lmm)'))
fig2.add_trace(go.Scatter(x=df_res['SNPs'], y=df_res['CustomGWAS_Time_sec'], mode='lines+markers', name='CustomGWAS LMM'))
fig2.update_layout(title="LMM End-to-End Compute Time", xaxis_title="Total SNPs Processed", yaxis_title="Elapsed Time (Seconds)", template="plotly_white")
fig2.show()

# --- 3. Parity Correlation ---
print("Loading Outputs for Mixed Model Validation...")
# GEMMA output separates columns by tab/space. 'rs' is SNP column, 'p_wald' is p_value.
gemma_res = pd.read_csv('output/BAAP_500k_lmm.assoc.txt', sep='\\t')
custom_res = pd.read_csv('custom_lmm_BAAP_500k.csv')

merged = gemma_res.merge(custom_res, left_on='rs', right_on='SNP').dropna(subset=['p_wald', 'P'])

# Computing log10
gemma_log = -np.log10(merged['p_wald'] + 1e-300)
custom_log = -np.log10(merged['P'] + 1e-300)

r2 = stats.pearsonr(gemma_log, custom_log)[0] ** 2

fig3 = go.Figure()
fig3.add_trace(go.Scattergl(x=gemma_log, y=custom_log, mode='markers',
                            marker=dict(color='rgba(210, 25, 25, 0.4)', size=5),
                            name=f"R² = {r2:.6f}"))
fig3.add_trace(go.Scatter(x=[0, np.max(gemma_log)], y=[0, np.max(gemma_log)], mode='lines', name='Perfect Alignment', line=dict(color='black', dash='dash')))

fig3.update_layout(title=f"LMM Parity Check: GEMMA vs CustomGWAS [N = {len(merged)}]",
                   xaxis_title="GEMMA -log10(P)",
                   yaxis_title="CustomGWAS -log10(P)",
                   width=800, height=800, template="plotly_white")
fig3.show()
""")
]

with open('Benchmark_Phase2.ipynb', 'w') as f:
    nbf.write(nb, f)
    
print("Benchmark_Phase2.ipynb created successfully!")
