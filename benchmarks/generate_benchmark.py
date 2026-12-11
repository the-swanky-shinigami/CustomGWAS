import nbformat as nbf

nb = nbf.v4.new_notebook()

nb['cells'] = [
    nbf.v4.new_markdown_cell("""\
# 🚀 GWAS Performance Benchmark Suite
Comparing the execution times, memory scaling, and mathematical parity of **CustomGWAS** against the raw C++ **PLINK 1.9** binary.

## 1. Goal
1. Prove **Mathematical Parity**: Does CustomGWAS math exactly equal PLINK? ($R^2 = 1.0$)
2. Prove **Scalability**: How does memory use scale with 50k, 500k, and 2M SNPs?
"""),
    
    nbf.v4.new_code_cell("""\
import os, subprocess, time, tracemalloc
import pandas as pd
import numpy as np
import plotly.graph_objects as go
from scipy import stats

DATASETS = [
    {'name': 'BAAP 50k',   'prefix': 'BAAP_50k',   'snps': 50377},
    {'name': 'BAAP 500k',  'prefix': 'BAAP_500k',  'snps': 501230},
    {'name': 'BAAP 2M',    'prefix': 'BAAP_clean', 'snps': 2000735}
]

# Temporary arrays to hold benchmarking results
results = {
    'Dataset': [],
    'SNPs': [],
    'PLINK_Time_sec': [],
    'PLINK_Mem_MB': [],
    'CustomGWAS_Time_sec': [],
    'CustomGWAS_Mem_MB': []
}
"""),
    
    nbf.v4.new_markdown_cell("## 2. Core Execution Kernels"),
    
    nbf.v4.new_code_cell("""\
def run_plink(dataset_prefix, threads=1):
    cwd = os.getcwd()
    cmd = [
        '/usr/bin/time', '-l', 
        './plink', '--bfile', dataset_prefix, '--pheno', 'pheno_plink.txt',
        '--linear', '--allow-no-sex', '--out', f'benchmark_out_{dataset_prefix}',
        '--threads', str(threads)
    ]
    
    start_time = time.time()
    res = subprocess.run(cmd, capture_output=True, text=True)
    end_time = time.time()
    
    # Parse memory from time -l (Mac format)
    # Output is on stderr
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
# CustomGWAS Minimal Python Runner (Naive GLM Vectorized)
# ---------------------------------------------------------
from pandas_plink import read_plink1_bin

def run_custom_gwas(dataset_prefix):
    # Start tracker exclusively for this python scope
    tracemalloc.start()
    start_time = time.time()
    
    # 1. Load Genotypes
    geno_path = f"{dataset_prefix}.bed"
    G = read_plink1_bin(geno_path, verbose=False)
    G_vals = G.values
    
    # 2. Load Phenotypes
    pheno_df = pd.read_csv('pheno_benchmark.csv').set_index('Sample_ID')
    Y = pheno_df['Mn1_AWD_Grain'].values
    
    # Missing phenotypic replacement safely
    y_mask = ~np.isnan(Y)
    Y_clean = Y[y_mask]
    G_clean = G_vals[y_mask, :]
    
    # 3. Vectorized FWL OLS Math (Exactly as used in CustomGWAS)
    n = Y_clean.shape[0]
    Y_centered = Y_clean - np.mean(Y_clean)
    
    # Impute missing genotypes with mean linearly
    col_means = np.nanmean(G_clean, axis=0, keepdims=True)
    inds = np.where(np.isnan(G_clean))
    G_clean[inds] = np.take(col_means[0], inds[1])
    
    G_centered = G_clean - np.mean(G_clean, axis=0, keepdims=True)
    
    Y_var = np.sum(Y_centered**2)
    G_var = np.sum(G_centered**2, axis=0)
    
    cov = np.dot(Y_centered, G_centered)
    beta = cov / G_var
    
    rss = Y_var - (cov**2) / G_var
    mse = rss / (n - 2)
    se = np.sqrt(mse / G_var)
    
    t_stat = beta / se
    p_vals = 2 * stats.t.sf(np.abs(t_stat), df=n-2)
    
    end_time = time.time()
    _, peak_mem_bytes = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    
    wall_time = end_time - start_time
    mem_mb = peak_mem_bytes / (1024 * 1024)
    
    # Save p-vals for correlation
    out_df = pd.DataFrame({'SNP': G.snp.values, 'P': p_vals})
    out_df.to_csv(f"custom_out_{dataset_prefix}.csv", index=False)
    
    G_clean = None
    G_vals = None
    G = None
    import gc; gc.collect()
    
    return wall_time, mem_mb
"""),
    
    nbf.v4.new_markdown_cell("## 3. Run Benchmark Suite"),
    
    nbf.v4.new_code_cell("""\
print("Initializing Benchmark...")

for dt in DATASETS:
    print(f"\\nEvaluating {dt['name']}...")
    
    p_time, p_mem = run_plink(dt['prefix'])
    print(f" > PLINK:      {p_time:.2f}s | {p_mem:.2f} MB")
    
    c_time, c_mem = run_custom_gwas(dt['prefix'])
    print(f" > CustomGWAS: {c_time:.2f}s | {c_mem:.2f} MB")
    
    results['Dataset'].append(dt['name'])
    results['SNPs'].append(dt['snps'])
    results['PLINK_Time_sec'].append(p_time)
    results['PLINK_Mem_MB'].append(p_mem)
    results['CustomGWAS_Time_sec'].append(c_time)
    results['CustomGWAS_Mem_MB'].append(c_mem)

df_res = pd.DataFrame(results)
"""),
    
    nbf.v4.new_markdown_cell("## 4. Analytical Visualization"),
    
    nbf.v4.new_code_cell("""\
# --- 1. Memory Scalability Plot ---
fig1 = go.Figure()
fig1.add_trace(go.Scatter(x=df_res['SNPs'], y=df_res['PLINK_Mem_MB'], mode='lines+markers', name='PLINK (C++)'))
fig1.add_trace(go.Scatter(x=df_res['SNPs'], y=df_res['CustomGWAS_Mem_MB'], mode='lines+markers', name='CustomGWAS (Python)'))
fig1.update_layout(title="Peak Memory Ceiling (Scalability)", xaxis_title="Total SNPs Processed", yaxis_title="Peak Memory (MB)", template="plotly_white")
fig1.show()

# --- 2. Compute Time Plot ---
fig2 = go.Figure()
fig2.add_trace(go.Scatter(x=df_res['SNPs'], y=df_res['PLINK_Time_sec'], mode='lines+markers', name='PLINK (C++)'))
fig2.add_trace(go.Scatter(x=df_res['SNPs'], y=df_res['CustomGWAS_Time_sec'], mode='lines+markers', name='CustomGWAS (Python)'))
fig2.update_layout(title="End-to-End Compute Time", xaxis_title="Total SNPs Processed", yaxis_title="Elapsed Time (Seconds)", template="plotly_white")
fig2.show()

# --- 3. Parity Scatter Plot ---
# We load the largest dataset outputs (2M) to prove exact matching
print("Loading Outputs for Correlation Proving...")
plink_res = pd.read_csv('benchmark_out_BAAP_clean.assoc.linear', delim_whitespace=True)
custom_res = pd.read_csv('custom_out_BAAP_clean.csv')

# Drop NA and align
merged = plink_res.merge(custom_res, on='SNP')
merged = merged.dropna(subset=['P_x', 'P_y']) # x is plink, y is custom

# Computing log10 cleanly
plink_log = -np.log10(merged['P_x'] + 1e-300)
custom_log = -np.log10(merged['P_y'] + 1e-300)

r2 = stats.pearsonr(plink_log, custom_log)[0] ** 2

fig3 = go.Figure()
fig3.add_trace(go.Scattergl(x=plink_log, y=custom_log, mode='markers',
                            marker=dict(color='rgba(25, 118, 210, 0.4)', size=5),
                            name=f"R² = {r2:.6f}"))
fig3.add_trace(go.Scatter(x=[0, np.max(plink_log)], y=[0, np.max(plink_log)], mode='lines', name='Perfect Alignment / Parity', line=dict(color='black', dash='dash')))

fig3.update_layout(title=f"Mathematical Parity Check: -log10(P) [N = {len(merged)} SNPs]",
                   xaxis_title="PLINK -log10(P)",
                   yaxis_title="CustomGWAS -log10(P)",
                   width=800, height=800, template="plotly_white")
fig3.show()
""")
]

with open('Benchmark_GWAS.ipynb', 'w') as f:
    nbf.write(nb, f)
    
print("Benchmark_GWAS.ipynb created successfully!")
