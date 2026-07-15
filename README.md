# MARV-analysis
# MARV-analysis- hotmap
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.gridspec as gridspec
import matplotlib.font_manager as fm
from scipy.cluster.hierarchy import linkage, leaves_list, dendrogram
from scipy.spatial.distance import pdist
from matplotlib.colors import to_rgb, LinearSegmentedColormap
import warnings
import os
import shutil

warnings.filterwarnings('ignore')


os.makedirs('/usr/share/fonts/truetype/arial', exist_ok=True)

shutil.copy('Arial.ttf', '/usr/share/fonts/truetype/arial/Arial.ttf')

shutil.copy('Arial Italic.ttf', '/usr/share/fonts/truetype/arial/Arial Italic.ttf')

import subprocess
subprocess.run(['fc-cache', '-fv'], capture_output=True)

import matplotlib
cache_dir = matplotlib.get_cachedir()
for f in os.listdir(cache_dir):
    if f.endswith('.json') or f.endswith('.cache'):
        os.remove(os.path.join(cache_dir, f))

fm._load_fontmanager(try_read_cache=False)


arial_found = [f for f in fm.findSystemFonts() if 'arial' in f.lower()]



ARIAL_PATH        = '/usr/share/fonts/truetype/arial/Arial.ttf'
ARIAL_ITALIC_PATH = '/usr/share/fonts/truetype/arial/Arial Italic.ttf'

ARIAL_NORMAL = fm.FontProperties(fname=ARIAL_PATH, size=9)
ARIAL_BOLD   = fm.FontProperties(fname=ARIAL_PATH, size=9,  weight='bold')
ARIAL_ITALIC = fm.FontProperties(fname=ARIAL_ITALIC_PATH, size=9) 
ARIAL_LABEL  = fm.FontProperties(fname=ARIAL_PATH, size=10, weight='bold')
ARIAL_TICK   = fm.FontProperties(fname=ARIAL_PATH, size=8)
ARIAL_CBAR   = fm.FontProperties(fname=ARIAL_PATH, size=9,  weight='bold')


def extract_codon_str(name):
    name = str(name).strip()
    if len(name) >= 3:
        return name[-3:].upper()
    return name.upper()

def clr_transform(data, epsilon=1e-9):
    data_safe = data + epsilon
    log_data  = np.log(data_safe)
    return log_data - np.log(np.exp(np.mean(log_data, axis=1, keepdims=True)))


file_path = 'MARVrscu_batch_analysis.xlsx'
df = pd.read_excel(file_path)

species  = df.iloc[:, 0].values.astype(str)
order    = df.iloc[:, 1].values.astype(str)

excluded  = ['UAA', 'UAG', 'UGA', 'AUG', 'UGG']
valid_cols = [c for c in df.columns[2:] if extract_codon_str(c) not in excluded]

rscu_data  = df[valid_cols].values
codon_names = valid_cols
is_virus   = pd.Series(order).str.contains('virus|Virus', case=False).values


rscu_z = np.zeros_like(rscu_data)
for i in range(len(rscu_data)):
    std = np.std(rscu_data[i])
    if std > 0:
        rscu_z[i] = (rscu_data[i] - np.mean(rscu_data[i])) / std

row_linkage = linkage(pdist(clr_transform(rscu_data), 'euclidean'), 'average')
row_order   = leaves_list(row_linkage)
col_linkage = linkage(pdist(rscu_z.T, 'euclidean'), 'average')
col_order   = leaves_list(col_linkage)

rscu_plot      = rscu_z[row_order][:, col_order]
species_sorted = species[row_order]
order_sorted   = order[row_order]
is_virus_sorted = is_virus[row_order]
codon_labels   = [extract_codon_str(codon_names[i]) for i in col_order]


codon_to_aa = {
    'UUU': 'Phe', 'UUC': 'Phe', 'UUA': 'Leu', 'UUG': 'Leu',
    'CUU': 'Leu', 'CUC': 'Leu', 'CUA': 'Leu', 'CUG': 'Leu',
    'AUU': 'Ile', 'AUC': 'Ile', 'AUA': 'Ile', 'AUG': 'Met',
    'GUU': 'Val', 'GUC': 'Val', 'GUA': 'Val', 'GUG': 'Val',
    'UCU': 'Ser', 'UCC': 'Ser', 'UCA': 'Ser', 'UCG': 'Ser',
    'CCU': 'Pro', 'CCC': 'Pro', 'CCA': 'Pro', 'CCG': 'Pro',
    'ACU': 'Thr', 'ACC': 'Thr', 'ACA': 'Thr', 'ACG': 'Thr',
    'GCU': 'Ala', 'GCC': 'Ala', 'GCA': 'Ala', 'GCG': 'Ala',
    'UAU': 'Tyr', 'UAC': 'Tyr', 'UAA': 'Stop','UAG': 'Stop',
    'CAU': 'His', 'CAC': 'His', 'CAA': 'Gln', 'CAG': 'Gln',
    'AAU': 'Asn', 'AAC': 'Asn', 'AAA': 'Lys', 'AAG': 'Lys',
    'GAU': 'Asp', 'GAC': 'Asp', 'GAA': 'Glu', 'GAG': 'Glu',
    'UGU': 'Cys', 'UGC': 'Cys', 'UGA': 'Stop','UGG': 'Trp',
    'CGU': 'Arg', 'CGC': 'Arg', 'CGA': 'Arg', 'CGG': 'Arg',
    'AGU': 'Ser', 'AGC': 'Ser', 'AGA': 'Arg', 'AGG': 'Arg',
    'GGU': 'Gly', 'GGC': 'Gly', 'GGA': 'Gly', 'GGG': 'Gly'
}

aa_colors = {
    'Ala': '#8dd3c7', 'Arg': '#ffffb3', 'Asn': '#bebada', 'Asp': '#fb8072',
    'Cys': '#80b1d3', 'Gln': '#fdb462', 'Glu': '#b3de69', 'Gly': '#fccde5',
    'His': '#d9d9d9', 'Ile': '#bc80bd', 'Leu': '#ccebc5', 'Lys': '#ffed6f',
    'Met': '#e41a1c', 'Phe': '#377eb8', 'Pro': '#4daf4a', 'Ser': '#984ea3',
    'Thr': '#ff7f00', 'Trp': '#a65628', 'Tyr': '#f781bf', 'Val': '#999999'
}

col_colors = [aa_colors.get(codon_to_aa.get(c, ''), '#FFFFFF') for c in codon_labels]

order_colors = {
    'Chiroptera':    '#66c2a5',
    'Perissodactyla':'#fc8d62',
    'Primates':      '#8da0cb',
    'Rodentia':      '#e78ac3',
    'Artiodactyla':  '#a6d854',
    'Carnivora':     '#ffd92f',
    'Lagomorpha':    '#e5c494',
    'Virus':         '#d73027'
}

row_colors = []
for o, v in zip(order_sorted, is_virus_sorted):
    if v:
        row_colors.append('#d73027')
    else:
        found = False
        for k, c in order_colors.items():
            if k in o:
                row_colors.append(c)
                found = True
                break
        if not found:
            row_colors.append('#999999')


fig = plt.figure(figsize=(20, 15), dpi=300)
gs  = gridspec.GridSpec(
    2, 3,
    width_ratios=[1.5, 0.2, 8],
    height_ratios=[0.2, 8],
    wspace=0.02, hspace=0.01,
    left=0.05, right=0.75, top=0.93, bottom=0.08
)

ax_dendro = fig.add_subplot(gs[1, 0])
ax_side   = fig.add_subplot(gs[1, 1])
ax_main   = fig.add_subplot(gs[1, 2])
ax_top    = fig.add_subplot(gs[0, 2])


dendrogram(row_linkage, orientation='left', ax=ax_dendro,
           color_threshold=0, above_threshold_color='black')
ax_dendro.axis('off')
ax_dendro.invert_yaxis()


ax_side.imshow(
    np.array([to_rgb(c) for c in row_colors]).reshape(-1, 1, 3),
    aspect='auto', interpolation='nearest'
)
ax_side.axis('off')


ax_top.imshow(
    np.array([to_rgb(c) for c in col_colors]).reshape(1, -1, 3),
    aspect='auto', interpolation='nearest'
)
ax_top.axis('off')
ax_top.text(1.01, 0.5, 'Amino Acid',
            transform=ax_top.transAxes,
            va='center', fontproperties=ARIAL_BOLD)


cmap = LinearSegmentedColormap.from_list('bwr', ['#4575b4', 'white', '#d73027'])
im   = ax_main.imshow(rscu_plot, aspect='auto', cmap=cmap, vmin=-3, vmax=3)


ax_main.set_xticks(range(len(codon_labels)))
ax_main.set_xticklabels(codon_labels, rotation=90, fontproperties=ARIAL_TICK)


ax_main.yaxis.tick_right()
ax_main.set_yticks(np.arange(len(species_sorted)))
ax_main.set_yticklabels(species_sorted, fontsize=9)   

for label, name, o in zip(ax_main.get_yticklabels(), species_sorted, order_sorted):
    if 'virus' in str(o).lower() or 'virus' in str(name).lower():
        label.set_fontproperties(ARIAL_NORMAL)    
    else:
        label.set_fontproperties(ARIAL_ITALIC)    


cbar_ax = fig.add_axes([0.85, 0.75, 0.015, 0.15])
cbar    = fig.colorbar(im, cax=cbar_ax)
cbar.set_label('Z-score', fontproperties=ARIAL_CBAR)
for tick_label in cbar.ax.get_yticklabels():
    tick_label.set_fontproperties(ARIAL_NORMAL)


unique_orders  = sorted(list(set([str(o) for o in order if 'Virus' not in str(o)])))
display_orders = ['Virus'] + unique_orders
patches = []
for o in display_orders:
    c = '#d73027' if 'Virus' in o else order_colors.get(
        next((k for k in order_colors if k in o), ''), '#999999')
    patches.append(mpatches.Patch(color=c, label=o))

leg = fig.legend(handles=patches, loc='upper left',
                 bbox_to_anchor=(0.85, 0.65), title='Order', frameon=False)
plt.setp(leg.get_title(), fontproperties=ARIAL_BOLD)
for text in leg.get_texts():
    if 'Virus' in text.get_text():
        text.set_fontproperties(ARIAL_NORMAL)
    else:
        text.set_fontproperties(ARIAL_NORMAL)


used_aa    = sorted(list(set([codon_to_aa.get(c) for c in codon_labels if codon_to_aa.get(c)])))
aa_patches = [mpatches.Patch(color=aa_colors.get(a, '#FFFFFF'), label=a) for a in used_aa]
leg2 = fig.legend(handles=aa_patches, loc='upper left',
                  bbox_to_anchor=(0.85, 0.45), title='Amino Acid', frameon=False, ncol=1)
plt.setp(leg2.get_title(), fontproperties=ARIAL_BOLD)
for text in leg2.get_texts():
    text.set_fontproperties(ARIAL_NORMAL)


plt.rcParams['pdf.fonttype'] = 42
plt.rcParams['ps.fonttype']  = 42

plt.savefig('RSCU_Heatmap_Final.png', dpi=300, bbox_inches='tight')
plt.show()

out_df = pd.DataFrame(rscu_plot, columns=codon_labels, index=species_sorted)
out_df.insert(0, 'Order', order_sorted)
out_df.to_csv('RSCU_Data_Sorted.csv')

#CLR-PCA
import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from sklearn.preprocessing import StandardScaler, RobustScaler
from sklearn.decomposition import PCA
import urllib.request
import matplotlib.font_manager as fm
import warnings
warnings.filterwarnings('ignore')


def setup_font_env():
    font_path = 'Arial.ttf'
    if not os.path.exists(font_path):
        try:
            url = "https://github.com/matomo-org/travis-scripts/raw/master/fonts/Arial.ttf"
            urllib.request.urlretrieve(url, font_path)
        except Exception: pass
    try:
        fm.fontManager.addfont(font_path)
        plt.rcParams['font.family'] = 'sans-serif'
        plt.rcParams['font.sans-serif'] = ['Arial']
        plt.rcParams['axes.unicode_minus'] = False
    except Exception as e:

setup_font_env()

plt.rcParams['figure.facecolor'] = 'white'
plt.rcParams['figure.dpi'] = 300     
plt.rcParams['savefig.dpi'] = 300     


plt.rcParams['font.size'] = 18         
plt.rcParams['axes.titlesize'] = 18    
plt.rcParams['axes.labelsize'] = 18    
plt.rcParams['xtick.labelsize'] = 18    
plt.rcParams['ytick.labelsize'] = 18   
plt.rcParams['legend.fontsize'] = 14   


PAL = {
    "host_colors": ['#0072B2', '#E69F00', '#009E73', '#CC79A7'],
    "virus_color": '#D55E00',
    "virus_edge" : '#7A2000',
    "bar_color"  : '#0072B2',
    "cum_color"  : '#D55E00',
    "bg"         : '#F7F9FC',
}

# Read data
file_path = 'RSCU.xlsx'
try:
    df = pd.read_excel(file_path)
except FileNotFoundError:
    print(f"not found '{file_path}'")
    exit()

target_hosts = ['Chiroptera', 'Rodentia', 'Primates', 'Perissodactyla']
virus_keywords = ['virus', 'Virus']

is_virus_mask_temp = df.iloc[:, 1].astype(str).str.contains('|'.join(virus_keywords), case=False, na=False)
is_target_host_mask = df.iloc[:, 1].isin(target_hosts)
df = df[is_virus_mask_temp | is_target_host_mask].reset_index(drop=True)

species = df.iloc[:, 0]
order = df.iloc[:, 1]
rscu_data = df.iloc[:, 2:].values
is_virus_mask = pd.Series(order).astype(str).str.contains('|'.join(virus_keywords), case=False, na=False).values


def clr_transform(data):
    data_positive = np.abs(data) + 1e-10
    geometric_mean = np.exp(np.mean(np.log(data_positive), axis=1, keepdims=True))
    clr_data = np.log(data_positive / geometric_mean)
    robust_scaler = RobustScaler()
    clr_robust = robust_scaler.fit_transform(clr_data)
    Q1, Q3 = np.percentile(clr_robust, 25, axis=0), np.percentile(clr_robust, 75, axis=0)
    IQR = Q3 - Q1
    clr_robust_clipped = np.clip(clr_robust, Q1 - 5 * IQR, Q3 + 5 * IQR)
    scaler = StandardScaler()
    return scaler.fit_transform(clr_robust_clipped)

print("Performing CLR Transformation...")
rscu_clr = clr_transform(rscu_data)

# Perform PCA
pca = PCA()
pca_result = pca.fit_transform(rscu_clr)
cumsum_var = np.cumsum(pca.explained_variance_ratio_)

pca_df = pd.DataFrame({
    'Species': species, 'Order': order,
    'PC1': pca_result[:, 0], 'PC2': pca_result[:, 1], 'PC3': pca_result[:, 2],
    'is_virus': is_virus_mask
})

unique_orders = pca_df[~pca_df['is_virus']]['Order'].unique()
markers = ['o', 's', '^', 'D']


order_color_map = {o: PAL['host_colors'][i % len(PAL['host_colors'])] for i, o in enumerate(unique_orders)}
order_marker_map = {o: markers[i % len(markers)] for i, o in enumerate(unique_orders)}

fig, axes = plt.subplots(1, 2, figsize=(20, 6))
fig.patch.set_facecolor('white')

pc1_var = pca.explained_variance_ratio_[0] * 100
pc2_var = pca.explained_variance_ratio_[1] * 100
pc3_var = pca.explained_variance_ratio_[2] * 100
virus_data = pca_df[pca_df['is_virus']]


subplot_labels = ['a)', 'b)']

for ax_idx, (ykey, yvar, title) in enumerate([('PC2', pc2_var, 'PC1 vs PC2'), ('PC3', pc3_var, 'PC1 vs PC3')]):
    ax = axes[ax_idx]

   
    ax.text(-0.08, 1.05, subplot_labels[ax_idx], transform=ax.transAxes,
            fontsize=24, fontweight='bold', va='bottom', ha='left')

    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

    for order_name in unique_orders:
        d = pca_df[(pca_df['Order'] == order_name) & (~pca_df['is_virus'])]
        if len(d) > 0:
            ax.scatter(d['PC1'], d[ykey], color=order_color_map[order_name],
                       marker=order_marker_map[order_name], s=110, alpha=0.82,
                       label=order_name, edgecolors='white', linewidth=0.8, zorder=3)


    if len(virus_data) > 0:
        ax.scatter(virus_data['PC1'], virus_data[ykey], marker='*',
                   color=PAL['virus_color'], s=280, label='Virus',
                   edgecolors=PAL['virus_edge'], linewidth=1.2, zorder=5)

    ax.set_xlabel(f'PC1 ({pc1_var:.2f}%)', fontsize=18)
    ax.set_ylabel(f'{ykey} ({yvar:.2f}%)', fontsize=18)

    ax.grid(True, alpha=0.25, linestyle='--', color='#AAAAAA')
    ax.legend(loc='upper left', bbox_to_anchor=(1.02, 1.0), fontsize=12,
              title_fontsize=14, framealpha=0.95, edgecolor='#CCCCCC', title='Order')

plt.tight_layout()
plt.savefig('PCA_CLR_Analysis_All.png', dpi=300, bbox_inches='tight')
print("Overall PCA plot saved: PCA_CLR_Analysis_All.png (300 DPI)")
plt.show()

fig, ax = plt.subplots(figsize=(10, 6))
fig.patch.set_facecolor('white')

ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)

n_pc = min(10, len(pca.explained_variance_ratio_))
x = list(range(1, n_pc + 1))

bars = ax.bar(x, pca.explained_variance_ratio_[:n_pc] * 100,
              color=PAL['bar_color'], alpha=0.75, edgecolor='white', linewidth=1.2, zorder=3)

ax.plot(x, cumsum_var[:n_pc] * 100, color=PAL['cum_color'], marker='o',
        linewidth=2, markersize=7, label='Cumulative Variance (%)', zorder=4)


for bar, val in zip(bars, pca.explained_variance_ratio_[:n_pc] * 100):
    ax.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 0.4,
            f'{val:.1f}%', ha='center', va='bottom', fontsize=12, color='#333333')

ax.set_xlabel('Principal Component', fontsize=18)
ax.set_ylabel('Variance Explained (%)', fontsize=18)

ax.set_xticks(x)
ax.set_xticklabels([f'PC{i}' for i in x])
ax.yaxis.grid(True, alpha=0.3, linestyle='--', color='#AAAAAA')
ax.set_axisbelow(True)
ax.legend(fontsize=14, framealpha=0.9, edgecolor='#CCCCCC')

plt.tight_layout()
plt.savefig('Variance_Explained_CLR.png', dpi=300, bbox_inches='tight')
print("Variance plot saved: Variance_Explained_CLR.png (300 DPI)")
plt.show()

print("\n" + "="*70)
print("ALL FILES SAVED SUCCESSFULLY WITH 300 DPI (ARIAL FONT)!")
print("="*70)


#ENC-GC3
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import os
import urllib.request
import matplotlib.font_manager as fm


def setup_font_env():
    font_path = 'Arial.ttf'
    if not os.path.exists(font_path):
        url = "https://github.com/matomo-org/travis-scripts/raw/master/fonts/Arial.ttf"
        try:
            urllib.request.urlretrieve(url, font_path)
        except Exception:
            pass
    try:
        fm.fontManager.addfont(font_path)
        plt.rcParams['font.family'] = 'sans-serif'
        plt.rcParams['font.sans-serif'] = ['Arial']
        plt.rcParams['axes.unicode_minus'] = False
    except Exception:
        pass

setup_font_env()

def expected_enc(s):

    s = np.clip(s, 0.001, 0.999) 
    return 2 + s + 29 / (s**2 + (1 - s)**2)


file_name = 'ENC-GC3.xlsx'

try:
    df = pd.read_excel(file_name)
    print(f"✓total {len(df)} 。")

    df['ENC'] = pd.to_numeric(df['ENC'], errors='coerce')
    df['GC3s'] = pd.to_numeric(df['GC3s'], errors='coerce')


    df = df.dropna(subset=['ENC', 'GC3s'])
except Exception as e:
    print(f"❌ : {e}")
    exit()

HOST_PALETTE = {
    "Virus": "#C0392B",           
    "Chiroptera": "#E64B35",      
    "Primates": "#4DBBD5",        
    "Rodentia": "#00A087",        
    "Perissodactyla": "#3C5488"   
}

fig, ax = plt.subplots(figsize=(8.5, 6.5), dpi=300)

s_vals = np.linspace(0.01, 0.99, 200)
curve_vals = expected_enc(s_vals)
ax.plot(s_vals, curve_vals, 'k-', linewidth=2, label='Expected Curve (Mutational Bias)', zorder=1)

df_virus = df[df['order'].str.contains('Virus', case=False, na=False)]
df_hosts = df[~df['order'].str.contains('Virus', case=False, na=False)]

sns.scatterplot(
    data=df_hosts,
    x='GC3s',
    y='ENC',
    hue='order',
    palette=HOST_PALETTE,
    edgecolor='black',
    alpha=0.75,
    s=80,
    ax=ax,
    zorder=2
)

if not df_virus.empty:
    ax.scatter(
        df_virus['GC3s'], df_virus['ENC'],
        c=HOST_PALETTE.get("Virus", "red"),
        marker='*',
        s=400,           
        edgecolor='black',
        linewidth=1.2,
        label='MARV',
        zorder=3
    )

ax.set_xlabel('GC3s (GC content at synonymous 3rd positions)', fontsize=14, fontweight='bold')
ax.set_ylabel('Effective Number of Codons (ENC)', fontsize=14, fontweight='bold')

ax.set_xlim(0.2, 0.9)
ax.set_ylim(30, 65)

ax.tick_params(axis='both', which='major', labelsize=12)
ax.grid(axis='both', linestyle='--', alpha=0.4)

handles, labels = ax.get_legend_handles_labels()
by_label = dict(zip(labels, handles))
ax.legend(by_label.values(), by_label.keys(), title='Taxonomic Order', title_fontsize=12, fontsize=11, loc='lower center', framealpha=0.9, bbox_to_anchor=(0.5, 0.02), ncol=2)

sns.despine(trim=False)
plt.tight_layout()

output_filename = 'MARV_ENC_GC3s_Plot.png'
plt.savefig(output_filename, dpi=300, bbox_inches='tight')
print(f"✓ : {output_filename}")

plt.show()


#Evaluation of evolutionary selection pressure on CpG dinucleotides in MARV utilizing a null model
import os
import glob
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from Bio import SeqIO
import urllib.request
import matplotlib.font_manager as fm
import matplotlib.ticker as ticker 

def setup_font_env():
    font_path = 'Arial.ttf'
    if not os.path.exists(font_path):
        try:
            url = "https://github.com/matomo-org/travis-scripts/raw/master/fonts/Arial.ttf"
            urllib.request.urlretrieve(url, font_path)
        except Exception: pass
    try:
        fm.fontManager.addfont(font_path)
        plt.rcParams['font.family'] = 'sans-serif'
        plt.rcParams['font.sans-serif'] = ['Arial']
        plt.rcParams['axes.unicode_minus'] = False
        # 【关键修复】：配置 mathtext 使用常规字体（Arial）渲染斜体
        plt.rcParams['mathtext.fontset'] = 'custom'
        plt.rcParams['mathtext.it'] = 'Arial:italic'
        plt.rcParams['mathtext.rm'] = 'Arial'
    except Exception: pass

def clean_and_concat_fasta(filepath):
    full_seq = ""
    for record in SeqIO.parse(filepath, "fasta"):
        seq_str = str(record.seq).upper().replace('N', '')
        full_seq += seq_str
    return full_seq

def calc_rho(seq, dinuc):
    if len(seq) < 2: return np.nan
    n1, n2 = dinuc[0], dinuc[1]
    f_1 = seq.count(n1) / len(seq)
    f_2 = seq.count(n2) / len(seq)
    count_12 = sum(1 for i in range(len(seq)-1) if seq[i:i+2] == dinuc)
    f_12 = count_12 / (len(seq) - 1)

    if f_1 * f_2 == 0: return 0
    return f_12 / (f_1 * f_2)

results = []


marv_file = "MARV_Ravn.fasta"
if os.path.exists(marv_file):
    marv_seq = clean_and_concat_fasta(marv_file)
    rho_cpg = calc_rho(marv_seq, 'CG')
    rho_tpa = calc_rho(marv_seq, 'TA') 
    results.append({'Species': 'MARV', 'Group': 'Virus', 'Rho_CpG': rho_cpg, 'Rho_UpA': rho_tpa})
    print(f"✓ MARV: CpG = {rho_cpg:.3f}, UpA = {rho_tpa:.3f}")

host_folders = {
    'bat': {'label': r'$\mathit{Chiroptera}$', 'color': '#E64B35'},
    'primate': {'label': r'$\mathit{Primates}$', 'color': '#4DBBD5'},
    'rodent': {'label': r'$\mathit{Rodentia}$', 'color': '#00A087'},
    'perissodactyla': {'label': r'$\mathit{Perissodactyla}$', 'color': '#3C5488'}
}

print("\n📂 caculating...")
for folder, info in host_folders.items():
    if os.path.isdir(folder):
        files = glob.glob(os.path.join(folder, "*.fasta")) + glob.glob(os.path.join(folder, "*.fas"))
        count = 0
        for f in files:
            seq = clean_and_concat_fasta(f)
            cpg = calc_rho(seq, 'CG')
            tpa = calc_rho(seq, 'TA')
            if not (np.isnan(cpg) or np.isnan(tpa)):
                results.append({'Species': os.path.basename(f), 'Group': info['label'],
                                'Rho_CpG': cpg, 'Rho_UpA': tpa})
                count += 1
        print(f"  ✓ {folder}:  TOTAL{count} ")

df = pd.DataFrame(results)

fig, ax = plt.subplots(figsize=(8.5, 7), dpi=300)

ax.axvline(0.78, color='gray', linestyle=':', alpha=0.6)
ax.axhline(0.78, color='gray', linestyle=':', alpha=0.6)
ax.axvline(1.25, color='gray', linestyle=':', alpha=0.6)
ax.axhline(1.25, color='gray', linestyle=':', alpha=0.6)

ax.axvspan(0, 0.78, ymin=0, ymax=0.78/ax.get_ylim()[1] if ax.get_ylim()[1]>0 else 1,
           color='#FDEBD0', alpha=0.3, zorder=0) 


df_hosts = df[df['Group'] != 'Virus']
for group in df_hosts['Group'].unique():

    color = [v['color'] for k, v in host_folders.items() if v['label'] == group][0]
    subset = df_hosts[df_hosts['Group'] == group]
    ax.scatter(subset['Rho_CpG'], subset['Rho_UpA'],
               c=color, label=group, s=70, alpha=0.75, edgecolor='white', linewidth=0.5, zorder=3)

df_virus = df[df['Group'] == 'Virus']
if not df_virus.empty:
    ax.scatter(df_virus['Rho_CpG'], df_virus['Rho_UpA'],
               c='#C0392B', label='MARV', marker='*', s=500, edgecolor='black', linewidth=1.2, zorder=5)


ax.set_xlabel(r'CpG Relative Abundance ($\rho_{CpG}$)', fontsize=14, fontweight='bold')
ax.set_ylabel(r'UpA Relative Abundance ($\rho_{UpA}$)', fontsize=14, fontweight='bold')


ax.set_xlim(left=min(0.2, df['Rho_CpG'].min() - 0.1))
ax.set_ylim(bottom=min(0.4, df['Rho_UpA'].min() - 0.1), top=max(1.1, df['Rho_UpA'].max() + 0.1))


ax.yaxis.set_major_locator(ticker.MultipleLocator(0.5))
ax.xaxis.set_major_locator(ticker.MultipleLocator(0.5))

ax.tick_params(labelsize=12)
ax.grid(True, linestyle='--', alpha=0.3, zorder=1)
sns.despine()

ax.legend(title='Order', title_fontsize=12, fontsize=11,
          loc='upper left', bbox_to_anchor=(1.02, 1), frameon=False)

plt.tight_layout()
output_file = 'MARV_Dinucleotide_CpG_UpA.png'
plt.savefig(output_file, dpi=300, bbox_inches='tight')
print(f"\n🎉 : {output_file}")
plt.show()


#Evaluation of evolutionary selection pressure on CpG dinucleotides in MARV utilizing a null model

import os
import glob
import random
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from Bio import SeqIO
from Bio.Seq import Seq
import urllib.request
import matplotlib.font_manager as fm

def setup_font_env():
    font_path = 'Arial.ttf'
    if not os.path.exists(font_path):
        try:
            url = "https://github.com/matomo-org/travis-scripts/raw/master/fonts/Arial.ttf"
            urllib.request.urlretrieve(url, font_path)
        except Exception: pass
    try:
        fm.fontManager.addfont(font_path)
        plt.rcParams['font.family'] = 'sans-serif'
        plt.rcParams['font.sans-serif'] = ['Arial']
        plt.rcParams['axes.unicode_minus'] = False
    except Exception: pass

setup_font_env()

CODON_TABLE = {
    'F': ['TTT', 'TTC'], 'L': ['TTA', 'TTG', 'CTT', 'CTC', 'CTA', 'CTG'],
    'I': ['ATT', 'ATC', 'ATA'], 'M': ['ATG'], 'V': ['GTT', 'GTC', 'GTA', 'GTG'],
    'S': ['TCT', 'TCC', 'TCA', 'TCG', 'AGT', 'AGC'], 'P': ['CCT', 'CCC', 'CCA', 'CCG'],
    'T': ['ACT', 'ACC', 'ACA', 'ACG'], 'A': ['GCT', 'GCC', 'GCA', 'GCG'],
    'Y': ['TAT', 'TAC'], 'stop': ['TAA', 'TAG', 'TGA'], 'H': ['CAT', 'CAC'],
    'Q': ['CAA', 'CAG'], 'N': ['AAT', 'AAC'], 'K': ['AAA', 'AAG'],
    'D': ['GAT', 'GAC'], 'E': ['GAA', 'GAG'], 'C': ['TGT', 'TGC'],
    'W': ['TGG'], 'R': ['CGT', 'CGC', 'CGA', 'CGG', 'AGA', 'AGG'],
    'G': ['GGT', 'GGC', 'GGA', 'GGG']
}

def clean_and_concat_fasta(filepath):
    full_seq = ""
    for record in SeqIO.parse(filepath, "fasta"):
        seq_str = str(record.seq).upper().replace('N', '')
        seq_str = seq_str[:(len(seq_str)//3)*3]
        full_seq += seq_str
    return full_seq

def calculate_rho_cg(seq_str):
    L = len(seq_str)
    if L < 2: return np.nan
    f_C = seq_str.count('C') / L
    f_G = seq_str.count('G') / L
    count_CG = sum(1 for i in range(L-1) if seq_str[i:i+2] == 'CG')
    f_CG = count_CG / (L - 1)
    if f_C * f_G == 0: return 0
    return f_CG / (f_C * f_G)

def generate_null_sequences(real_seq_str, iterations=1000):
    real_seq = Seq(real_seq_str)
    aa_seq = str(real_seq.translate(table=1))

    null_seqs = []
    for _ in range(iterations):
        random_dna = []
        for aa in aa_seq:
            codons = CODON_TABLE.get(aa, ['NNN'])
            if aa == '*': codons = CODON_TABLE['stop']
            random_dna.append(random.choice(codons))
        null_seqs.append("".join(random_dna))
    return null_seqs

marv_file = "MARV_Ravn.fasta"
if not os.path.exists(marv_file):
    print(f"❌ NOT FOUND {marv_file}")
    exit()

marv_seq = clean_and_concat_fasta(marv_file)
obs_marv_cg = calculate_rho_cg(marv_seq)

null_seqs = generate_null_sequences(marv_seq, iterations=1000)
null_cgs = [calculate_rho_cg(s) for s in null_seqs]

null_mean = np.mean(null_cgs)
null_std = np.std(null_cgs)
z_score = (obs_marv_cg - null_mean) / null_std
p_value = sum(1 for x in null_cgs if x <= obs_marv_cg) / 1000
p_str = "p < 0.001" if p_value == 0 else f"p = {p_value:.3f}"

host_folders = {
    'bat': '#E64B35',
    'primate': '#4DBBD5',
    'rodent': '#00A087',
    'perissodactyla': '#3C5488'
}
host_results = {}


current_dir = os.getcwd()

for folder, color in host_folders.items():
    if os.path.isdir(folder):
        files = glob.glob(os.path.join(folder, "*.fasta")) + glob.glob(os.path.join(folder, "*.fas"))
        if not files:
            print(f"  ⚠️ FOUNF '{folder}' ")
            continue

        cgs = []
        for f in files:
            seq = clean_and_concat_fasta(f)
            cg = calculate_rho_cg(seq)
            if not np.isnan(cg): cgs.append(cg)

        if cgs:
            host_results[folder] = {'mean': np.mean(cgs), 'color': color, 'count': len(cgs)}
    
    else:
        print(f"  ❌ NOT FOUND '{folder}'")

fig, ax = plt.subplots(figsize=(9, 6.5), dpi=300)


sns.histplot(null_cgs, bins=35, kde=True, color='#95A5A6', stat="density",
             alpha=0.5, linewidth=0, ax=ax, label='MARV Null Model (1000 randomizations)')
ax.axvline(x=null_mean, color='#7F8C8D', linestyle='--', linewidth=2, label=f'Null Mean ({null_mean:.2f})')


ax.axvline(x=obs_marv_cg, color='#C0392B', linestyle='-', linewidth=3.5,
           label=f'Observed MARV ({obs_marv_cg:.2f})')


for folder, data in host_results.items():
    ax.axvline(x=data['mean'], color=data['color'], linestyle='-.', linewidth=2.5,
               label=f"Avg {folder.capitalize()} (n={data['count']})")


stats_text = f"MARV Selection Signal:\nZ-score: {z_score:.2f}\n{p_str}"
props = dict(boxstyle='round,pad=0.5', facecolor='#FDFEFE', alpha=0.9, edgecolor='#BDC3C7')
ax.text(0.03, 0.96, stats_text, transform=ax.transAxes, fontsize=12,
        verticalalignment='top', bbox=props, fontweight='bold', fontname='Arial')


ax.set_xlabel(r'CpG Relative Abundance ($\rho_{CG}$)', fontsize=14, fontweight='bold')
ax.set_ylabel('Probability Density', fontsize=14, fontweight='bold')

ax.tick_params(labelsize=12)
ax.legend(fontsize=11, loc='upper right', bbox_to_anchor=(0.80, 0.98), framealpha=0.9)

sns.despine(trim=False)
ax.grid(axis='x', linestyle=':', alpha=0.6)

plt.tight_layout()
output_file = 'MARV_Null_Model_Ecosystem_Full.png'
plt.savefig(output_file, dpi=300, bbox_inches='tight')
print(f"\n🎉 : {output_file}")
plt.show()
