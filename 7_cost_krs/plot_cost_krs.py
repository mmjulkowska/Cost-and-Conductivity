"""Figure for step 7: Krs against construction cost for every traced plant (panel day) and for the CPlantBox topologies."""
import os, sys, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import paths
OUT = os.path.join(paths.OUT, 'cost_krs')
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9, 'pdf.fonttype': 42, 'axes.spines.top': False, 'axes.spines.right': False})
TYPES = ['C', 'B', 'T', 'dT']; NAME = {'C': 'Christmas tree', 'B': 'Broomstick', 'T': 'Telephone pole', 'dT': 'Droopy telephone pole'}
COL = {'C': '#1b7a4a', 'B': '#b5651d', 'T': '#8a6bbf', 'dT': '#2a5fa8'}
CLASSES = ['MP', 'MM', 'MT', 'MT0', 'LP', 'LM', 'LT']
CC = {'MP': '#08306b', 'MM': '#2171b5', 'MT': '#6baed6', 'MT0': '#d1477a', 'LP': '#00441b', 'LM': '#41ab5d', 'LT': '#f39cc0'}
D = pd.read_csv(os.path.join(OUT, 'cost_krs_per_plant_day.csv')); d5 = D[D.day == D.panel_day]
A = pd.read_csv(os.path.join(OUT, 'cost_krs_topologies_30cm.csv')); R = pd.read_csv(os.path.join(OUT, 'cost_krs_topologies_timecourse.csv'))
S = pd.read_csv(os.path.join(OUT, 'cost_per_segment.csv')).set_index('segment')
k4 = lambda x: x * 1e4
fig = plt.figure(figsize=(14, 9.6)); gs = fig.add_gridspec(2, 6)
# (a, b) Krs vs C, control and salt, with the Pareto front
for j, cond in enumerate(['control', 'NaCl_100mM']):
    ax = fig.add_subplot(gs[0, 3*j:3*j+3]); g = d5[d5.condition == cond]
    for t in TYPES:
        h = g[g.architectural_type == t]; ax.scatter(h.cost_C_ug / 1000, k4(h.Krs), s=9, color=COL[t], alpha=0.45, lw=0, label=f'{NAME[t]} (n = {len(h)})')
    f = g.sort_values('cost_C_ug'); best = np.maximum.accumulate(f.Krs.values); ax.step(f.cost_C_ug / 1000, k4(best), where='post', color='k', lw=1.2, label='Pareto front (most Krs for the C spent)')
    fr = g[g.on_front_C]; ax.scatter(fr.cost_C_ug / 1000, k4(fr.Krs), s=28, facecolor='none', edgecolor='k', lw=0.8)
    if cond == 'control':
        for t, mk in (('C', 'o'), ('B', 's'), ('dT', 'D')):
            a = A[A.type == t]; ax.scatter(a.cost_C_ug.median() / 1000, k4(a.Krs.median()), s=110, marker=mk, color=COL[t], edgecolor='k', lw=1.2, zorder=5)
        ax.legend(handles=ax.get_legend_handles_labels()[0] + [Line2D([], [], marker=m_, ls='', color='w', markerfacecolor='#bbb', markeredgecolor='k', ms=9, label=f'CPlantBox {NAME[t]}, 30 cm') for t, m_ in (('C', 'o'), ('B', 's'), ('dT', 'D'))],
                  fontsize=7, frameon=False, loc='lower right')
    ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlabel('Construction cost: cortical cell-wall C (mg)'); ax.set_ylabel('Krs (×10⁻⁴ cm³ hPa⁻¹ d⁻¹)')
    ax.set_title(f"{'Control' if cond == 'control' else '100 mM NaCl'}, panel day (every traced plant)", fontsize=9.5)
# (c) Krs per mg C by type
ax = fig.add_subplot(gs[1, 0:2])
for j, cond in enumerate(['control', 'NaCl_100mM']):
    for i, t in enumerate(TYPES):
        v = k4(d5[(d5.condition == cond) & (d5.architectural_type == t)].Krs_per_C * 1000)
        b = ax.boxplot([v], positions=[i + 5*j], widths=0.7, showfliers=False, patch_artist=True)
        b['boxes'][0].set(facecolor=COL[t], alpha=0.6); b['medians'][0].set(color='k')
ax.set_xticks([1.5, 6.5]); ax.set_xticklabels(['control', '100 mM NaCl']); ax.set_ylabel('Krs per mg C (×10⁻⁴ cm³ hPa⁻¹ d⁻¹ mg⁻¹)')
ax.set_title('Conductance bought per unit carbon', fontsize=9.5)
ax.legend(handles=[Line2D([], [], color=COL[t], lw=6, alpha=0.6, label=NAME[t]) for t in TYPES], fontsize=7, frameon=False)
# (d) cost per mm vs kr per segment: why tips pay
ax = fig.add_subplot(gs[1, 2:4])
C = pd.read_csv(os.path.join(paths.MECHA, 'conductivities_per_anatomy.csv')).groupby('fragment').kr_cm_hPa_d.median()
for s in CLASSES:
    ax.scatter(S.loc[s, 'C_ng_mm'] / 1000, C[s] * 1e4, s=90, color=CC[s], edgecolor='k', lw=0.6, zorder=3); ax.annotate(s, (S.loc[s, 'C_ng_mm'] / 1000, C[s] * 1e4), xytext=(6, 3), textcoords='offset points', fontsize=8)
ax.set_xlabel('Cost per mm of root (µg C)'); ax.set_ylabel('Radial conductivity kr (×10⁻⁴ cm hPa⁻¹ d⁻¹)'); ax.set_yscale('log')
ax.set_title('Per segment: cost vs radial conductivity', fontsize=9.5)
# (e) topologies over time: Krs vs cumulative C
ax = fig.add_subplot(gs[1, 4:6])
for t in ['C', 'B', 'dT']:
    g = R[(R.type == t) & (R.scenario == 'v5')].groupby('day')[['cost_C_ug', 'Krs']].median()
    ax.plot(g.cost_C_ug / 1000, k4(g.Krs), color=COL[t], lw=2, label=NAME[t])
    g5 = g.iloc[(np.abs(g.index - 5)).argmin()]; ax.scatter(g5.cost_C_ug / 1000, k4(g5.Krs), color=COL[t], s=30, zorder=3)
ax.set_xlabel('Construction cost (mg C)'); ax.set_ylabel('Krs (×10⁻⁴ cm³ hPa⁻¹ d⁻¹)'); ax.legend(fontsize=7, frameon=False)
ax.set_title('CPlantBox topologies, day 0–12\n(dot: day 5; later days extrapolated)', fontsize=9.5)
fig.suptitle('Construction cost vs root-system conductance (cortical cost from step 4, conductivities from step 2)', fontsize=11)
fig.tight_layout(rect=(0, 0, 1, 0.96))
for e in ('png', 'pdf'): fig.savefig(os.path.join(OUT, f'cost_vs_krs.{e}'), dpi=170)
print('saved')
