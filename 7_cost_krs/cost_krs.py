"""Step 7: construction cost vs root-system conductance (Krs) -- the trade-off behind the Pareto-front analysis.

Every root piece gets the step-4 cost of its segment class, with the classes assigned exactly as for Krs
(by distance from the root's own tip; main root MT0 < 1.5 cm < MT < 4.5 cm < MM < 7.5 cm < MP; laterals LT < 1.5 < LM < 4.5 < LP).
Costs per mm of root are the medians over sections of step 4 (outputs/costs/section_costs.csv):
building C of the cortical cell walls, cortical N, and cortical maintenance respiration C per day. MT0 (true tip) uses MT
(its RootSlice anatomy is MT's). These are cortex costs as defined in step 4; stele and epidermis are not costed.
Applied to:
  - every traced plant and day of the panel (step 5: outputs/krs/plants_assembled.csv, laterals_assembled.csv, krs_per_plant_day.csv)
  - the three CPlantBox topologies (step 6, v4: outputs/cplantbox/krs/krs_at_30cm.csv, krs_timecourse.csv)
Writes outputs/cost_krs/: cost_per_segment.csv, cost_krs_per_plant_day.csv, cost_krs_topologies_30cm.csv,
cost_krs_topologies_timecourse.csv, cost_krs_summary.csv, and prints the statistics."""
import os, sys, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import paths
from scipy import stats
KRS = os.path.join(paths.OUT, 'krs'); CPB = os.path.join(paths.OUT, 'cplantbox'); OUT = os.path.join(paths.OUT, 'cost_krs')
os.makedirs(OUT, exist_ok=True)
CLASSES = ['MP', 'MM', 'MT', 'MT0', 'LP', 'LM', 'LT']; COSTS = ['C_ng_mm', 'N_ng_mm', 'maintC_ng_mm_d']
S = pd.read_csv(os.path.join(paths.COSTS, 'section_costs.csv')).groupby('segment')[COSTS].median()
S.loc['MT0'] = S.loc['MT']; S = S.loc[CLASSES]; S.to_csv(os.path.join(OUT, 'cost_per_segment.csv'))

def main_lengths(MR):            # cm in each class for a main root of length MR
    MR = np.asarray(MR, float)
    return {'MT0': np.minimum(MR, 1.5), 'MT': np.clip(MR - 1.5, 0, 3), 'MM': np.clip(MR - 4.5, 0, 3), 'MP': np.maximum(MR - 7.5, 0)}
def lat_lengths(L):
    L = np.asarray(L, float)
    return {'LT': np.minimum(L, 1.5), 'LM': np.clip(L - 1.5, 0, 3), 'LP': np.maximum(L - 4.5, 0)}
def add_costs(df):               # df has len_<class> in cm -> costs in ug (C, N) and ug/day (maintenance C)
    for c in COSTS:
        name = {'C_ng_mm': 'cost_C_ug', 'N_ng_mm': 'cost_N_ug', 'maintC_ng_mm_d': 'maint_C_ug_d'}[c]
        df[name] = sum(df[f'len_{k}'] * 10 * S.loc[k, c] for k in CLASSES) / 1000
    return df

# ---------------- panel: every traced plant-day
P = pd.read_csv(os.path.join(KRS, 'plants_assembled.csv')); L = pd.read_csv(os.path.join(KRS, 'laterals_assembled.csv'))
K = pd.read_csv(os.path.join(KRS, 'krs_per_plant_day.csv'))
m = main_lengths(P.MR); 
for k, v in m.items(): P[f'len_{k}'] = v
ll = lat_lengths(L.length)
for k, v in ll.items(): L[f'len_{k}'] = v
agg = L.groupby(['experiment', 'label', 'day'])[[f'len_{k}' for k in ('LT', 'LM', 'LP')]].sum().reset_index()
P = P.merge(agg, on=['experiment', 'label', 'day'], how='left').fillna({f'len_{k}': 0. for k in ('LT', 'LM', 'LP')})
P = add_costs(P)
D = K.merge(P[['experiment', 'label', 'day'] + [f'len_{k}' for k in CLASSES] + ['cost_C_ug', 'cost_N_ug', 'maint_C_ug_d']], on=['experiment', 'label', 'day'])
D['TRL_check'] = D[[f'len_{k}' for k in CLASSES]].sum(axis=1)
assert np.allclose(D.TRL_check, D.TRL, rtol=1e-6), 'class lengths do not add up to total root length'
D['Krs_per_C'] = D.Krs / D.cost_C_ug; D['Krs_per_N'] = D.Krs / D.cost_N_ug
# Pareto efficiency on the panel day (control and salt separately): Krs / best Krs reached at no more C
D['panel_day_obs'] = D.day == D.panel_day
def pareto_eff(g, cost='cost_C_ug'):
    g = g.sort_values(cost); best = np.maximum.accumulate(g.Krs.values)
    return pd.Series(g.Krs.values / best, index=g.index)
D['pareto_eff_C'] = np.nan
for cond, g in D[D.panel_day_obs].groupby('condition'): D.loc[g.index, 'pareto_eff_C'] = pareto_eff(g)
D['on_front_C'] = D.pareto_eff_C >= 0.999
# Krs beyond cost: residual of ln Krs on ln C (panel day, per condition)
D['KrsResid_C'] = np.nan
for cond, g in D[D.panel_day_obs].groupby('condition'):
    b = np.polyfit(np.log(g.cost_C_ug), np.log(g.Krs), 1); D.loc[g.index, 'KrsResid_C'] = np.log(g.Krs) - np.polyval(b, np.log(g.cost_C_ug))
D.to_csv(os.path.join(OUT, 'cost_krs_per_plant_day.csv'), index=False)

# ---------------- topologies (step 6, v4)
A = add_costs(pd.read_csv(os.path.join(CPB, 'krs', 'krs_at_30cm.csv'))); A['Krs_per_C'] = A.Krs / A.cost_C_ug
A.to_csv(os.path.join(OUT, 'cost_krs_topologies_30cm.csv'), index=False)
R = pd.read_csv(os.path.join(CPB, 'krs', 'krs_timecourse.csv')); R = add_costs(R[(R.tip == 1.5)].copy()); R['Krs_per_C'] = R.Krs / R.cost_C_ug
R.to_csv(os.path.join(OUT, 'cost_krs_topologies_timecourse.csv'), index=False)

# ---------------- statistics
pd.set_option('display.width', 220); out = []
print('Cost per mm of root (median over sections):'); print(S.round(1))
d5 = D[D.panel_day_obs]
for cond, g in d5.groupby('condition'):
    b, a = np.polyfit(np.log(g.cost_C_ug), np.log(g.Krs), 1); r2 = np.corrcoef(np.log(g.cost_C_ug), np.log(g.Krs))[0, 1]**2
    bT, aT = np.polyfit(np.log(g.TRL), np.log(g.cost_C_ug), 1)
    print(f'\n{cond}: n = {len(g)}; ln Krs ~ ln C: slope {b:.3f}, R2 {r2:.3f}; ln C ~ ln TRL slope {bT:.3f}')
    for t, h in g.groupby('architectural_type'):
        out.append(dict(condition=cond, type=t, n=len(h), C_ug=h.cost_C_ug.median(), N_ug=h.cost_N_ug.median(), maint_ug_d=h.maint_C_ug_d.median(),
                        Krs=h.Krs.median(), TRL=h.TRL.median(), Krs_per_C=h.Krs_per_C.median(), Krs_per_N=h.Krs_per_N.median(),
                        KrsResid_C=h.KrsResid_C.median(), pareto_eff=h.pareto_eff_C.median(), on_front=int(h.on_front_C.sum()), frac_LT_len=(h.len_LT / h.TRL).median()))
    kw = stats.kruskal(*[h.KrsResid_C.values for _, h in g.groupby('architectural_type')])
    print(f'   Krs beyond cost differs by type: Kruskal-Wallis H {kw.statistic:.1f}, P {kw.pvalue:.2g}')
    kw2 = stats.kruskal(*[h.Krs_per_C.values for _, h in g.groupby('architectural_type')]); print(f'   Krs per ug C by type: H {kw2.statistic:.1f}, P {kw2.pvalue:.2g}')
    rho = stats.spearmanr(g.len_LT / g.TRL, g.KrsResid_C); print(f'   Krs beyond cost vs share of root length in lateral tips: Spearman {rho.statistic:.2f}, P {rho.pvalue:.2g}')
Ssum = pd.DataFrame(out); Ssum.to_csv(os.path.join(OUT, 'cost_krs_summary.csv'), index=False)
print('\nPanel day, medians by type:'); print(Ssum.round(5).to_string(index=False))
print('\nTopologies at 30 cm (v4, median of 12):')
print(A.groupby('type')[['TRL', 'Krs', 'cost_C_ug', 'cost_N_ug', 'maint_C_ug_d', 'Krs_per_C']].median().round(6))
