#!/usr/bin/env python3
"""Create publication Figure 3 (vertically stacked panels) from Cox results.

Required files in the same directory as this script:
  cox_coefficients.csv
  cox_baseline_hazard_curve.csv

A: adjusted dose-specific Cox HRs and participant-cluster robust 95% CIs.
B: 60-day Gaussian-smoothed Breslow baseline hazard, normalized to have an
   arithmetic day-by-day mean exactly 1 over days 0 through 900 (inclusive).
   CI is a *conditional pointwise approximation* based on Breslow increments;
   NOT a bootstrap CI, and does not account for estimated regression betas or
   uncertainty introduced by the normalization. This script visualizes fitted
   results; it does NOT rerun the Cox model.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import ndtr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FixedFormatter, NullLocator

ROOT = Path(__file__).resolve().parent
coefficients = pd.read_csv(ROOT / 'cox_coefficients.csv', encoding='utf-8-sig')
hazard = pd.read_csv(ROOT / 'cox_baseline_hazard_curve.csv', encoding='utf-8-sig')

terms = ['dose_5', 'dose_6', 'dose_7+']
labels = ['5th vs 4th', '6th vs 4th', '7th+ vs 4th']
main = coefficients.set_index('term').loc[terms]
hr = main['HR'].to_numpy(dtype=float)
ci_low = main['CI_low'].to_numpy(dtype=float)
ci_high = main['CI_high'].to_numpy(dtype=float)

# Breslow hazard is reconstructed from the event-time increments rather than
# transformed from the prior 180--360-day-normalized curve.
t = hazard['elapsed_days'].to_numpy(dtype=float)
inc_day = hazard['cox_breslow_daily_increment'].to_numpy(dtype=float)
events_day = hazard['death_events_on_day'].to_numpy(dtype=float)
if len(t) != 901 or not np.array_equal(t, np.arange(901, dtype=float)):
    raise ValueError('Expected 901 daily observations for days 0--900.')
mask = events_day > 0
event_times = t[mask]
event_increments = inc_day[mask]
event_counts = events_day[mask]

bandwidth = 60.0
kernel = np.exp(-0.5 * ((t[:, None] - event_times[None, :]) / bandwidth) ** 2)
kernel /= np.sqrt(2 * np.pi) * bandwidth
# Left-side boundary correction, consistent with previous figures.
weights = kernel / ndtr(t / bandwidth)[:, None]
smoothed = weights @ event_increments
# Conditional approximation Var(dH0) ~ dH0^2 / d_j (fixed fitted betas).
variance = (weights**2) @ (event_increments**2 / event_counts)
se = np.sqrt(np.maximum(variance, 0.0))

reference = float(smoothed.mean())  # unweighted mean across days 0--900
relative = smoothed / reference
lower = np.maximum(smoothed - 1.96 * se, 0.0) / reference
upper = (smoothed + 1.96 * se) / reference
assert abs(float(relative.mean()) - 1.0) < 1e-12

profile = pd.DataFrame({
    'days_since_dose': t.astype(int),
    'relative_baseline_hazard': relative,
    'approx_pointwise_95ci_lower': lower,
    'approx_pointwise_95ci_upper': upper,
})
profile.to_csv(ROOT / 'Figure3_stacked_curve.csv', index=False)

plt.rcParams.update({
    'font.family': 'DejaVu Sans', 'font.size': 15,
    'axes.titlesize': 19, 'axes.labelsize': 16,
    'xtick.labelsize': 13, 'ytick.labelsize': 14,
    'axes.spines.top': False, 'axes.spines.right': False,
    'pdf.fonttype': 42, 'ps.fonttype': 42,
})
fig = plt.figure(figsize=(11.2, 11.2), facecolor='white')
gs = fig.add_gridspec(2, 1, height_ratios=[0.82, 1.22],
                      left=0.18, right=0.94, top=0.92, bottom=0.08,
                      hspace=0.43)
ax_a = fig.add_subplot(gs[0])
ax_b = fig.add_subplot(gs[1])

# Panel A: proportional forest plot on a true log scale.
y = np.array([2, 1, 0], dtype=float)
ax_a.errorbar(hr, y, xerr=[hr - ci_low, ci_high - hr],
              fmt='s', color='#226c9a', ecolor='#226c9a',
              markersize=10, elinewidth=2.5, capsize=6, capthick=2.3,
              zorder=3)
ax_a.axvline(1, lw=1.5, ls='--', color='#858585', zorder=1)
ax_a.set_xscale('log')
ax_a.set_xlim(0.48, 3.05)
ticks = [0.5, 0.75, 1, 1.5, 2, 3]
ax_a.xaxis.set_major_locator(FixedLocator(ticks))
ax_a.xaxis.set_major_formatter(FixedFormatter(['0.5', '0.75', '1', '1.5', '2', '3']))
ax_a.xaxis.set_minor_locator(NullLocator())
ax_a.set_yticks(y, labels)
ax_a.set_ylim(-0.5, 2.5)
ax_a.grid(axis='x', color='#d1d6db', linewidth=0.8, alpha=0.7)
ax_a.set_xlabel('Adjusted hazard ratio (95% CI)', labelpad=12)
ax_a.set_title('A   Vaccine-dose associations', loc='left', fontweight='bold', pad=22)

# Panel B: continuous time axis with NO highlighting or boundary at day 360.
ax_b.fill_between(t, lower, upper, color='#e9aa8b', alpha=0.32, linewidth=0,
                  label='Approximate pointwise 95% CI')
ax_b.plot(t, relative, color='#d85f2f', linewidth=3.1,
          label='Smoothed baseline hazard (60-day Gaussian kernel)')
ax_b.axhline(1.0, color='#707070', linewidth=1.1)
ax_b.set_xlim(0, 900)
ax_b.set_ylim(0, max(2.1, float(np.max(upper))*1.06))
ax_b.set_xticks([0, 180, 360, 540, 720, 900])
ax_b.set_xlabel('Days since most recent vaccination', labelpad=12)
ax_b.set_ylabel('Relative Cox baseline hazard', labelpad=12)
ax_b.grid(axis='y', color='#d0d4d8', linewidth=0.8, alpha=0.65)
ax_b.set_title('B   Time since vaccination', loc='left', fontweight='bold', pad=22)
ax_b.legend(loc='upper left', frameon=False, fontsize=12.3)

path = ROOT / 'Figure3_stacked.png'
fig.savefig(path, dpi=280, facecolor='white')
print('Saved:', path)
plt.close(fig)
print('Mean baseline hazard over days 0--900:', relative.mean())
print('Normalization reference (per day):', reference)
