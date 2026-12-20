#!/usr/bin/env python3
"""Cox model and Figure 3 input data for the Matsudo mortality study.

Inputs (same folder): matsudo.xlsx, matsudo_weighted_national_monthly_curve.csv
Outputs: cox_modelD_national_fixed_coefficients.csv,
         cox_modelD_baseline_hazard_curve.csv

Time scale: days since latest vaccination; eligibility history is retained
following the first qualifying dose. National monthly mortality is a fixed
log-offset (coefficient 1). Breslow ties; participant-clustered sandwich SEs.
Run plot_figure3_cox_stacked.py afterwards to reproduce Figure 3.
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')

from datetime import date, timedelta
from pathlib import Path
import re
import zipfile

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.stats import norm

ROOT = Path(__file__).resolve().parent
OBS_START, OBS_END = date(2022, 5, 25), date(2025, 4, 1)  # end exclusive
PERIODS = ((date(2022, 5, 25), date(2022, 9, 19), 4),
           (date(2023, 5, 8), date(2023, 9, 19), 3))
MONTHLY = pd.read_csv(ROOT / 'matsudo_weighted_national_monthly_curve.csv')
MONTH_WEIGHT = dict(zip(MONTHLY['month_str'], np.exp(MONTHLY['national_log_rate_ratio'])))

# Read only the needed fields from the large Matsudo workbook, without
# loading it into memory. Columns A-D and every third column E-Z are used.
COLUMNS = ['A', 'B', 'C', 'D', 'E', 'H', 'K', 'N', 'Q', 'T', 'W', 'Z']
COLUMN_INDEX = {name: i for i, name in enumerate(COLUMNS)}
ROW_TAG = re.compile(rb'<row r="(\d+)"')
CELL_TAG = re.compile(rb'<c r="([A-Z]+)\d+"(?: t="s")?><v>([^<]+)</v></c>')


def workbook_rows(path):
    from lxml import etree
    with zipfile.ZipFile(path) as archive:
        shared = [''.join(x.itertext()) for x in etree.fromstring(archive.read('xl/sharedStrings.xml'))]
        with archive.open('xl/worksheets/sheet1.xml') as sheet:
            remainder = b''
            while True:
                chunk = sheet.read(1 << 22)
                if not chunk and not remainder:
                    break
                segments = (remainder + chunk).split(b'</row>')
                remainder = segments.pop()
                for raw in segments:
                    header = ROW_TAG.search(raw)
                    if not header or int(header.group(1)) == 1:
                        continue
                    values = [None] * len(COLUMNS)
                    for cell in CELL_TAG.finditer(raw):
                        idx = COLUMN_INDEX.get(cell.group(1).decode())
                        if idx is None:
                            continue
                        value = cell.group(2).decode()
                        values[idx] = shared[int(value)] if b' t="s"' in cell.group(0) else value
                    yield values
                if not chunk:
                    break


def parse_date(value):
    if value is None:
        return None
    try:
        value = str(int(value))
        return date(int(value[:4]), int(value[4:6]), int(value[6:8])) if len(value) == 8 else None
    except (TypeError, ValueError):
        return None


def next_month(day):
    return date(day.year + 1, 1, 1) if day.month == 12 else date(day.year, day.month + 1, 1)


def qualifies(day, dose):
    return any(start <= day <= end and dose >= minimum
               for start, end, minimum in PERIODS)


# Create observation intervals, splitting them only at calendar-month changes.
# The original five elapsed-time bins are not Cox covariates and are omitted.
rows = []
for person_id, source in enumerate(workbook_rows(ROOT / 'matsudo.xlsx')):
    cohort = str(source[0] or '')[:4]
    if not (cohort.isdigit() and 1961 <= int(cohort) <= 2005 and source[1] in ('男', '女')):
        continue
    vaccination_dates = sorted(day for day in (parse_date(x) for x in source[4:12]) if day)
    if len(vaccination_dates) < 4:
        continue
    relocation, death = parse_date(source[2]), parse_date(source[3])
    last_day = min(OBS_END, relocation or OBS_END,
                   death + timedelta(days=1) if death else OBS_END)
    if last_day <= OBS_START:
        continue
    eligible = False
    for i, day in enumerate(vaccination_dates):
        dose = i + 1
        eligible |= qualifies(day, dose)
        if dose < 4 or not eligible:
            continue
        if day >= last_day:
            break
        start = max(OBS_START, day)
        stop = min(last_day, vaccination_dates[i + 1] if i + 1 < len(vaccination_dates) else OBS_END)
        if stop <= start:
            continue
        death_in_episode = death is not None and start <= death < stop and (relocation is None or death < relocation)
        current = start
        while current < stop:
            boundary = min(stop, next_month(current))
            event = int(death_in_episode and death + timedelta(days=1) == boundary)
            rows.append((person_id, cohort, int(source[1] == '男'),
                         str(dose) if dose < 7 else '7+', current.strftime('%Y-%m'),
                         (current - day).days, (boundary - day).days, event))
            current = boundary

df = pd.DataFrame(rows, columns=['pid', 'cohort', 'male', 'dose', 'month',
                                 'entry', 'stop', 'event'])
if df.empty:
    raise RuntimeError('No eligible intervals. Check the input spreadsheet.')
df['age_sex'] = df['cohort'] + '_' + df['male'].astype(str)
# Keep the same separation handling as the published model.
valid_strata = set(df.groupby('age_sex')['event'].sum().loc[lambda x: x > 0].index)
df = df.loc[df['age_sex'].isin(valid_strata)].reset_index(drop=True)
print('Eligible participants:', df['pid'].nunique(), 'Deaths:', int(df['event'].sum()))

# Breslow Cox partial likelihood, with the national mortality series as a fixed offset.
strata = sorted(df['age_sex'].unique())
doses = ['4', '5', '6', '7+']
num_groups = len(strata) * 4
num_coeff = 3 + len(strata) - 1
X = np.zeros((num_groups, num_coeff))
for s in range(len(strata)):
    for d in range(4):
        g = 4 * s + d
        if d:
            X[g, d - 1] = 1
        if s:
            X[g, s + 2] = 1

sidx = pd.Categorical(df['age_sex'], categories=strata).codes
didx = pd.Categorical(df['dose'], categories=doses).codes
group = (4 * sidx + didx).astype('int32')
entry = df['entry'].to_numpy('int32')
stop = df['stop'].to_numpy('int32')
event = df['event'].to_numpy('int8')
offset = df['month'].map(MONTH_WEIGHT).to_numpy('float64')
if not np.isfinite(offset).all() or not (offset > 0).all():
    raise ValueError('Missing or invalid national mortality offset month.')
max_time = int(stop.max()) + 2
changes = np.zeros((num_groups, max_time + 1))
np.add.at(changes, (group, entry + 1), offset)
np.add.at(changes, (group, stop + 1), -offset)
risk = np.cumsum(changes, axis=1).T
risk[np.abs(risk) < 1e-6] = 0
event_times, death_count = np.unique(stop[event == 1], return_counts=True)
R = risk[event_times]
observed_x = np.bincount(group[event == 1], minlength=num_groups) @ X


def likelihood(beta):
    weights = R * np.exp(X @ beta)
    denominator = weights.sum(axis=1)
    mean_x = weights @ X / denominator[:, None]
    return (-observed_x @ beta + death_count @ np.log(denominator),
            -observed_x + (death_count[:, None] * mean_x).sum(axis=0))


fit = minimize(likelihood, np.zeros(num_coeff), jac=True, method='BFGS',
               options={'maxiter': 1200, 'gtol': 1e-7})
beta = fit.x
weights = R * np.exp(X @ beta)
s0 = weights.sum(axis=1)
mean_x = weights @ X / s0[:, None]
second = np.einsum('tk,kij->tij', weights, X[:, :, None] * X[:, None, :]) / s0[:, None, None]
information = np.einsum('t,tij->ij', death_count,
                        second - mean_x[:, :, None] * mean_x[:, None, :])
inv_information = np.linalg.pinv(information, rcond=1e-12)

# Individual-clustered sandwich covariance for multiple intervals per person.
cum_hazard = np.zeros(max_time + 1)
cum_mean = np.zeros((max_time + 1, num_coeff))
cum_hazard[event_times] = death_count / s0
cum_mean[event_times] = mean_x * (death_count / s0)[:, None]
cum_hazard = np.cumsum(cum_hazard)
cum_mean = np.cumsum(cum_mean, axis=0)
mean_at_event = np.zeros((max_time + 1, num_coeff))
mean_at_event[event_times] = mean_x
weighted_risk = offset * np.exp(X @ beta)[group]
ids, first = np.unique(df['pid'].to_numpy('int32'), return_index=True)
if not np.all(np.diff(df['pid'].to_numpy('int32')) >= 0):
    raise ValueError('Person intervals must be grouped together.')
score = np.empty((len(ids), num_coeff))
hazard_diff = cum_hazard[stop] - cum_hazard[entry]
for j in range(num_coeff):
    mean_diff = cum_mean[stop, j] - cum_mean[entry, j]
    score[:, j] = np.add.reduceat(
        event * (X[group, j] - mean_at_event[stop, j])
        - weighted_risk * (X[group, j] * hazard_diff - mean_diff), first)
robust = inv_information @ (score.T @ score) @ inv_information
robust_se = np.sqrt(np.maximum(0, np.diag(robust)))

# Figure 3A input (only dose contrasts shown in the manuscript).
coef = []
for j, term in enumerate(('dose_5', 'dose_6', 'dose_7+')):
    b, se = beta[j], robust_se[j]
    coef.append({'term': term, 'coef': b, 'HR': np.exp(b),
                 'CI_low': np.exp(b - 1.96 * se), 'CI_high': np.exp(b + 1.96 * se),
                 'p_cluster': 2 * norm.sf(abs(b / se))})
pd.DataFrame(coef).to_csv(ROOT / 'cox_coefficients.csv', index=False)

# Figure 3B input: Breslow increments by elapsed day. The plotting script
# applies 60-day Gaussian smoothing, pointwise confidence bands and day 0-900 scaling.
days = np.arange(901, dtype=int)
increments = np.zeros(len(days))
counts = np.zeros(len(days), dtype=int)
valid = event_times <= 900
increments[event_times[valid]] = death_count[valid] / s0[valid]
counts[event_times[valid]] = death_count[valid]
pd.DataFrame({'elapsed_days': days,
              'cox_breslow_daily_increment': increments,
              'death_events_on_day': counts}).to_csv(
                  ROOT / 'cox_baseline_hazard_curve.csv', index=False)
print(pd.DataFrame(coef).to_string(index=False))
print('Optimizer:', fit.message)
print('Saved: two CSV files')
