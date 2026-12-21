#!/usr/bin/env python3
"""sensitivity analyses for Matsudo Cox models.

Run in a folder containing matsudo.xlsx and, for offset models,
  matsudo_weighted_national_monthly_curve.csv.

Models: A (original, national offset), B (no offset),
        C (national offset, max 180 days/episode),
        D (national offset, max 360 days/episode).

A clustered Wald test of the joint dose-by-log(elapsed time) interaction
is provided for each model, for assessing proportional hazards.


Results are output to outputs/. No input data are modified.
The horizon analysis is a follow-up-duration sensitivity analysis, NOT
an adjustment for informative censoring or unmeasured health status.
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')

from datetime import date, timedelta
from pathlib import Path
import re
import zipfile
import warnings
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.stats import norm, spearmanr, chi2

ROOT = Path(__file__).resolve().parent
OUT = ROOT / 'outputs'
OUT.mkdir(exist_ok=True)
OBS_START, OBS_END = date(2022, 5, 25), date(2025, 4, 1)
PERIODS = ((date(2022, 5, 25), date(2022, 9, 19), 4),
           (date(2023, 5, 8), date(2023, 9, 19), 3))
COLUMNS = ['A', 'B', 'C', 'D', 'E', 'H', 'K', 'N', 'Q', 'T', 'W', 'Z']
COLUMN_INDEX = {name: i for i, name in enumerate(COLUMNS)}
ROW_TAG = re.compile(rb'<row r="(\d+)"')
CELL_TAG = re.compile(rb'<c r="([A-Z]+)\d+"(?: t="s")?><v>([^<]+)</v></c>')
DOSES = ['4', '5', '6', '7+']
MODELS = [('A', True, None), ('B', False, None),
          ('C', True, 180), ('D', True, 360)]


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
                        if idx is not None:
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
    return any(start <= day <= end and dose >= minimum for start, end, minimum in PERIODS)


def read_people():
    people = []
    for pid, source in enumerate(workbook_rows(ROOT / 'matsudo.xlsx')):
        cohort = str(source[0] or '')[:4]
        if not (cohort.isdigit() and 1961 <= int(cohort) <= 2005 and source[1] in ('男', '女')):
            continue
        vaccinations = sorted(d for d in (parse_date(v) for v in source[4:12]) if d)
        if len(vaccinations) < 4:
            continue
        people.append((pid, cohort, int(source[1] == '男'),
                       parse_date(source[2]), parse_date(source[3]), vaccinations))
    return people


def make_intervals(people, horizon=None):
    rows = []
    for pid, cohort, male, relocation, death, vacc_dates in people:
        last = min(OBS_END, relocation or OBS_END,
                   death + timedelta(days=1) if death else OBS_END)
        if last <= OBS_START:
            continue
        eligible = False
        for i, day in enumerate(vacc_dates):
            dose = i + 1
            eligible |= qualifies(day, dose)
            if dose < 4 or not eligible:
                continue
            if day >= last:
                break
            start = max(OBS_START, day)
            next_dose = vacc_dates[i + 1] if i + 1 < len(vacc_dates) else OBS_END
            actual_next = min(last, next_dose, OBS_END)
            horizon_end = day + timedelta(days=horizon) if horizon is not None else OBS_END
            stop = min(actual_next, horizon_end)
            if stop <= start:
                continue
            death_in_episode = bool(death and start <= death < stop and
                                    (relocation is None or death < relocation))
            end_reason = ('death' if death_in_episode else
                          'horizon' if horizon is not None and horizon_end <= actual_next else
                          'next_vaccination' if next_dose <= last and next_dose < OBS_END else
                          'relocation' if relocation and relocation <= OBS_END and relocation <= next_dose and relocation <= last else
                          'study_end')
            current = start
            while current < stop:
                boundary = min(stop, next_month(current))
                event = int(death_in_episode and death + timedelta(days=1) == boundary)
                rows.append((pid, cohort, male, str(dose) if dose < 7 else '7+',
                             current.strftime('%Y-%m'), (current - day).days,
                             (boundary - day).days, event,
                             int(boundary == stop), end_reason if boundary == stop else ''))
                current = boundary
    df = pd.DataFrame(rows, columns=['pid', 'cohort', 'male', 'dose', 'month',
                                     'entry', 'stop', 'event', 'episode_end', 'end_reason'])
    if df.empty:
        raise RuntimeError('No eligible observations: check source data.')
    df['age_sex'] = df['cohort'] + '_' + df['male'].astype(str)
    return df


def describe(df, model):
    totals = []
    for dose in DOSES:
        sub = df.loc[df.dose == dose]
        ends = sub.loc[sub.episode_end == 1, 'end_reason'].value_counts()
        totals.append({'model': model, 'dose': dose,
                       'unique_participants': sub.pid.nunique(),
                       'episodes': int(sub.episode_end.sum()),
                       'deaths': int(sub.event.sum()),
                       'person_days': int((sub.stop - sub.entry).sum()),
                       'person_years': float((sub.stop - sub.entry).sum() / 365.25),
                       'next_dose_ends': int(ends.get('next_vaccination', 0)),
                       'horizon_ends': int(ends.get('horizon', 0)),
                       'relocation_ends': int(ends.get('relocation', 0)),
                       'study_end_ends': int(ends.get('study_end', 0))})
    return pd.DataFrame(totals)


def fit_cox(df, month_weight, model):
    strata = sorted(df.age_sex.unique())
    k = len(strata) * 4
    p = 3 + len(strata) - 1
    X = np.zeros((k, p))
    for s in range(len(strata)):
        for d in range(4):
            g = 4 * s + d
            if d:
                X[g, d - 1] = 1
            if s:
                X[g, s + 2] = 1
    si = pd.Categorical(df.age_sex, categories=strata).codes
    di = pd.Categorical(df.dose, categories=DOSES).codes
    group = (4 * si + di).astype('int32')
    entry = df.entry.to_numpy('int32')
    stop = df.stop.to_numpy('int32')
    event = df.event.to_numpy('int8')
    offset = df.month.map(month_weight).to_numpy('float64') if month_weight is not None else np.ones(len(df))
    if not np.isfinite(offset).all() or not (offset > 0).all():
        raise ValueError('Missing or invalid national mortality offset months.')
    maxt = int(stop.max()) + 2
    change = np.zeros((k, maxt + 1))
    np.add.at(change, (group, entry + 1), offset)
    np.add.at(change, (group, stop + 1), -offset)
    risk = np.cumsum(change, axis=1).T
    risk[np.abs(risk) < 1e-7] = 0
    times, counts = np.unique(stop[event == 1], return_counts=True)
    R = risk[times]
    observed = np.bincount(group[event == 1], minlength=k) @ X

    def likelihood(beta):
        weights = R * np.exp(X @ beta)
        den = weights.sum(axis=1)
        if np.any(den <= 0):
            raise ValueError('Empty risk set at an event time.')
        xbar = weights @ X / den[:, None]
        return (-observed @ beta + counts @ np.log(den),
                -observed + (counts[:, None] * xbar).sum(axis=0))

    fit = minimize(likelihood, np.zeros(p), method='BFGS', jac=True,
                   options={'maxiter': 1200, 'gtol': 1e-7})
    beta = fit.x
    weights = R * np.exp(X @ beta)
    s0 = weights.sum(axis=1)
    xbar = weights @ X / s0[:, None]
    second = np.einsum('tk,kij->tij', weights, X[:, :, None] * X[:, None, :]) / s0[:, None, None]
    info = np.einsum('t,tij->ij', counts, second - xbar[:, :, None] * xbar[:, None, :])
    inv = np.linalg.pinv(info, rcond=1e-12)

    # Same participant-cluster robust covariance calculation as the input program.
    ch = np.zeros(maxt + 1)
    cm = np.zeros((maxt + 1, p))
    ch[times] = counts / s0
    cm[times] = xbar * (counts / s0)[:, None]
    ch = np.cumsum(ch)
    cm = np.cumsum(cm, axis=0)
    mean_event = np.zeros((maxt + 1, p))
    mean_event[times] = xbar
    weighted = offset * np.exp(X @ beta)[group]
    ids, first = np.unique(df.pid.to_numpy('int32'), return_index=True)
    if not np.all(np.diff(df.pid.to_numpy('int32')) >= 0):
        raise ValueError('Intervals must be sorted by participant ID.')
    hazard_diff = ch[stop] - ch[entry]
    score = np.empty((len(ids), p))
    for j in range(p):
        mean_diff = cm[stop, j] - cm[entry, j]
        score[:, j] = np.add.reduceat(
            event * (X[group, j] - mean_event[stop, j]) -
            weighted * (X[group, j] * hazard_diff - mean_diff), first)
    cov = inv @ (score.T @ score) @ inv
    se = np.sqrt(np.maximum(0, np.diag(cov)))
    results = []
    for j, label in enumerate(['dose_5', 'dose_6', 'dose_7+']):
        b, stderr = beta[j], se[j]
        results.append({'model': model, 'term': label, 'coef': b,
                        'HR': np.exp(b), 'CI_low': np.exp(b - 1.96 * stderr),
                        'CI_high': np.exp(b + 1.96 * stderr),
                        'p_cluster': 2 * norm.sf(abs(b / stderr)) if stderr > 0 else np.nan,
                        'converged': bool(fit.success), 'optimizer_message': str(fit.message)})

    # Schoenfeld residuals are descriptive diagnostics ONLY. Correlations and
    # associated nominal p-values are NOT a formal cluster-robust PH test.
    event_idx = np.flatnonzero(event == 1)
    loc = np.searchsorted(times, stop[event_idx])
    elapsed = stop[event_idx]
    residual = X[group[event_idx], :3] - xbar[loc, :3]
    ph = []
    for j, term in enumerate(['dose_5', 'dose_6', 'dose_7+']):
        rho, nominal_p = spearmanr(np.log1p(elapsed), residual[:, j])
        ph.append({'model': model, 'term': term,
                   'spearman_rho_log_elapsed': rho,
                   'nominal_p_not_cluster_adjusted': nominal_p,
                   'events': len(event_idx),
                   'note': 'Exploratory residual trend only; not a formal clustered PH test'})
    diag = pd.DataFrame({'model': model, 'pid': df.pid.to_numpy()[event_idx],
                         'elapsed_day_at_death': elapsed,
                         'schoenfeld_dose5': residual[:, 0],
                         'schoenfeld_dose6': residual[:, 1],
                         'schoenfeld_dose7plus': residual[:, 2]})
    diag.to_csv(OUT / f'model_{model}_schoenfeld_residuals.csv', index=False)
    if not fit.success:
        warnings.warn(f'Model {model}: optimizer did not report success: {fit.message}')
    return pd.DataFrame(results), pd.DataFrame(ph), bool(fit.success)



def test_dose_time_interaction(df, month_weight, model):
    """Cluster-robust 3-df Wald test of dose x log(1 + elapsed days / 30).

    At event time t, all active records use the *same* elapsed-time clock t.
    This permits aggregated risk sets and exact episode-level cluster scores
    for the time-varying interaction covariates using Breslow ties.
    Main dose effects are centered at elapsed day 180 in this alternative model.
    The test does not resolve confounding or informative interval termination.
    """
    strata = sorted(df.age_sex.unique())
    k = len(strata) * 4
    p_base = 3 + len(strata) - 1
    p = p_base + 3
    base = np.zeros((k, p))
    for s in range(len(strata)):
        for d in range(4):
            g = 4*s + d
            if d:
                base[g, d-1] = 1
                base[g, p_base + d-1] = 1  # multiplied by g(t) below
            if s:
                base[g, s+2] = 1
    si = pd.Categorical(df.age_sex, categories=strata).codes
    di = pd.Categorical(df.dose, categories=DOSES).codes
    group = (4*si + di).astype('int32')
    entry = df.entry.to_numpy('int32')
    stop = df.stop.to_numpy('int32')
    event = df.event.to_numpy('int8')
    offset = (df.month.map(month_weight).to_numpy('float64')
              if month_weight is not None else np.ones(len(df)))
    if not np.isfinite(offset).all() or np.any(offset <= 0):
        raise ValueError('Invalid national mortality offset')
    maxt = int(stop.max())+2
    change = np.zeros((k, maxt+1))
    np.add.at(change, (group, entry+1), offset)
    np.add.at(change, (group, stop+1), -offset)
    risk = np.cumsum(change, axis=1).T
    risk[np.abs(risk) < 1e-7] = 0
    event_idx = np.flatnonzero(event == 1)
    times, counts = np.unique(stop[event_idx], return_counts=True)
    R = risk[times]
    log_elapsed = np.log1p(times.astype(float)/30.0) - np.log1p(180.0/30.0)
    Xt = np.broadcast_to(base, (len(times), k, p)).copy()
    Xt[:, :, p_base:] *= log_elapsed[:, None, None]
    event_pos = np.searchsorted(times, stop[event_idx])
    observed = Xt[event_pos, group[event_idx]].sum(axis=0)

    def objective(beta):
        lin = np.einsum('tkp,p->tk', Xt, beta)
        # Value range is moderate for this model, but avoid silent overflow.
        if np.max(lin) > 600 or np.min(lin) < -600:
            return 1e100, np.zeros(p)
        weights = R * np.exp(lin)
        den = weights.sum(axis=1)
        if np.any(den <= 0) or not np.isfinite(den).all():
            return 1e100, np.zeros(p)
        xbar = np.einsum('tk,tkp->tp', weights, Xt)/den[:, None]
        nll = -observed@beta + counts@np.log(den)
        grad = -observed + (counts[:, None]*xbar).sum(axis=0)
        return nll, grad

    fitted = minimize(objective, np.zeros(p), jac=True, method='BFGS',
                      options={'maxiter': 1400, 'gtol': 1e-6})
    beta = fitted.x
    weights = R * np.exp(np.einsum('tkp,p->tk', Xt, beta))
    den = weights.sum(axis=1)
    xbar = np.einsum('tk,tkp->tp', weights, Xt)/den[:, None]
    second = np.einsum('tk,tkp,tkq->tpq', weights, Xt, Xt)/den[:, None, None]
    info = np.einsum('t,tpq->pq', counts,
                     second - xbar[:,:,None]*xbar[:,None,:])
    inv = np.linalg.pinv(info, rcond=1e-12)

    # For each event time, calculate cluster-score expectation for every
    # age/sex-by-dose group. Cumulative sums permit quick interval subtraction.
    dh = counts/den
    expected_increments = (dh[:, None, None] * np.exp(np.einsum('tkp,p->tk', Xt, beta))[:,:,None]
                           * (Xt-xbar[:,None,:]))
    cum_by_time = np.zeros((maxt+1, k, p), dtype='float64')
    cum_by_time[times] = expected_increments
    np.cumsum(cum_by_time, axis=0, out=cum_by_time)
    score_rows = -offset[:,None] * (cum_by_time[stop, group] - cum_by_time[entry, group])
    score_rows[event_idx] += Xt[event_pos, group[event_idx]] - xbar[event_pos]
    ids, first = np.unique(df.pid.to_numpy('int32'), return_index=True)
    if np.any(np.diff(df.pid.to_numpy('int32')) < 0):
        raise ValueError('Intervals must be sorted by participant ID.')
    cluster_scores = np.add.reduceat(score_rows, first, axis=0)
    meat = cluster_scores.T @ cluster_scores
    cov = inv @ meat @ inv
    v_gamma = cov[p_base:, p_base:]
    gamma = beta[p_base:]
    # A cluster-robust joint Wald test of gamma_5=gamma_6=gamma_7+=0.
    rank = int(np.linalg.matrix_rank(v_gamma))
    if rank < 3:
        joint_stat = joint_p = np.nan
        warnings.warn(f'Model {model}: interaction covariance rank deficient ({rank}/3).')
    else:
        joint_stat = float(gamma @ np.linalg.solve(v_gamma, gamma))
        joint_p = float(chi2.sf(joint_stat, 3))
    joint = {'model':model, 'test':'joint_dose_x_log_elapsed_cluster_robust_wald',
             'wald_chi2':joint_stat, 'df':3, 'p_value':joint_p,
             'n_deaths':int(event.sum()), 'n_participants':len(ids),
             'converged':bool(fitted.success), 'optimizer_message':str(fitted.message),
             'time_transform':'log(1+elapsed_days/30)-log(1+180/30)',
             'interpretation':'Tests proportionality of dose HRs jointly; nominal under specified Cox model'}
    details = []
    se = np.sqrt(np.maximum(0, np.diag(cov)))
    for j, dose in enumerate(('5', '6', '7+')):
        idx = p_base+j
        b, stderr = beta[idx], se[idx]
        details.append({'model':model, 'dose':dose,
                        'interaction_log_HR_per_unit_log_time':b,
                        'cluster_robust_se':stderr,
                        'wald_z':b/stderr if stderr>0 else np.nan,
                        'p_value':2*norm.sf(abs(b/stderr)) if stderr>0 else np.nan,
                        'HR_at_day_180':float(np.exp(beta[j])),
                        'interaction_model_converged':bool(fitted.success)})
    if not fitted.success:
        warnings.warn(f'Model {model} interaction fit: {fitted.message}')
    return joint, details

def main():
    people = read_people()
    national_path = ROOT / 'matsudo_weighted_national_monthly_curve.csv'
    if national_path.exists():
        monthly = pd.read_csv(national_path)
        national = dict(zip(monthly.month_str, np.exp(monthly.national_log_rate_ratio)))
    else:
        raise FileNotFoundError('Missing national curve CSV: needed for Model A and horizon models.')
    intervals = {None: make_intervals(people, None),
                 180: make_intervals(people, 180),
                 360: make_intervals(people, 360)}
    base = intervals[None]
    zeros = (base.groupby('age_sex').agg(participants=('pid','nunique'),
                                        deaths=('event','sum'))
             .reset_index())
    zeros['excluded_original_model'] = zeros.deaths == 0
    zeros.to_csv(OUT / 'age_sex_exclusion_audit.csv', index=False)
    allowed = set(zeros.loc[zeros.deaths > 0, 'age_sex'])
    summaries, coefficients, phs, joint_tests, interaction_terms = [], [], [], [], []
    for model, offset_enabled, horizon in MODELS:
        # To isolate the effect of time horizon, apply the SAME categories that
        # were included in original A, not horizon-specific exclusion rules.
        df = intervals[horizon]
        df = df.loc[df.age_sex.isin(allowed)].reset_index(drop=True)
        summaries.append(describe(df, model))
        print(f'Model {model}: {df.pid.nunique()} participants, {df.event.sum()} deaths, {len(df)} rows')
        if df.event.sum() == 0:
            raise ValueError(f'Model {model}: no deaths.')
        coef, ph, success = fit_cox(df, national if offset_enabled else None, model)
        coefficients.append(coef)
        phs.append(ph)
        joint, details = test_dose_time_interaction(df, national if offset_enabled else None, model)
        joint_tests.append(joint)
        interaction_terms.extend(details)
        print('Dose-time interaction joint cluster-robust Wald p:', joint['p_value'])
        print(coef[['term','HR','CI_low','CI_high','p_cluster']].to_string(index=False))
    pd.concat(summaries, ignore_index=True).to_csv(OUT / 'dose_participant_death_personyears.csv', index=False)
    pd.concat(coefficients, ignore_index=True).to_csv(OUT / 'model_comparison_HR.csv', index=False)
    pd.concat(phs, ignore_index=True).to_csv(OUT / 'exploratory_schoenfeld_trends.csv', index=False)
    pd.DataFrame(joint_tests).to_csv(OUT / 'proportional_hazards_joint_test.csv', index=False)
    pd.DataFrame(interaction_terms).to_csv(OUT / 'proportional_hazards_interaction_coefficients.csv', index=False)
    print(f'Finished; outputs saved to {OUT}')
    print('IMPORTANT: Horizon models are NOT corrections for informative censoring.')
    print('PH residual correlations are exploratory; use the new clustered joint Wald interaction test.')


if __name__ == '__main__':
    main()
