#!/usr/bin/env python3
"""Reproduce the national monthly all-cause mortality log-offset for the Matsudo Cox model.

Inputs in this script's directory:
  matsudo.xlsx  (user-provided individual records; DO NOT redistribute without authorization)
  national_monthly_deaths_birth5_sex.csv
  national_oct1_population_by_age_sex_2021_2025.csv

Output: matsudo_weighted_national_monthly_curve.csv

National death counts are month x sex x five-year birth cohort (1961-2005).
National total population (all nationalities) is the October 1 single-age x sex
estimates, in persons (original statistics were expressed in 1,000 persons).
For a calendar-year birth cohort we approximate its October 1 size by assigning
0.75 of the lower-age bound year's age population to the older-age cohort,
reflecting birthdays elapsed by October 1; then interpolate between October 1
anchors to the 15th day of each calendar month. These are approximations.
Matsudo weights are frozen to the baseline resident composition by birth-5-year
cohort and sex. The resulting monthly annualized rates are centered by the
geometric mean over 2022-05 through 2025-03 to yield a log-offset fixed at 1.
"""

from pathlib import Path
from datetime import date
from calendar import monthrange
import re
import zipfile

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
MONTHS = pd.period_range('2022-05', '2025-03', freq='M')
SEXES = ('female', 'male')
MATSUDO_SEX = {'女': 'female', '男': 'male'}
COHORTS = range(1961, 2006, 5)


def matsudo_baseline_weights(filename):
    """Stream the large xlsx without storing personal data in the output."""
    from lxml import etree
    row_pattern = re.compile(rb'<row r="(\d+)"')
    cell_pattern = re.compile(rb'<c r="([A-Z]+)\d+"(?: t="s")?><v>([^<]+)</v></c>')
    counts = {}
    with zipfile.ZipFile(filename) as z:
        # Input format: Excel worksheet 1, birth-year cohort in A, sex in B.
        shared = [''.join(node.itertext()) for node in etree.fromstring(z.read('xl/sharedStrings.xml'))]
        with z.open('xl/worksheets/sheet1.xml') as sheet:
            remainder = b''
            while True:
                chunk = sheet.read(1 << 22)
                if not chunk and not remainder:
                    break
                fragments = (remainder + chunk).split(b'</row>')
                remainder = fragments.pop()
                for record in fragments:
                    found = row_pattern.search(record)
                    if not found or int(found.group(1)) == 1:
                        continue
                    fields = {}
                    for match in cell_pattern.finditer(record):
                        col = match.group(1).decode()
                        if col not in ('A', 'B'):
                            continue
                        value = match.group(2).decode()
                        fields[col] = shared[int(value)] if b' t="s"' in match.group(0) else value
                    birth = str(fields.get('A', ''))[:4]
                    sex = MATSUDO_SEX.get(fields.get('B'))
                    if birth.isdigit() and 1961 <= int(birth) <= 2005 and sex in SEXES:
                        start = 1961 + ((int(birth) - 1961) // 5) * 5
                        counts[(sex, start)] = counts.get((sex, start), 0) + 1
                if not chunk:
                    break
    result = pd.DataFrame([{'sex': sex, 'birth_start': birth_start, 'matsudo_population': count}
                           for (sex, birth_start), count in sorted(counts.items())])
    if len(result) != 18 or (result['matsudo_population'] <= 0).any():
        raise ValueError('Expected 18 nonempty Matsudo sex-by-birth-cohort groups.')
    print(f'Matsudo baseline: {int(result.matsudo_population.sum()):,} people in 18 groups')
    return result


def national_cohort_population_at_october(single_age):
    """Birth cohort population estimate at each Oct 1, using 0.75/0.25 age mixing."""
    lookup = single_age.set_index(['year', 'sex', 'age'])['population']
    rows = []
    for year in range(2021, 2026):
        for sex in SEXES:
            for birth in COHORTS:
                # At Oct 1, ~75% of birth-year individuals have had birthday.
                lower = sum(float(lookup.loc[year, sex, year - by - 1]) for by in range(birth, birth + 5))
                upper = sum(float(lookup.loc[year, sex, year - by]) for by in range(birth, birth + 5))
                population = 0.25 * lower + 0.75 * upper
                rows.append((year, sex, birth, population))
    return pd.DataFrame(rows, columns=['year', 'sex', 'birth_start', 'population'])


def national_monthly_population(october):
    anchors = {(r.sex, int(r.birth_start), int(r.year)): float(r.population)
               for r in october.itertuples(index=False)}
    rows = []
    for period in MONTHS:
        y, m = period.year, period.month
        mid = date(y, m, 15)
        first_year = y - 1 if m < 10 else y
        t0, t1 = date(first_year, 10, 1), date(first_year + 1, 10, 1)
        frac = (mid - t0).days / (t1 - t0).days
        for sex in SEXES:
            for birth in COHORTS:
                p0 = anchors[sex, birth, first_year]
                p1 = anchors[sex, birth, first_year + 1]
                rows.append((y, m, sex, birth, p0 * (1 - frac) + p1 * frac))
    return pd.DataFrame(rows, columns=['year', 'month', 'sex', 'birth_start', 'population'])


def main():
    deaths = pd.read_csv(ROOT / 'national_monthly_deaths_birth5_sex.csv', encoding='utf-8-sig')
    age = pd.read_csv(ROOT / 'national_oct1_population_by_age_sex_2021_2025.csv', encoding='utf-8-sig')
    weights = matsudo_baseline_weights(ROOT / 'matsudo.xlsx')
    population = national_monthly_population(national_cohort_population_at_october(age))

    key = ['year', 'month', 'sex', 'birth_start']
    joined = deaths.merge(population, on=key, how='inner', validate='one_to_one')
    expected = len(MONTHS) * len(SEXES) * len(COHORTS)
    if len(joined) != expected or len(deaths) != expected:
        raise ValueError(f'Expected {expected} national deaths/population observations; got {len(joined)}')
    joined = joined.merge(weights, on=['sex', 'birth_start'], validate='many_to_one')
    joined['month_str'] = joined.apply(lambda r: f'{int(r.year):04d}-{int(r.month):02d}', axis=1)
    joined['days'] = joined.apply(lambda r: monthrange(int(r.year), int(r.month))[1], axis=1)
    joined['annual_rate'] = joined.deaths / (joined.population * joined.days / 365.25)
    joined['weighted_rate'] = joined.annual_rate * joined.matsudo_population
    monthly = joined.groupby('month_str', sort=True, as_index=False).agg(
        weighted_sum=('weighted_rate', 'sum'),
        weights_sum=('matsudo_population', 'sum'))
    monthly['matsudo_std_rate'] = monthly.weighted_sum / monthly.weights_sum
    geometric_mean = float(np.exp(np.log(monthly.matsudo_std_rate).mean()))
    monthly['national_log_rate_ratio'] = np.log(monthly.matsudo_std_rate / geometric_mean)
    monthly['national_relative_rate'] = monthly.matsudo_std_rate / geometric_mean
    output = ROOT / 'matsudo_weighted_national_monthly_curve.csv'
    monthly.to_csv(output, index=False, encoding='utf-8-sig')
    print('Saved', output.name, 'months:', len(monthly))


if __name__ == '__main__':
    main()
