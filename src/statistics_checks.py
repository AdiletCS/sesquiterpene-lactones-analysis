"""Verbatim statistical functions from the verified reviewer audit; no method changes."""
from fractions import Fraction
import numpy as np
import pandas as pd
from scipy.stats import pearsonr

def exact_values(df):
    df = df.copy()
    for c in ['S','O']:
        df[c] = df[c+'_exact'].map(lambda x: float(Fraction(x)))
    return df

def summary(df, sample, unit):
    d = exact_values(df)
    n = len(d)
    r = None
    note = 'Описательная корреляция; не доказывает независимость или причинность'
    if n < 3:
        note = 'Менее 3 наблюдений; содержательная интерпретация корреляции невозможна'
    elif d.S.nunique() == 1 or d.O.nunique() == 1:
        note = 'Корреляция не определена: один из показателей постоянен'
    else:
        r = float(pearsonr(d.S, d.O).statistic)
        if n < 10:
            note += '; менее 10 наблюдений, малая выборка'
    out = dict(sample=sample, unit=unit, n=n, n_npass_ids=d.np_id.nunique(),
               pearson_r=r, interpretation=note)
    for c in ['S','O']:
        out.update({c+'_mean': float(sum(map(Fraction,d[c+'_exact']),Fraction())/n) if n else None,
                    c+'_min': d[c].min(), c+'_max': d[c].max(), c+'_median':d[c].median()})
    return out

def taxon_statistics(obs, rank):
    """Exact pair weighting and exact arithmetic mean of species means."""
    keys = [rank, 'family'] if rank != 'family' else ['family']
    use = obs[obs[rank].ne('')].drop_duplicates(['np_id','species','family'])
    if (obs.groupby('np_id')[['S_exact','O_exact']].nunique()>1).any().any():
        raise ValueError('Conflicting S/O for one NPASS ID')
    rows = []
    for identity, part in use.groupby(keys, sort=True):
        if not isinstance(identity, tuple): identity=(identity,)
        row = dict(zip(keys, identity))
        row.update(n_species=part.species.nunique(), n_npass_ids=part.np_id.nunique(),
                   n_unique_structures=part.canonical_smiles.nunique(), n_pairs=len(part),
                   sample='2811 NPASS ID; подтверждённые виды',
                   method_pairs='Среднее по уникальным парам NPASS ID–вид',
                   method_species='Среднее видовых средних; одинаковый вес каждого вида')
        for c in ['S','O']:
            vals = part[c+'_exact'].map(Fraction)
            pair = sum(vals,Fraction())/len(vals)
            means = [sum(map(Fraction, s[c+'_exact']),Fraction())/len(s)
                     for _,s in part.groupby('species')]
            equal = sum(means,Fraction())/len(means)
            row.update({f'EA_{c}_pairs':float(pair), f'EA_{c}_species':float(equal),
                        f'EA_{c}_pairs_exact':str(pair),f'EA_{c}_species_exact':str(equal),
                        f'delta_EA_{c}':float(equal-pair),f'min_{c}':float(min(vals)),
                        f'max_{c}':float(max(vals))})
        rows.append(row)
    d=pd.DataFrame(rows)
    for c in ['S','O']:
        for method in ['pairs','species']:
            d[f'rank_{c}_{method}']=d.groupby('family')[f'EA_{c}_{method}'].rank(method='min',ascending=False)
        d[f'rank_change_{c}']=d[f'rank_{c}_species']-d[f'rank_{c}_pairs']
    return d

def broad_type(code):
    if code.startswith('1.1'): return 'Гваянолиды и производные'
    if code.startswith('1.2.1'): return 'Эремофиланолиды и производные'
    if code.startswith('1.2'): return 'Эвдесманолиды и производные'
    if code in ['1','1F','1.3','1.4','1.6']:return 'Гермакранолиды и геометрические варианты'
    return 'Прочие типы'

def distributions(df, sample):
    rows=[]
    for level, keys in [('Точный код', df.skeletal_code),
                        ('Укрупнённая группа',df.skeletal_code.map(broad_type))]:
        for code,n in keys.value_counts().items():
            rows.append(dict(sample=sample,unit='Уникальный NPASS ID',classification_level=level,
                        skeletal_type=code,numerator=int(n),denominator=len(df),percent=100*n/len(df)))
    for label,mask in [('Только точные коды 1.1 и 1.2',df.skeletal_code.isin(['1.1','1.2'])),
                       ('Коды 1.1* и 1.2*, кроме 1.2.1*',df.skeletal_code.map(broad_type).isin(
                           ['Гваянолиды и производные','Эвдесманолиды и производные']))]:
        rows.append(dict(sample=sample,unit='Уникальный NPASS ID',classification_level='Проверка процентов',
                    skeletal_type=label,numerator=int(mask.sum()),denominator=len(df),percent=100*mask.mean()))
    return pd.DataFrame(rows)
