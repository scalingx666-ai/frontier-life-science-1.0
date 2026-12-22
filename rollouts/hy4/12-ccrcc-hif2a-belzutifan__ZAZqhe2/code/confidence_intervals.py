import openpyxl
import numpy as np
import scipy.stats as stats
import statsmodels.formula.api as smf
import pandas as pd

workbook_a = openpyxl.load_workbook('JCI201639.sdval.xlsx', data_only=False)
workbook_b = openpyxl.load_workbook('JCI204613.sdval.xlsx', data_only=False)


def values(sheet, row, start, count, workbook=workbook_a):
    worksheet = workbook[sheet]
    return np.array([worksheet.cell(row, start + offset).value for offset in range(count)], dtype=float)


def welch_ci(label, control, treatment):
    difference = treatment.mean() - control.mean()
    standard_error = np.sqrt(control.var(ddof=1) / len(control) + treatment.var(ddof=1) / len(treatment))
    numerator = (control.var(ddof=1) / len(control) + treatment.var(ddof=1) / len(treatment)) ** 2
    denominator = (control.var(ddof=1) / len(control)) ** 2 / (len(control) - 1) + (treatment.var(ddof=1) / len(treatment)) ** 2 / (len(treatment) - 1)
    degrees = numerator / denominator
    critical = stats.t.ppf(0.975, degrees)
    print(f'{label}: difference={difference:.6g}; Welch 95% CI=[{difference-critical*standard_error:.6g}, {difference+critical*standard_error:.6g}]; df={degrees:.6g}')


def paired_ci(label, difference):
    mean = difference.mean()
    standard_error = difference.std(ddof=1) / np.sqrt(len(difference))
    critical = stats.t.ppf(0.975, len(difference) - 1)
    print(f'{label}: mean difference={mean:.6g}; paired 95% CI=[{mean-critical*standard_error:.6g}, {mean+critical*standard_error:.6g}]; n={len(difference)}')


print('=== C1/CI key effect estimates with 95% confidence intervals ===')
target_ev = np.concatenate([values('Figure 1', row, 2, 3) for row in range(9, 13)])
target_wt = np.concatenate([values('Figure 1', row, 5, 3) for row in range(9, 13)])
welch_ci('Figure1L HIF2a WT minus EV on four targeted sgRNAs', target_ev, target_wt)
for panel, row in [('H', 11), ('I', 15), ('J', 19)]:
    welch_ci(f'Figure3{panel} HIF2a rescue minus GFP', values('Figure 3', row, 8, 3), values('Figure 3', row, 11, 3))
welch_ci('SupFig4L row16 HIF2a OE minus EV', values('Supplement Figure 4', 16, 2, 3), values('Supplement Figure 4', 16, 5, 3))
welch_ci('SupFig4N PT2977 2um minus control', values('Supplement Figure 4', 20, 2, 3), values('Supplement Figure 4', 20, 11, 3))
gfp_row, hif_row = values('FIgure 6', 11, 2, 15), values('FIgure 6', 12, 2, 15)
records = []
for index, guide in enumerate(['sgCtrl', 'sg3', 'sg5', 'sg8', 'sg9']):
    for condition, offset in [('GFP', 0), ('HIF2a', 1)]:
        source = gfp_row if condition == 'GFP' else hif_row
        for value in source[3 * index:3 * index + 3]:
            records.append({'value': value, 'condition': condition, 'targeted': 'yes' if guide != 'sgCtrl' else 'no'})
model = smf.ols('value ~ C(condition)*C(targeted)', data=pd.DataFrame(records)).fit()
key = 'C(condition)[T.HIF2a]:C(targeted)[T.yes]'
interval = model.conf_int().loc[key]
print(f'Figure6I rescue difference-in-differences: estimate={model.params[key]:.6g}; OLS 95% CI=[{interval[0]:.6g}, {interval[1]:.6g}]; p={model.pvalues[key]:.6g}')
worksheet = workbook_b['Fig 4G']
for cohort, control_col, bel_col in [('healthy donor', 1, 2), ('patient peripheral', 5, 6)]:
    difference = np.array([worksheet.cell(row, bel_col).value - worksheet.cell(row, control_col).value for row in range(3, 8)], dtype=float)
    paired_ci(f'Fig4G {cohort} belzutifan minus control', difference)
worksheet = workbook_b['Fig S7B']
g323 = np.array([worksheet.cell(row, 3).value - worksheet.cell(row, 2).value for row in range(3, 6)])
wt = np.array([worksheet.cell(row, 6).value - worksheet.cell(row, 5).value for row in range(3, 6)])
paired_ci('FigS7B WT-minus-G323E drug interaction', wt - g323)
worksheet = workbook_b['Fig S2B']
for environment, baseline_row, treatment_row in [('normoxia', 2, 3), ('hypoxia', 5, 6)]:
    baseline = values('Fig S2B', baseline_row, 8, 3, workbook_b)
    treatment = values('Fig S2B', treatment_row, 8, 3, workbook_b)
    welch_ci(f'FigS2B {environment} NDRG1 belzutifan minus DMSO', baseline, treatment)
