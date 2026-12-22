import openpyxl
import numpy as np
import pandas as pd
import scipy.stats as stats
import statsmodels.formula.api as smf

workbook_a = openpyxl.load_workbook('JCI201639.sdval.xlsx', data_only=False)
workbook_b = openpyxl.load_workbook('JCI204613.sdval.xlsx', data_only=False)


def values(sheet, row, start, count, workbook=workbook_a):
    worksheet = workbook[sheet]
    return np.array([worksheet.cell(row, start + offset).value for offset in range(count)], dtype=float)


def describe(label, control, treatment):
    cm, tm = np.mean(control), np.mean(treatment)
    result = stats.ttest_ind(treatment, control, equal_var=False)
    print(f'{label}: control mean={cm:.6g} sd={np.std(control, ddof=1):.6g} n={len(control)}; '
          f'treatment mean={tm:.6g} sd={np.std(treatment, ddof=1):.6g} n={len(treatment)}; '
          f'difference={tm-cm:.6g}; ratio={tm/cm:.6g}; Welch p={result.pvalue:.6g}; statistic={result.statistic:.6g}')
    return cm, tm


def paired(label, control, treatment):
    difference = np.asarray(treatment) - np.asarray(control)
    result = stats.ttest_rel(treatment, control)
    print(f'{label}: control mean={np.mean(control):.6g}; treatment mean={np.mean(treatment):.6g}; '
          f'paired mean difference={np.mean(difference):.6g}; sd={np.std(difference, ddof=1):.6g}; '
          f'n={len(difference)}; t={result.statistic:.6g}; p={result.pvalue:.6g}; '
          f'differences={np.round(difference, 6).tolist()}')
    return difference


def cell_range(row, start, count):
    return f'{openpyxl.utils.get_column_letter(start)}{row}:{openpyxl.utils.get_column_letter(start+count-1)}{row}'


print('=== A1. Figure 1J: model selectivity of upstream sgRNAs, triplicates per group ===')
groups_1j = {'sgCtrl': 2, 'THOC2 sg1': 5, 'THOC2 sg2': 8, 'ALYREF sg1': 11, 'ALYREF sg2': 14}
for row, model in [(3, '786-O'), (4, 'A498'), (5, 'HKC8')]:
    control = values('Figure 1', row, 2, 3)
    print(f'{model}, sgCtrl {cell_range(row,2,3)} mean={control.mean():.6g}')
    for group, start in groups_1j.items():
        if group == 'sgCtrl':
            continue
        describe(f'  {model} {group} {cell_range(row,start,3)}', control, values('Figure 1', row, start, 3))

print('\n=== A2. Figure 1L: 786-O EV versus HIF-2alpha WT rescue ===')
sgctrl_ev, sgctrl_wt = values('Figure 1', 8, 2, 3), values('Figure 1', 8, 5, 3)
target_ev, target_wt = [], []
for row in range(9, 13):
    ev, wt = values('Figure 1', row, 2, 3), values('Figure 1', row, 5, 3)
    target_ev.extend(ev); target_wt.extend(wt)
    describe(f'  row {row} {cell_range(row,2,3)} vs {cell_range(row,5,3)}', ev, wt)
target_ev, target_wt = np.array(target_ev), np.array(target_wt)
describe('  pooled sgCtrl EV vs WT', sgctrl_ev, sgctrl_wt)
describe('  pooled four targeted sgRNAs EV vs WT', target_ev, target_wt)
print(f'  mean recovery of EV-sgCtrl deficit={(target_wt.mean()-target_ev.mean())/(sgctrl_ev.mean()-target_ev.mean()):.6g}')
rows = []
for construct, control, targeted in [('EV', sgctrl_ev, target_ev), ('WT', sgctrl_wt, target_wt)]:
    for category, vector in [('control', control), ('targeted', targeted)]:
        for value in vector:
            rows.append({'value': value, 'construct': construct, 'category': category})
frame = pd.DataFrame(rows)
model = smf.ols('value ~ C(construct)*C(category)', data=frame).fit()
print('  OLS interaction coefficient for WT x targeted=', model.params['C(construct)[T.WT]:C(category)[T.targeted]'],
      'p=', model.pvalues['C(construct)[T.WT]:C(category)[T.targeted]'], 'R2=', model.rsquared)

print('\n=== A3. Figure 3H/I/J: SOCS3 suppression and HIF-2alpha rescue ===')
for panel, row in [('H', 11), ('I', 15), ('J', 19)]:
    ev = values('Figure 3', row, 2, 3)
    socs3 = values('Figure 3', row, 5, 3)
    gfp = values('Figure 3', row, 8, 3)
    hif2a = values('Figure 3', row, 11, 3)
    print(f' Figure 3{panel} row {row}: EV {cell_range(row,2,3)}, SOCS3 {cell_range(row,5,3)}, SOCS3+GFP {cell_range(row,8,3)}, SOCS3+HIF-2a {cell_range(row,11,3)}')
    for label, treatment in [('SOCS3', socs3), ('SOCS3+GFP', gfp), ('SOCS3+HIF2a', hif2a)]:
        describe(f'  {panel} {label} vs EV', ev, treatment)
    describe(f'  {panel} HIF2a rescue vs GFP', gfp, hif2a)
    print(f'  {panel} fraction of GFP deficit recovered={(hif2a.mean()-gfp.mean())/(ev.mean()-gfp.mean()):.6g}')

print('\n=== A4. Figure 6D/F: guide efficacy and growth; Figure 6I: HIF-2alpha rescue ===')
guides_d = ['sgctrl'] + [f'sg{i}' for i in range(1, 10)] + ['sgmix']
guides_f = ['sgctrl'] + [f'sg{i}' for i in range(1, 10)]
means_d = np.array([values('FIgure 6', 3, 2 + 3 * index, 3).mean() for index in range(len(guides_d))])
means_f = np.array([values('FIgure 6', 7, 2 + 3 * index, 3).mean() for index in range(len(guides_f))])
for guide, efficacy, growth in zip(guides_f, means_d[:10], means_f):
    print(f'  {guide}: Figure6D mean={efficacy:.6g} relative={efficacy/means_d[0]:.6g}; Figure6F mean={growth:.6g} relative={growth/means_f[0]:.6g}')
print(f'  sgmix Figure6D mean={means_d[10]:.6g} relative={means_d[10]/means_d[0]:.6g}')
correlation = stats.pearsonr(means_d[:10], means_f)
print(f'  Pearson guide-efficacy vs growth correlation r={correlation.statistic:.6g} p={correlation.pvalue:.6g}')
guide_rescue = ['sgCtrl', 'sg3', 'sg5', 'sg8', 'sg9']
gfp_row, hif_row = values('FIgure 6', 11, 2, 15), values('FIgure 6', 12, 2, 15)
rescue_rows = []
for index, guide in enumerate(guide_rescue):
    gfp = gfp_row[3 * index:3 * index + 3]
    hif = hif_row[3 * index:3 * index + 3]
    print(f'  Figure6I {guide}: GFP mean={gfp.mean():.6g}; HIF2a mean={hif.mean():.6g}; difference={hif.mean()-gfp.mean():.6g}')
    describe(f'    Figure6I {guide} HIF2a vs GFP', gfp, hif)
    for condition, vector in [('GFP', gfp), ('HIF2a', hif)]:
        for value in vector:
            rescue_rows.append({'value': value, 'condition': condition, 'targeted': 'yes' if guide != 'sgCtrl' else 'no'})
rescue_frame = pd.DataFrame(rescue_rows)
rescue_model = smf.ols('value ~ C(condition)*C(targeted)', data=rescue_frame).fit()
key = 'C(condition)[T.HIF2a]:C(targeted)[T.yes]'
print(f'  rescue difference-in-differences coefficient={rescue_model.params[key]:.6g}; p={rescue_model.pvalues[key]:.6g}; R2={rescue_model.rsquared:.6g}')

print('\n=== A5. Supplement Figure 4J/L/N: named-model drug and HIF2a-overexpression groups ===')
for row, model in [(9, '786-O'), (10, 'A498'), (11, 'UMRC2')]:
    baseline = values('Supplement Figure 4', row, 2, 3)
    for dose, start in [('2um', 5), ('5um', 8)]:
        describe(f'  SupFig4J {model} {dose} {cell_range(row,start,3)} vs 0um {cell_range(row,2,3)}', baseline, values('Supplement Figure 4', row, start, 3))
ev_top, oe_top = values('Supplement Figure 4', 15, 2, 3), values('Supplement Figure 4', 15, 5, 3)
ev_bottom, oe_bottom = values('Supplement Figure 4', 16, 2, 3), values('Supplement Figure 4', 16, 5, 3)
describe('  SupFig4L row15 EV vs HIF2a OE', ev_top, oe_top)
describe('  SupFig4L row16 EV vs HIF2a OE', ev_bottom, oe_bottom)
print(f'  SupFig4L inferred rescue fraction={(oe_bottom.mean()-ev_bottom.mean())/(ev_top.mean()-ev_bottom.mean()):.6g}')
control = values('Supplement Figure 4', 20, 2, 3)
for label, start in [('Ruxo 2um', 5), ('Ruxo 5um', 8), ('PT2977 2um', 11)]:
    describe(f'  SupFig4N {label} {cell_range(20,start,3)} vs Ctrl {cell_range(20,2,3)}', control, values('Supplement Figure 4', 20, start, 3))

print('\n=== A6. Supplement Figure 2L-O: HIF2a-associated transcripts after SOCS3 knockout ===')
models = {'HKC': 45, 'HK-2': 50, '786-O': 55, 'A498': 60, 'XP258': 65,
          'UMRC2': 70, 'UMRC6': 75, 'Caki-1': 80}
for model, row_start in models.items():
    for gene, row in zip(['VEGFA', 'CCND1', 'NDRG1'], range(row_start, row_start + 3)):
        control = values('Supplement Figure 2', row, 3, 3)
        knockouts = np.concatenate([values('Supplement Figure 2', row, 6, 3), values('Supplement Figure 2', row, 9, 3)])
        baseline = control.mean()
        print(f'  {model} {gene}: sgCtrl={baseline:.6g}; pooled two SOCS3 sgRNAs={knockouts.mean():.6g}; '
              f'ratio={knockouts.mean()/baseline:.6g}; sg1={values("Supplement Figure 2", row, 6, 3).mean():.6g}; '
              f'sg2={values("Supplement Figure 2", row, 9, 3).mean():.6g}')

print('\n=== A7. Tumor-growth endpoints for upstream perturbations ===')
def endpoint(label, sheet, row, first, count1, second, count2):
    describe(f'  {label}, {cell_range(row,first,count1)} vs {cell_range(row,second,count2)}',
             values(sheet, row, first, count1), values(sheet, row, second, count2))

endpoint('Figure3N W10 EV vs SOCS3', 'Figure 3', 33, 2, 8, 10, 8)
endpoint('SupplementFigure3E W11 EV vs SOCS3 OE', 'Supplement Figure 3', 15, 2, 7, 9, 7)
endpoint('Figure3Q W10 SOCS3 vs EV', 'Figure 3', 46, 2, 10, 12, 10)
endpoint('Figure3S endpoint SOCS3 vs EV', 'Figure 3', 50, 2, 10, 12, 10)
endpoint('Figure4X W10 PBS vs RUXO', 'Figure 4', 47, 2, 7, 9, 7)

print('\n=== A8. Figure 5C: dose response of SOCS3-knockout signal ===')
for row, dose in [(3, '0uM'), (4, '0.2uM'), (5, '0.5uM'), (6, '1uM')]:
    control = values('Figure 5', row, 2, 3)
    knockouts = np.concatenate([values('Figure 5', row, 5, 3), values('Figure 5', row, 8, 3)])
    print(f'  {dose}: sgCtrl mean={control.mean():.6g}; SOCS3-knockout pooled mean={knockouts.mean():.6g}; ratio={knockouts.mean()/control.mean():.6g}')

print('\n=== B1. Fig 2B: paired donor/patient T-cell drug controls ===')
cohorts = {'healthy donor': (3, 3, 4, 5, 6), 'patient peripheral': (3, 9, 10, 11, 12), 'patient TIL': (3, 15, 16, 17, 18)}
for cell_type, row_offset in [('CD4', 0), ('CD8', 8)]:
    for cohort, (first, control_col, tac_col, bel_col, pt_col) in cohorts.items():
        rows = [first + row_offset + offset for offset in range(5)]
        control = np.array([workbook_b['Fig 2B '].cell(row, control_col).value for row in rows], dtype=float)
        print(f' {cell_type} {cohort}: rows {rows[0]}-{rows[-1]}, control col {control_col}')
        for label, column in [('tacrolimus', tac_col), ('belzutifan', bel_col), ('PT2399', pt_col)]:
            treatment = np.array([workbook_b['Fig 2B '].cell(row, column).value for row in rows], dtype=float)
            paired(f'  {label} vs control', control, treatment)

print('\n=== B2. Fig 4G and Fig S7B: paired drug-response and genotype groups ===')
for cohort, (control_col, bel_col, pt_col) in {'healthy donor': (1, 2, 3), 'patient peripheral': (5, 6, 7)}.items():
    worksheet = workbook_b['Fig 4G']
    control = np.array([worksheet.cell(row, control_col).value for row in range(3, 8)], dtype=float)
    for label, column in [('belzutifan', bel_col), ('PT2399', pt_col)]:
        treatment = np.array([worksheet.cell(row, column).value for row in range(3, 8)], dtype=float)
        paired(f'  Fig4G {cohort} {label}', control, treatment)
worksheet = workbook_b['Fig S7B']
for label, control_col, bel_col in [('G323E baseline', 2, 3), ('WT baseline', 5, 6)]:
    control = np.array([worksheet.cell(row, control_col).value for row in range(3, 6)], dtype=float)
    treatment = np.array([worksheet.cell(row, bel_col).value for row in range(3, 6)], dtype=float)
    difference = paired(f'  FigS7B {label} belzutifan', control, treatment)
    if label == 'G323E baseline':
        g323_delta = difference
    else:
        wt_delta = difference
print(f'  genotype x drug interaction (WT delta minus G323E delta)={(wt_delta-g323_delta).mean():.6g}; '
      f'paired p={stats.ttest_rel(wt_delta, g323_delta).pvalue:.6g}')

print('\n=== B3. Fig S2B: target-transcript response to belzutifan and PT2399 ===')
genes = [('HIF1a', 2), ('HIF2a', 5), ('NDRG1', 8), ('GLUT1', 11), ('VEGF', 14), ('Cyclin D1', 17), ('PGK1', 20)]
conditions = {'normoxia DMSO': 2, 'normoxia belzutifan': 3, 'normoxia PT2399': 4,
              'hypoxia DMSO': 5, 'hypoxia belzutifan': 6, 'hypoxia PT2399': 7}
for gene, start in genes:
    condition_values = {condition: values('Fig S2B', row, start, 3, workbook_b) for condition, row in conditions.items()}
    print(f' {gene} columns {cell_range(2,start,3)}')
    for environment in ['normoxia', 'hypoxia']:
        baseline = condition_values[f'{environment} DMSO']
        for drug in ['belzutifan', 'PT2399']:
            describe(f'  {environment} {drug} vs DMSO', baseline, condition_values[f'{environment} {drug}'])

print('\n=== B4. Fig S1B: knockout control specificity/efficacy ===')
worksheet = workbook_b['Fig S1B']
for label, rows in [('HIF1a KO', range(2, 10)), ('HIF2a KO', range(16, 21))]:
    control = np.array([np.mean([worksheet.cell(row, col).value for col in range(4, 7)]) for row in rows])
    knockout = np.array([np.mean([worksheet.cell(row, col).value for col in range(8, 11)]) for row in rows])
    paired(f'  {label} vs non-targeting donor means', control, knockout)

print('\n=== B5. Fig S2A: paired sample response to control, belzutifan and PT2399 ===')
worksheet = workbook_b['Fig S2A']
for drug, start in [('control', 2), ('belzutifan', 5), ('PT2399', 8)]:
    vector = np.array([np.nanmean([worksheet.cell(row, start + offset).value if worksheet.cell(row, start + offset).value is not None else np.nan for offset in range(3)]) for row in range(2, 8)])
    print(f'  {drug}: per-sample means={np.round(vector, 6).tolist()}; overall={np.nanmean(vector):.6g}')
for drug, start in [('belzutifan', 5), ('PT2399', 8)]:
    control = np.array([np.nanmean([worksheet.cell(row, 2 + offset).value if worksheet.cell(row, 2 + offset).value is not None else np.nan for offset in range(3)]) for row in range(2, 8)])
    treatment = np.array([np.nanmean([worksheet.cell(row, start + offset).value if worksheet.cell(row, start + offset).value is not None else np.nan for offset in range(3)]) for row in range(2, 8)])
    describe(f'  sample means {drug} vs control', control, treatment)
