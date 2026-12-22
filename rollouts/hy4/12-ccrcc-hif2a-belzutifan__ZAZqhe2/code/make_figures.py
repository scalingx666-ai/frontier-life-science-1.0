import openpyxl
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

workbook_a = openpyxl.load_workbook('JCI201639.sdval.xlsx', data_only=False)
workbook_b = openpyxl.load_workbook('JCI204613.sdval.xlsx', data_only=False)


def values(sheet, row, start, count, workbook=workbook_a):
    worksheet = workbook[sheet]
    return np.array([worksheet.cell(row, start + offset).value for offset in range(count)], dtype=float)


fig, axes = plt.subplots(1, 3, figsize=(14, 4))
for axis, (panel, row) in zip(axes[:2], [('Figure 3H', 11), ('Figure 3I', 15)]):
    groups = ['EV', 'SOCS3', 'SOCS3+GFP', 'SOCS3+HIF2a']
    means = [values('Figure 3', row, 2 + 3 * index, 3).mean() for index in range(4)]
    deviations = [values('Figure 3', row, 2 + 3 * index, 3).std(ddof=1) for index in range(4)]
    axis.bar(groups, means, yerr=deviations, capsize=4, color=['#bbbbbb', '#d88a8a', '#e8b5b5', '#4f81bd'])
    axis.set_title(panel)
    axis.set_ylim(0, 1.35)
    axis.tick_params(axis='x', rotation=30)
    axis.set_ylabel('relative growth readout')
gfp = values('FIgure 6', 11, 2, 15)
hif = values('FIgure 6', 12, 2, 15)
guides = ['sgCtrl', 'sg3', 'sg5', 'sg8', 'sg9']
positions = np.arange(len(guides))
axes[2].bar(positions - 0.18, [gfp[3 * index:3 * index + 3].mean() for index in range(5)], 0.36,
            yerr=[gfp[3 * index:3 * index + 3].std(ddof=1) for index in range(5)], capsize=3, label='SOCS3+GFP')
axes[2].bar(positions + 0.18, [hif[3 * index:3 * index + 3].mean() for index in range(5)], 0.36,
            yerr=[hif[3 * index:3 * index + 3].std(ddof=1) for index in range(5)], capsize=3, label='SOCS3+HIF2a')
axes[2].set_xticks(positions, guides)
axes[2].set_title('Figure 6I guide/rescue')
axes[2].set_ylim(0, 1.35)
axes[2].legend(fontsize=8)
fig.tight_layout()
fig.savefig('figures/growth_rescue.png', dpi=160)

contact_residues = [244, 246, 248, 252, 254, 277, 280, 281, 289, 292, 293, 296, 302, 304, 307, 309, 319, 321, 323, 337, 339, 341]
contact_distances = [3.3469, 3.8614, 3.0780, 3.0991, 3.6925, 3.2896, 3.3464, 3.1911, 3.8939, 3.6161, 2.9309, 3.7537, 3.4971, 3.5261, 3.3157, 3.2642, 3.8529, 3.4131, 3.5050, 3.4587, 3.4195, 3.1957]
similarities = {'86D (PT2399)': 0.5224, 'FOJ': 0.4286, 'ULS': 0.3803, 'FO7': 0.3056, 'ULG': 0.2941, 'UKJ': 0.2603, 'ULD': 0.2436, 'UXU': 0.2329, 'UY3': 0.2267, 'UYF': 0.1667}
fig, axes = plt.subplots(1, 2, figsize=(13, 4))
axes[0].bar(range(len(contact_residues)), contact_distances, color='#4f81bd')
axes[0].axhline(4.0, color='#d88a8a', linestyle='--', label='4 A cutoff')
axes[0].set_xticks(range(len(contact_residues)), contact_residues, rotation=90, fontsize=7)
axes[0].set_ylabel('minimum heavy-atom distance (A)')
axes[0].set_title('7W80 belzutifan first shell')
axes[0].legend()
axes[1].barh(list(similarities.keys())[::-1], list(similarities.values())[::-1], color='#6ba368')
axes[1].set_xlim(0, 0.6)
axes[1].set_xlabel('ECFP4 Tanimoto similarity to 72Q')
axes[1].set_title('Human-structure ligand analogs')
fig.tight_layout()
fig.savefig('figures/structural_convergence.png', dpi=160)
print('wrote figures/growth_rescue.png and figures/structural_convergence.png')
