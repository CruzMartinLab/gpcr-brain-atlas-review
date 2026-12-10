"""Render V4 using verified heatmap percentages and the Yang six-gene extraction.

Usage: python render_review_v4.py OUTPUT.pdf YANG_EXTRACT.npz
The heatmap uses the displayed percentages verified in the review figure.
Panel C is recomputed from the supplied Yang extraction.
"""
import sys

import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable
import numpy as np

from heatmap_plot import GENES, PATTERNS
from panels_ab_heatmaps import REGIONS
from panel_c_upset import summarize, COMBINATIONS, COLORS, OTHER_COLOR

# Values displayed in the approved V1 figure, in exactly the same order.
values = """
71.3 1.4 99.6 78.1 90.9 98.7 70.2 1.1 52.9
39.5 99.1 95.5 4.0 16.7 92.0 .4 37.4 .3
87.5 16.4 17.9 8.3 8.5 89.7 6.1 2.1 1.2
51.5 0 38.3 40.5 69.7 67.8 23.5 0 7.6
37.3 39.9 42.0 0 .5 34.0 9.1 9.1 0
57.0 .3 8.8 .3 .5 45.5 5.8 0 0
73.0 .4 40.7 45.1 83.3 67.5 31.9 0 12.3
53.7 33.0 46.8 1.3 8.9 37.7 15.6 9.7 0
81.8 .7 10.3 1.0 7.8 53.1 8.7 0 0
80.0 .7 98.1 89.0 90.7 99.1 78.6 .6 66.0
44.1 99.5 96.5 2.5 15.3 94.5 0 41.4 .3
88.9 16.1 16.1 8.1 5.8 91.3 7.1 3.8 .6
52.8 0 49.2 52.2 93.2 76.0 26.2 0 13.2
40.5 50.0 56.7 .5 2.4 39.4 17.1 11.7 0
69.9 .5 14.6 .1 .9 60.8 11.2 0 0
44.4 .2 84.4 29.6 70.0 77.6 37.5 0 7.5
13.0 80.4 58.2 .1 .2 40.9 1.4 6.3 0
69.2 8.4 6.2 1.7 1.8 74.6 1.3 .9 0
49.4 0 41.2 36.7 77.4 51.3 21.0 0 7.1
40.2 38.0 59.2 0 1.2 35.3 12.5 11.4 0
67.4 .2 12.9 .2 1.1 50.4 9.2 .1 0
"""
keys=GENES+[k for k,_ in PATTERNS]
rows=[dict(zip(keys,[(float(n),None) for n in line.split()],strict=True)) for line in values.strip().splitlines()]
labels=[label for region in REGIONS for label in (region[4],region[6])]
labels.insert(2,"Human · prefrontal cortex\nLifespan atlas (Yang, 2026)")
order = [0, 3, 5, 1, 2, 4, 6]
assert sorted(order) == list(range(len(labels)))
grouped_rows = [row for index in order for row in rows[3*index:3*index+3]]
navy = '#142B43'
colors = {**COLORS, 1: navy}
plt.rcParams.update({'pdf.fonttype':42, 'font.family':'DejaVu Sans', 'font.size':8,
                     'text.color':'#152631', 'axes.labelcolor':'#152631'})
fig = plt.figure(figsize=(190/25.4, 218/25.4), facecolor='white')
rows = grouped_rows
cell_names = ['Astrocyte', 'OPC', 'Oligodendrocyte']
palette = plt.get_cmap('GnBu')
norm = Normalize(0,100)

for letter, x, width, selected, headers in [
    ('A', .326, .421, keys[:6], keys[:6]),
    ('B', .765, .225, keys[6:], ['GPRC5B +\nGPR37L1\nGPR17\nundetected','All three\nGPCRs','Pair +\nMLC1 +\nAQP4 +\nHEPACAM']),
]:
    ax = fig.add_axes([x,.408,width,.50])
    ax.set(xlim=(0,len(selected)),ylim=(21,0))
    ax.axis('off')
    fig.text(x,.994,letter,fontsize=12,weight='bold',va='top')
    for col, (key, heading) in enumerate(zip(selected,headers,strict=True)):
        ax.text(col+.5,1.011,heading,ha='center',va='bottom',
                transform=ax.get_xaxis_transform(),color=navy if key=='GPRC5B' else '#152631',
                linespacing=1.01)
    for row, values in enumerate(rows):
        for col,key in enumerate(selected):
            val = values[key][0]
            ax.add_patch(Rectangle((col,row),1,1,facecolor=palette(norm(val)),edgecolor='white',linewidth=.45))
            ax.text(col+.5,row+.5,f'{val:.1f}',ha='center',va='center',
                    color='white' if val>=65 else '#152631')
        if letter=='A':
            ax.text(-.012,row+.5,cell_names[row%3],ha='right',va='center',transform=ax.get_yaxis_transform())
    for y in (3,6,9,12,15,18):
        ax.axhline(y,color='white',lw=2.6 if y==9 else 1.2)
    if letter=='A':
        for j,k in enumerate(order):
            label=labels[k].replace('Caudate body + putamen','Caudate + putamen').replace('Lifespan atlas (Yang, 2026)','Yang lifespan\n(2026)')
            ax.text((.014-x)/width,j*3+1.5,label,va='center',weight='bold',color='#204451',
                    transform=ax.get_yaxis_transform(),linespacing=1.04)
scale=fig.add_axes([.326,.381,.265,.011])
bar=fig.colorbar(ScalarMappable(norm=norm,cmap=palette),cax=scale,orientation='horizontal',ticks=[0,25,50,75,100])
bar.outline.set_visible(False)
bar.solids.set_rasterized(False)
bar.ax.tick_params(labelsize=8,length=2)
fig.text(.626,.386,'Cells or nuclei with detected RNA (%)',va='center')
fig.text(.014,.345,'C',fontsize=12,weight='bold')
for i,(name,_,_,rates) in enumerate(summarize(sys.argv[2])):
    x=.126+i*.293
    ax=fig.add_axes([x,.112,.268,.194])
    matrix=fig.add_axes([x,.038,.268,.064])
    bars=[rates[c] for c in COMBINATIONS]
    ax.bar(range(7),bars,width=.68,color=[colors.get(c,OTHER_COLOR) for c in COMBINATIONS],zorder=3)
    ax.set(xlim=(-.6,6.6),ylim=(0,85),yticks=range(0,81,20),xticks=[])
    ax.set_title(name,fontsize=9,weight='bold',pad=6)
    ax.set_axisbelow(True)
    ax.grid(axis='y',color='#dfe5e9',lw=.55)
    ax.tick_params(axis='y',labelleft=i==0,length=0,labelsize=8)
    if i==0:
        ax.set_ylabel('Nuclei per donor (%)',fontsize=8)
    for j,v in enumerate(bars):
        ax.text(j,v+1.7,f'{v:.1f}',ha='center',va='bottom',fontsize=8)
    matrix.set(xlim=(-.6,6.6),ylim=(2.5,-.5))
    matrix.axis('off')
    for r in (0,2):
        matrix.axhspan(r-.44,r+.44,color='#eef2f4',zorder=0)
    for j,c in enumerate(COMBINATIONS):
        active=[k for k in range(3) if c & (1<<k)]
        color=colors.get(c,'#334c5a')
        matrix.scatter([j]*3,range(3),c='#ccd6da',s=12)
        matrix.vlines(j,min(active),max(active),color=color,lw=1.2,zorder=2)
        matrix.scatter([j]*len(active),active,c=color,s=16,zorder=3)
    if i==0:
        for j,gene in enumerate(('GPRC5B','GPR17','GPR37L1')):
            matrix.text(-.025,j,gene,ha='right',va='center',transform=matrix.get_yaxis_transform())
    if i==1:
        handles=[Patch(facecolor=colors[c],label=label) for c,label in
                 [(1,'GPRC5B only'),(5,'GPRC5B + GPR37L1 only'),(7,'All three GPCRs')]]
        handles.append(Patch(facecolor=OTHER_COLOR,label='Other combinations'))
        ax.legend(handles=handles,loc='upper left',fontsize=8,frameon=False,
                  borderpad=.15,handlelength=1.15,labelspacing=.32)
    for spine in ax.spines.values():
        spine.set_visible(False)
fig.savefig(sys.argv[1],facecolor='white')
