import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent
matplotlib.rcParams.update({'svg.hashsalt':'dnalab-031','font.size':10,'axes.spines.top':False,'axes.spines.right':False})
s=json.loads((ROOT/'results'/'summary.json').read_text())
fig,ax=plt.subplots(1,2,figsize=(11.5,5),layout='constrained')
styles={'summed':('#0072B2','o','-'),'equal_barcode':('#D55E00','s','-'),'strict_summed':('#0072B2','o','--'),'strict_equal_barcode':('#D55E00','s','--')}
for a,metric,title in [(ax[0],'js','Jensen–Shannon distance'),(ax[1],'hellinger','Hellinger distance')]:
    for method,(color,marker,ls) in styles.items():
        rows=[r for r in s['distances'] if r['method']==method]
        a.plot([r['day'] for r in rows],[r[metric] for r in rows],color=color,marker=marker,ls=ls,label=method.replace('_',' '))
    a.axvline(12,color='0.5',ls=':',lw=1,label='day 12: v2 chemistry')
    a.axvline(28,color='0.5',ls='-.',lw=1,label='day 28: later accession')
    a.set(xlabel='Days after amputation (0 = unamputated)',ylabel='Distance from unamputated library',title=title,xticks=[0,11,12,14,17,28],ylim=(0,None))
    a.grid(alpha=.2)
ax[1].legend(fontsize=8)
fig.suptitle('Mouse digit-tip regrowth | one archived library per time\nWhole-library profiles, not individual trajectories or anatomical equivalence',fontsize=13)
fig.savefig(ROOT/'figures'/'reference-distance.svg',metadata={'Date':None})
