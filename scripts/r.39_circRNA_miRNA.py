import sys
from pathlib import Path
base = Path(__file__).resolve().parent / '39_circRNA_miRNA'
out = Path(sys.argv[1]) if len(sys.argv)>1 else base
out.mkdir(parents=True, exist_ok=True)
from pathlib import Path
import json
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D


nodes = pd.read_csv(base / 'tables/Fig27c_display_nodes.csv')
edges = pd.read_csv(base / 'tables/Fig27c_display_edges.csv')
plt.rcParams.update({'font.family': 'DejaVu Sans', 'pdf.fonttype': 42})
colors = {'mRNA': '#CE8550', 'miRNA': '#7294C1', 'circRNA': '#D8BD65'}
audit = {}
for gene, expected in [('COLEC12', (55, 5, 58)), ('GPX3', (39, 8, 84))]:
    ns = nodes[nodes.panel == gene]
    es = edges[edges.geneName == gene]
    circ = sorted(ns.loc[ns.type == 'circRNA', 'label'].tolist())
    mir = sorted(ns.loc[ns.type == 'miRNA', 'label'].tolist())
    assert (len(circ), len(mir), len(es)) == expected
    assert len(ns) == len(circ) + len(mir) + 1 and ns.id.is_unique
    assert set(es.circRNA) == set(circ) and set(es.miRNA) == set(mir)
    assert not es.duplicated(['miRNA', 'circRNA']).any()
    fig, ax = plt.subplots(figsize=(14.5 / 2.54, 10.0))
    ax.set_position([0, 0, 1, 1]); ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis('off')
    pos = {}
    halves = (circ[:(len(circ)+1)//2], circ[(len(circ)+1)//2:])
    for side, labels in enumerate(halves):
        for i, label in enumerate(labels):
            pos[label] = ((0.315 if side == 0 else 0.685), 0.875 - i * 0.029)
    for i, label in enumerate(mir):
        pos[label] = (0.5, 0.83 - i * (0.68 / max(1, len(mir)-1)))
    pos[gene] = (0.5, 0.94)
    for _, row in es.iterrows():
        x1,y1 = pos[row.miRNA]; x2,y2 = pos[row.circRNA]
        ax.plot([x1,x2],[y1,y2], color='#777777', alpha=0.38, linewidth=0.45, zorder=1)
    for label in mir:
        x,y = pos[label]
        ax.plot([pos[gene][0],x],[pos[gene][1],y],color='#777777',alpha=0.38,linewidth=0.45,zorder=1)
    texts = []
    for side, labels in enumerate(halves):
        for label in labels:
            x,y = pos[label]
            ax.scatter([x],[y],s=15,c=colors['circRNA'],edgecolors='white',linewidths=.35,zorder=3)
            texts.append(ax.text(x + (-.018 if side == 0 else .018),y,label,ha='right' if side == 0 else 'left',va='center',fontsize=7.0,zorder=4,bbox=dict(facecolor='white',edgecolor='none',pad=.3)))
    for label in mir:
        x,y=pos[label]
        texts.append(ax.text(x,y,label,ha='center',va='center',fontsize=7.0,zorder=4,bbox=dict(boxstyle='round,pad=.28',facecolor='white',edgecolor=colors['miRNA'],linewidth=.8)))
    ax.text(*pos[gene],gene,ha='center',va='center',fontsize=8,fontweight='bold',zorder=4,bbox=dict(boxstyle='round,pad=.3',facecolor='white',edgecolor=colors['mRNA'],linewidth=1))
    legend = [Line2D([0],[0],marker='o',linestyle='',markerfacecolor=colors[t],markeredgecolor='none',markersize=5,label=t) for t in ('mRNA','miRNA','circRNA')]
    ax.legend(handles=legend,loc='lower center',bbox_to_anchor=(.5,.012),ncol=3,frameon=False,fontsize=7,handletextpad=.3,columnspacing=1.0)
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    boxes = [t.get_window_extent(renderer).expanded(1.0,1.0) for t in texts]
    overlaps = [(i,j) for i in range(len(boxes)) for j in range(i+1,len(boxes)) if boxes[i].overlaps(boxes[j])]
    assert not overlaps, overlaps
    assert all(b.x0 >= 0 and b.x1 <= fig.bbox.width and b.y0 >= 0 and b.y1 <= fig.bbox.height for b in boxes)
    target=out/f'Fig27c_{gene}_circRNA_miRNA'
    fig.savefig(str(target)+'.png',dpi=300,facecolor='white')
    fig.savefig(str(target)+'.pdf',facecolor='white')
    plt.close(fig)
    audit[gene]={'nodes':len(ns),'mRNA':1,'miRNA':len(mir),'circRNA':len(circ),'edges':len(es)+len(mir),'circRNA_miRNA_edges':len(es),'miRNA_mRNA_edges':len(mir),'font_pt_at_14_5_cm':7.0,'label_bbox_overlaps':len(overlaps),'label_outside_canvas':0}
(out/'Fig27c_layout_check.json').write_text(json.dumps(audit,indent=2)+'\n')
print(json.dumps(audit,indent=2))
