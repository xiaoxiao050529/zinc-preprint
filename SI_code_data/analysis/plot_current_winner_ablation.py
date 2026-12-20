"""Render the current winners' paired development-fold ablation."""
import json
from pathlib import Path
from statistics import fmean

import matplotlib
matplotlib.use('Agg')
from matplotlib import font_manager, pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import FixedLocator, FuncFormatter


WORK = Path(__file__).resolve().parent
OUTPUT = WORK/'ablation_figures'
STEM = 'Train52_Train103_Leave_One_Feature_Out'
LABELS = {
    'Pocket_RayBestBottleneckProxy_A': 'Pocket ray bottleneck proxy (Å)',
    'nearest_negative_A': 'Nearest negative group distance (Å)',
    'SolvEnergy_ChargeBurialPenaltyProxy_8A': 'Charge burial penalty proxy (8 Å)',
    'Pocket_LocalFreeVolume8A_Probe1p4_A3': 'Local free volume (8 Å, 1.4 Å probe)',
    'AcidBase_BuriedIonizableFraction_15A': 'Buried ionizable fraction (15 Å)',
    'Electrostatic_ReferenceChargeSum_8A': 'Reference charge sum (8 Å)',
    'AcidBase_HIS_Count_8A': 'His residue count (8 Å)',
    'dmkr50_residue_similarity': 'DMKR-50 residue similarity',
    'Density_AtomsPerA3_8A': 'Heavy-atom number density (8 Å)',
    'AcidBase_GLU_Count_15A': 'Glu residue count (15 Å)',
    'caver_channel_count': 'CAVER channel count',
    'SolvEnergy_HydrophobicBurialProxy_8A': 'Hydrophobic burial proxy (8 Å)',
    'Hydrophobicity_KD_Std_15A': 'SD of Kyte-Doolittle hydropathy (15 Å)',
    'SolvEnergy_HydrophobicBurialProxy_15A': 'Hydrophobic burial proxy (15 Å)',
    'Hydrophobicity_Eisenberg_Mean_15A': 'Mean Eisenberg hydrophobicity (15 Å)',
    'Density_InterResidueContactsPerAtom_5A': 'Inter-residue contacts per atom (5 Å)',
    'Pocket_AlphaSpheres': 'Pocket alpha-sphere count',
    'Density_AtomsPerA3_10A': 'Heavy-atom number density (10 Å)',
}

INK, MUTED, GRID, SPINE = '#223441','#4B6476','#DFE7ED','#B8CCD8'
DOT, LOWER, HIGHER = '#718998','#B5443E','#207E61'
WIDTH_MM = 180
LEFT, RIGHT, NUMERALS = 67.5, 158.5, 175.5
ROW_MM = 6
SIGN_JITTER = (-.22,.22,-.31,.31,-.39,.39,-.26,.26,-.35,.35)


def configure_plot():
    for name in ('arial.ttf','arialbd.ttf'):
        font_manager.fontManager.addfont(Path('C:/Windows/Fonts')/name)
    plt.rcParams.update({
        'font.family':'Arial','font.size':8.5,'text.color':INK,
        'axes.edgecolor':SPINE,'axes.linewidth':.65,'axes.labelcolor':INK,
        'axes.spines.left':False,'axes.spines.right':False,'axes.spines.top':False,
        'axes.axisbelow':True,'axes.unicode_minus':False,'xtick.color':MUTED,
        'ytick.color':INK,'pdf.fonttype':42,'ps.fonttype':42,
    })


def draw_panel(fig, model, height, bottom, letter, limit, tick_step):
    rows = sorted(model['variants'],key=lambda row:(row['delta_ap'],row['dropped']))
    n = len(rows)
    span = ROW_MM*n
    top = bottom+span
    header_pos = (top+5.8)/height
    title = 'L2 logistic regression' if model['cohort']==52 else 'random forest'
    header = [
        fig.text(LEFT/WIDTH_MM,header_pos,f"Training set {model['cohort']}",fontsize=10.4,weight='bold',va='center'),
        fig.text(98.5/WIDTH_MM,header_pos,f"{n}-feature {title}, AP = {model['baseline_ap']:.4f}",
                 fontsize=8.1,color=MUTED,va='center'),
        fig.text(NUMERALS/WIDTH_MM,header_pos,'Mean ΔAP',fontsize=8.4,weight='bold',ha='right',va='center'),
    ]
    fig.text((LEFT-5.4)/WIDTH_MM,header_pos,letter,fontsize=11.2,weight='bold',ha='center',va='center')
    ax = fig.add_axes((LEFT/WIDTH_MM,bottom/height,(RIGHT-LEFT)/WIDTH_MM,span/height))
    ax.set_xlim(-limit,limit)
    ax.set_ylim(n,0)
    ax.set_yticks([i+.5 for i in range(n)],[LABELS[row['dropped']] for row in rows])
    ax.xaxis.set_major_locator(FixedLocator([k*tick_step for k in range(-4,5)]))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x,_:f'{x:+.3f}' if abs(x)>1e-10 else '0'))
    ax.grid(axis='x',color=GRID,linewidth=.6)
    ax.axvline(0,color=MUTED,linewidth=.8,zorder=2)
    ax.tick_params(axis='x',length=2,width=.6,pad=4,labelsize=8.0)
    ax.tick_params(axis='y',length=0,pad=4.8,labelsize=8.2)
    if letter=='B':
        ax.set_xlabel('Change in development AP after removal (ΔAP)',labelpad=6,fontsize=9)

    for i,row in enumerate(rows):
        y = i+.5
        dots = [r['delta_ap'] for r in row['repeats']]
        mean = row['delta_ap']
        assert len(dots)==10 and abs(fmean(dots)-mean)<1e-13
        color = LOWER if mean<0 else HIGHER if mean>0 else INK
        ax.barh(y,mean,height=.275,color=color,linewidth=0,zorder=3)
        ax.scatter(dots,[y+j for j in SIGN_JITTER],s=9.3,color=DOT,alpha=.81,
                   edgecolors='white',linewidths=.22,zorder=4)
        fig.text(NUMERALS/WIDTH_MM,(top-ROW_MM*y)/height,f'{mean:+.4f}',
                 fontsize=8.3,color=color,ha='right',va='center')
    return ax,header


def verify_artist_bounds(fig, panels):
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    safe_text = list(fig.texts)
    for ax,header in panels:
        safe_text.extend(ax.get_yticklabels())
        safe_text.extend(ax.get_xticklabels())
        safe_text.append(ax.xaxis.label)
        extents = [item.get_window_extent(renderer) for item in header]
        assert all(a.x1+3<b.x0 for a,b in zip(extents,extents[1:])), [t.get_text() for t in header]
        ticks=[item.get_window_extent(renderer) for item in ax.get_xticklabels()]
        assert all(a.x1+2<b.x0 for a,b in zip(ticks,ticks[1:]))
    for text in safe_text:
        if text.get_text():
            bounds=text.get_window_extent(renderer)
            assert bounds.x0>=0 and bounds.y0>=0 and bounds.x1<=fig.bbox.width and bounds.y1<=fig.bbox.height, text.get_text()


def main():
    configure_plot()
    source = json.loads((WORK/'current_winner_ablation.json').read_text('utf-8'))
    models = {model['cohort']:model for model in source['models']}
    assert set(models)=={52,103} and [len(models[n]['variants']) for n in (52,103)]==[5,13]
    assert {row['dropped'] for m in models.values() for row in m['variants']}==LABELS.keys()
    span = max(abs(r['delta_ap']) for m in models.values() for row in m['variants'] for r in row['repeats'])
    target_limit = 1.08*span
    step = next(x for x in (.005,.010,.015,.020,.025,.030,.040,.050,.075,.100,.150,.200,.300) if target_limit<=4.2*x)
    limit = max(4.17*step,target_limit)
    bottom_b = 25.0
    bottom_a = bottom_b+ROW_MM*len(models[103]['variants'])+20.5
    height = bottom_a+ROW_MM*len(models[52]['variants'])+27.5
    fig = plt.figure(figsize=(WIDTH_MM/25.4,height/25.4),facecolor='white',dpi=144)
    fig.text(6/WIDTH_MM,(height-5.0)/height,'Leave-one-feature-out ablation',
             fontsize=16.5,weight='bold',va='top')
    fig.text(6/WIDTH_MM,(height-12.5)/height,'Paired development AP changes relative to each fixed-feature baseline',
             fontsize=8.8,color=MUTED,va='top')
    panels = [draw_panel(fig,models[n],height,bottom,letter,limit,step)
              for n,bottom,letter in ((52,bottom_a,'A'),(103,bottom_b,'B'))]
    fig.add_artist(Line2D([6/WIDTH_MM,NUMERALS/WIDTH_MM],[12.9/height]*2,
                         transform=fig.transFigure,color=GRID,linewidth=.65))
    legend = [Patch(facecolor=INK,linewidth=0,label='Mean paired change'),
              Line2D([],[],linestyle='None',marker='o',ms=3.6,mfc=DOT,mec='none',label='One five-fold repeat')]
    fig.legend(handles=legend,loc='center left',bbox_to_anchor=(6/WIDTH_MM,8.8/height),
               ncols=2,frameon=False,borderaxespad=0,columnspacing=1.4,handletextpad=.45,fontsize=8.2)
    fig.text(6/WIDTH_MM,3.7/height,'Negative ΔAP indicates lower AP after removing the feature.',
             fontsize=8.1,color=MUTED,va='center')
    verify_artist_bounds(fig,panels)
    OUTPUT.mkdir(exist_ok=True)
    fig.savefig(OUTPUT/(STEM+'.pdf'),facecolor='white',metadata={'Title':'Leave-one-feature-out ablation'})
    fig.savefig(OUTPUT/(STEM+'.png'),dpi=600,facecolor='white')
    print(f'FIGURE_EXPORTED {WIDTH_MM} × {height} mm, 600 dpi, 18 mean bars, 180 repeat points',flush=True)


if __name__=='__main__':
    main()
