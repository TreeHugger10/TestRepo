"""Adnan slide-4 style optical comparison using ONLY two completed LN widths.

No new eigenmode solve, fit, or extrapolation. Metal-absorption curves are not
presented because their mesh/open-boundary convergence remains unverified.
"""
from pathlib import Path
import csv,json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon,Rectangle

ROOT=Path(__file__).resolve().parent.parent

def main():
    rows=list(csv.DictReader((ROOT/'results'/'optical_summary.csv').open()))
    rows.sort(key=lambda r:float(r['width_um']))
    assert len(rows)==2
    x=np.array([float(r['width_um']) for r in rows])
    metrics=[('neff_real',1.,'(a) Effective index','Re(n_eff)',6),
             ('group_index',1.,'(b) Optical group index','Group index n_g',6),
             ('effective_area_E2_um2',1.,'(c) Effective mode area','|E|² effective area (µm²)',3),
             ('TE_fraction',100.,'(d) TE polarization','TE polarization fraction (%)',3),
             ('LN_power_fraction_cellweighted',100.,'(e) Optical power in LN','Signed optical power in LN (%)',2)]
    fig,axes=plt.subplots(2,3,figsize=(16,9),constrained_layout=True)
    fig.suptitle('Optical mode properties versus ridge width\nFully etched LN · 300 nm conformal HfO₂ · 4.7 µm BOX · 1550 nm',fontsize=21)
    for ax,(key,scale,title,ylabel,digits) in zip(axes.flat,metrics):
        values=np.array([float(r[key])*scale for r in rows])
        ax.scatter(x,values,s=70,color='#0077b6',zorder=3)
        spread=max(np.ptp(values),.002)
        ax.set_ylim(values.min()-.45*spread,values.max()+.6*spread)
        if key=='TE_fraction':ax.set_ylim(99.70,100.0)
        if key=='LN_power_fraction_cellweighted':ax.set_ylim(70,80)
        for xx,v in zip(x,values):
            ax.annotate(format(v,'.%df'%digits),(xx,v),xytext=(0,10),textcoords='offset points',ha='center',fontsize=11,color='#00517d')
        ax.set(xlim=(1.05,1.75),xticks=x,xlabel='Ridge top width (µm)',ylabel=ylabel,title=title)
        ax.grid(alpha=.22);ax.ticklabel_format(axis='y',useOffset=False)
    ax=axes[1,2]
    a=json.loads((ROOT/'results'/'w1p2_geometry.json').read_text())['after']
    ax.add_patch(Rectangle((-2,-.3),4,.3,fc='#a3d2f3',ec='#555555',lw=.8))
    for name,color in (('HfO2Conformal','#d6b7ed'),('LNRib','#77bf6b')):
        v=np.asarray(a[name]['vertices'])*1e6;v[:,0]-=20
        ax.add_patch(Polygon(v,fc=color,ec='#555555',lw=1.))
    ax.text(0,.27,'LN',ha='center',fontsize=12)
    ax.text(0,-.17,'SiO₂ BOX: 4.7 µm',ha='center',fontsize=11)
    ax.annotate('',xy=(0,.9),xytext=(0,.6),arrowprops={'arrowstyle':'<->'})
    ax.text(.12,.75,'300 nm',va='center',fontsize=10)
    ax.set(xlim=(-2,2),ylim=(-.3,1.3),xlabel='x from ridge centre (µm)',ylabel='y (µm)',title='(f) Coating profile: 1.2 µm example')
    ax.set_aspect('equal')
    # Keep the scope statement outside the axes while preserving a readable slide size.
    fig.get_layout_engine().set(rect=(0,.045,1,.955))
    fig.text(.02,.015,'Two simulated widths only; no width-sweep fit. Au = 2 µm, electrode gap = 5 µm. Metal-loss convergence and RF/EO calculations remain pending.',fontsize=11)
    for extension in ('png','pdf'):fig.savefig(ROOT/'plots'/('adnan_style_optical_comparison.'+extension),dpi=200)
    plt.close(fig)
    keys=['width_um']+[m[0] for m in metrics]
    with (ROOT/'plots'/'adnan_style_optical_data.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=keys);writer.writeheader();writer.writerows([{k:r[k] for k in keys} for r in rows])
    print('Generated Adnan-style optical comparison using the two completed LN cases.')

if __name__=='__main__':main()
