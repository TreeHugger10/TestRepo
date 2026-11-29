"""Regenerate slide-ready figures from the compact handoff, without MODE."""
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle,Polygon
from matplotlib.backends.backend_pdf import PdfPages
ROOT=Path(__file__).resolve().parent.parent

def main():
    destination=ROOT/'slides';destination.mkdir(exist_ok=True)
    rows=json.loads((ROOT/'results'/'optical_summary.json').read_text())
    geometry=json.loads((ROOT/'geometry.json').read_text())['cases']['w1p2']
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':18})
    with PdfPages(destination/'optical_results_for_slides.pdf') as pdf:
        def canvas(title):
            fig=plt.figure(figsize=(16,9),facecolor='white')
            fig.text(.05,.93,title,fontsize=29,weight='bold',color='#123858')
            return fig
        def save(fig,name):
            fig.savefig(destination/(name+'.png'),dpi=180)
            fig.savefig(destination/(name+'.pdf'))
            pdf.savefig(fig);plt.close(fig)
        fig=canvas('Fully etched LN: SiO₂ 100 nm / HfO₂ 200 nm, 4.7 µm BOX')
        ax=fig.add_axes([.05,.16,.47,.65])
        colors={'SiHandle':'#b9b9b9','SiO2Box':'#a3d2f3','Signal':'#e5b52e','Ground':'#e5b52e'}
        for name,color in colors.items():
            p=geometry[name]
            ax.add_patch(Rectangle((p['x min']*1e6-20,p['y min']*1e6),(p['x max']-p['x min'])*1e6,(p['y max']-p['y min'])*1e6,color=color,ec='#555555',lw=1))
        vcoat=np.asarray(geometry['HfO2OuterEnvelope']['vertices'])*1e6;vcoat[:,0]-=20
        ax.add_patch(Polygon(vcoat,fc='#d6b7ed',ec='#555555',lw=1))
        vinner=np.asarray(geometry['SiO2InnerEnvelope']['vertices'])*1e6;vinner[:,0]-=20
        ax.add_patch(Polygon(vinner,fc='#8ecae6',ec='#555555',lw=1))
        v=np.asarray(geometry['LNRib']['vertices'])*1e6;v[:,0]-=20
        ax.add_patch(Polygon(v,fc='#77bf6b',ec='#27612a',lw=1.5))
        ax.text(0,-2.35,'SiO₂ BOX: 4.7 µm',ha='center',fontsize=19)
        ax.text(0,-5.1,'Si',ha='center',fontsize=17)
        ax.annotate('',xy=(5,0),xytext=(5,-4.7),arrowprops={'arrowstyle':'<->','lw':1.4})
        ax.annotate('100 nm SiO₂ + 200 nm HfO₂',xy=(1.4,.3),xytext=(.5,1.5),ha='center',arrowprops={'arrowstyle':'->'},fontsize=16)
        ax.text(-3.8,1,'Au',ha='center');ax.text(3.8,1,'Au',ha='center')
        ax.annotate('LN',xy=(0,.3),xytext=(1.2,-.7),arrowprops={'arrowstyle':'->'},fontsize=16)
        ax.set(xlim=(-5.5,5.5),ylim=(-5.5,2.7),xlabel='x from ridge centre (µm)',ylabel='y (µm)',title='1.2 µm ridge shown')
        ax.set_aspect('equal');ax.tick_params(labelsize=15)
        lines=['Fully etched LN: 600 nm','Top widths: 1.2 and 1.6 µm','Sidewalls: 75°; gap: 5 µm','Inner SiO₂: 100 nm; n = 1.444','Outer HfO₂: 200 nm; n = 2.056','SiO₂ BOX: 4.7 µm; n = 1.444','Au: 2 µm; signal width: 35 µm','Optical wavelength: 1550 nm']
        for i,line in enumerate(lines):fig.text(.57,.77-.075*i,line,fontsize=21)
        fig.text(.05,.065,'Optical axes: x across gap, y vertical, z propagation. No LN slab or Ti. SiO₂ is the inner coating.',fontsize=16)
        save(fig,'slide_01_device')

        fig=canvas('Selected TE-like optical modes at 1550 nm')
        ax=fig.add_axes([.025,.15,.95,.68])
        ax.imshow(plt.imread(ROOT/'plots'/'03_mode_fields.png'));ax.axis('off')
        fig.text(.05,.09,'Blue → red: normalized |E|². Cyan: LN. Orange: inner SiO₂ envelope. White: outer HfO₂ envelope.',fontsize=18)
        fig.text(.05,.045,'The delivered MAT files contain full complex E/H fields on the native grid, normalized to 1 W.',fontsize=16)
        save(fig,'slide_02_modes')

        fig=canvas('Group index and optical confinement: 4.7 µm BOX')
        ax=fig.add_axes([.05,.43,.90,.33]);ax.axis('off')
        table=[[f"{r['width_um']:.1f}",f"{r['neff_real']:.6f}",f"{r['group_index']:.6f}",f"{100*r['TE_fraction']:.3f}",f"{100*r['LN_power_fraction']:.2f}"] for r in rows]
        tb=ax.table(cellText=table,colLabels=['Top width\n(µm)','Re(n_eff)','Group index','TE fraction\n(%)','LN power\n(%)'],cellLoc='center',loc='center')
        tb.auto_set_font_size(False);tb.set_fontsize(20)
        for (i,j),cell in tb.get_celld().items():
            cell.set_height(.31);cell.set_edgecolor('white')
            cell.set_facecolor('#174b70' if i==0 else ('#edf4f9' if i%2 else '#dce9f2'))
            if i==0:cell.set_text_props(color='white',weight='bold')
        fig.text(.06,.34,'Bilayer improves LN confinement relative to the 300 nm HfO₂-only model.',fontsize=22,weight='bold')
        checks=json.loads((ROOT/'results'/'group_index_results.json').read_text())
        fig.text(.06,.265,'Group-index wavelength-step checks: %.2g (1.2 µm), %.2g (1.6 µm).'%(checks[0]['wavelength_step_difference'],checks[1]['wavelength_step_difference']),fontsize=19)
        fig.text(.06,.19,'Next: registered HFSS fields + terminal voltage + EO tensor → overlap and VπL.',fontsize=19)
        fig.text(.06,.08,'LN power fraction uses signed forward power and LN cell-area weights; it is not an EO overlap factor.',fontsize=15)
        fig.text(.06,.045,'Selected TE-like branches; single-mode operation, RF overlap and open-boundary loss are not certified.',fontsize=15)
        save(fig,'slide_03_results')
    print('Generated 3 slide-sized figures and combined PDF',flush=True)
if __name__=='__main__':main()
