"""Cross-section, conformal coating detail, mode fields and dispersion figures."""
from pathlib import Path
import argparse,json,csv
import numpy as np
from scipy.io import loadmat
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon,Rectangle
from matplotlib.backends.backend_pdf import PdfPages

ROOT=Path(__file__).resolve().parent.parent
def draw(ax,a,detail):
    colors={'SiHandle':'#b9b9b9','SiO2Box':'#a3d2f3','Signal':'#e5b52e','Ground':'#e5b52e'}
    for name,color in colors.items():
        p=a[name]
        ax.add_patch(Rectangle((p['x min']*1e6-20,p['y min']*1e6),(p['x max']-p['x min'])*1e6,(p['y max']-p['y min'])*1e6,facecolor=color,edgecolor='#555555',lw=.7))
    for name,color in (('HfO2OuterEnvelope','#d6b7ed'),('SiO2InnerEnvelope','#8ecae6'),('LNRib','#77bf6b')):
        v=np.array(a[name]['vertices'])*1e6;v[:,0]-=20
        ax.add_patch(Polygon(v,fc=color,ec='#555555',lw=1))
    if detail:
        ax.set(xlim=(-2,2),ylim=(-.2,1.3))
        ax.annotate('',xy=(-.2,.7),xytext=(-.2,.6),arrowprops=dict(arrowstyle='<->',lw=1,mutation_scale=6,shrinkA=0,shrinkB=0))
        ax.annotate('',xy=(-.2,.9),xytext=(-.2,.7),arrowprops=dict(arrowstyle='<->',lw=1,mutation_scale=6,shrinkA=0,shrinkB=0))
        ax.text(.05,.65,'100 nm SiO₂',fontsize=10,va='center')
        ax.text(.05,.8,'200 nm HfO₂',fontsize=10,va='center')
        ax.text(-1.95,.2,'HfO₂',fontsize=11,va='center')
        ax.text(0,.25,'LN',fontsize=12,ha='center')
        ax.text(0,-.13,'SiO₂ BOX (4.7 µm)',fontsize=11,ha='center')
    else:
        ax.set(xlim=(-7,7),ylim=(-5.5,2.8))
        ax.text(0,-2.35,'SiO₂ BOX: 4.7 µm',ha='center')
        ax.text(0,-5.1,'Silicon',ha='center')
        ax.annotate('',xy=(6,0),xytext=(6,-4.7),arrowprops=dict(arrowstyle='<->',lw=1,mutation_scale=6,shrinkA=0,shrinkB=0))
        ax.text(-4.5,1,'Au',ha='center');ax.text(4.5,1,'Au',ha='center')
        ax.annotate('100 nm SiO₂ + 200 nm HfO₂',xy=(1.6,.3),xytext=(.8,1.8),ha='center',arrowprops=dict(arrowstyle='->'))
    ax.set(xlabel='x from ridge centre (µm)',ylabel='y (µm)');ax.set_aspect('equal')

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--geometry-only',action='store_true');args=parser.parse_args()
    cases=[]
    for p in sorted((ROOT/'results').glob('*_geometry.json')):
        a=json.loads(p.read_text())['after'];tag=p.name.split('_')[0]
        width=(a['LNRib']['vertices'][2][0]-a['LNRib']['vertices'][3][0])*1e6
        cases.append((tag,width,a))
    assert cases,'No audited geometry available yet'
    plots=ROOT/'plots';plots.mkdir(exist_ok=True)
    figures=[]
    with PdfPages(plots/'bilayer100Si200Hf_report.pdf') as pdf:
        def save(fig,name,title):
            fig.savefig(plots/(name+'.png'),dpi=210,bbox_inches='tight')
            fig.savefig(plots/(name+'.pdf'),bbox_inches='tight');pdf.savefig(fig,bbox_inches='tight');plt.close(fig)
            figures.append((name,title))
        for detail,name,title in ((False,'01_cross_sections','Fully etched LN, 100 nm SiO₂ + 200 nm HfO₂, 4.7 µm BOX'),(True,'02_coating_detail','Conformal bilayer: SiO₂ inner 100 nm / HfO₂ outer 200 nm')):
            fig,axes=plt.subplots(1,len(cases),figsize=(6*len(cases),4.7 if not detail else 3.7),squeeze=False,constrained_layout=True)
            for ax,(tag,width,a) in zip(axes[0],cases):
                draw(ax,a,detail);ax.set_title('%.1f µm ridge top width'%width)
            fig.suptitle(title);save(fig,name,title)
        if args.geometry_only:
            print('Cross sections generated for '+', '.join(c[0] for c in cases),flush=True);return
        rows=json.loads((ROOT/'results'/'group_index_results.json').read_text())
        assert len(rows)==len(cases)==2
        fig,axes=plt.subplots(1,2,figsize=(12,4),constrained_layout=True)
        for ax,(tag,width,a) in zip(axes,cases):
            d=loadmat(ROOT/'optical_fields'/(tag+'_PRIMARY_Si100_Hf200_BOX4p7_1550nm.mat'),squeeze_me=True)
            e2=sum(abs(d[k])**2 for k in ('eo_ex_1W','eo_ey_1W','eo_ez_1W'));e2/=e2.max()
            im=ax.contourf(d['eo_x_m']*1e6-20,d['eo_y_m']*1e6,e2.T,levels=np.linspace(0,1,51),cmap='jet',vmin=0,vmax=1)
            for c in getattr(im,'collections',[im]):c.set_rasterized(True)
            for name,color in (('HfO2OuterEnvelope','white'),('SiO2InnerEnvelope','#f4a261'),('LNRib','cyan')):
                v=np.array(a[name]['vertices'])*1e6;v[:,0]-=20
                ax.add_patch(Polygon(v,fill=False,ec=color,lw=.9))
            ax.set(xlim=(-2.8,2.8),ylim=(-.5,1.5),xlabel='x from ridge centre (µm)',ylabel='y (µm)',title='%.1f µm ridge: 100 nm SiO₂ + 200 nm HfO₂'%width)
            ax.set_aspect('equal');fig.colorbar(im,ax=ax,ticks=np.linspace(0,1,6),label='|E|² / max(|E|²)')
        save(fig,'03_mode_fields','1550 nm tracked primary TE-like modes')
        for group,name in ((False,'04_effective_index'),(True,'05_group_index')):
            fig,axes=plt.subplots(1,2,figsize=(11,4),constrained_layout=True)
            for ax,r in zip(axes,rows):
                nm=np.arange(1548,1553)
                ns=np.array([json.loads((ROOT/'results'/(r['tag']+'_lambda%d_nm.json'%v)).read_text())['neff_real'] for v in nm])
                if group:
                    ax.plot(nm[1:-1],ns[1:-1]-nm[1:-1]*(ns[2:]-ns[:-2])/2,'o-',label='100 nm SiO₂ + 200 nm HfO₂')
                    ax.scatter([1550],[r['group_index_2nm_step']],marker='x',s=75,label='±2 nm check')
                    ax.axhline(r['HfO2_only_group_index'],ls='--',c='gray',label='300 nm HfO₂-only / 4.7 µm BOX')
                    ax.set_xticks(nm[1:-1]);ax.set_ylabel('Group index');ax.legend(fontsize=8)
                else:ax.plot(nm,ns,'o-');ax.set_xticks(nm);ax.set_ylabel('Re(n_eff)')
                ax.set(xlabel='Wavelength (nm)',title='%.1f µm ridge'%r['width_um']);ax.grid(alpha=.25);ax.ticklabel_format(axis='y',useOffset=False)
            save(fig,name,'Group index and coating comparison' if group else 'Tracked effective-index sweep')
        fig,ax=plt.subplots(figsize=(11,4),constrained_layout=True);ax.axis('off')
        table=[[f"{r['width_um']:.1f}",f"{r['neff_real']:.8f}",f"{r['group_index']:.8f}",f"{r['HfO2_only_group_index']:.8f}",f"{r['wavelength_step_difference']:.2g}"] for r in rows]
        ax.table(cellText=table,colLabels=['Ridge (µm)','Re(n_eff)','n_g: conformal','n_g: HfO₂-only','Step difference'],cellLoc='center',loc='center').scale(1,2)
        ax.set_title('1550 nm: fully etched LN, 4.7 µm BOX, 100 nm SiO₂ + 200 nm HfO₂')
        fig.text(.05,.08,'Same 600 nm LN, 75° walls, 5 µm gap and 2 µm Au. E/H solver, 7.5 nm core mesh, Metal boundaries.\nWavelength-step checks passed; RF overlap, VπL and open-boundary loss are not certified.',fontsize=9)
        save(fig,'06_results','Numerical results and scope')
    page='<!doctype html><html><meta charset="utf-8"><title>100 nm SiO₂ + 200 nm HfO₂</title><style>body{font:17px system-ui;max-width:1150px;margin:35px auto;padding:0 20px}img{width:100%}section{margin:35px 0}</style><h1>Fully etched LN / 100 nm SiO₂ + 200 nm HfO₂</h1><p><a href="bilayer100Si200Hf_report.pdf">Complete plot report</a></p>'
    for name,title in figures:page+='<section><h2>'+title+'</h2><a href="'+name+'.pdf">PDF</a><img src="'+name+'.png"></section>'
    (plots/'index.html').write_text(page+'</html>')
    print('Complete bilayer plot report: '+str(plots/'bilayer100Si200Hf_report.pdf'),flush=True)
if __name__=='__main__':main()
