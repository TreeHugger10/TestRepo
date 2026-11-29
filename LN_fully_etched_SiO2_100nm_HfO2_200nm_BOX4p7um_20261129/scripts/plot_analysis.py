from pathlib import Path
import json,csv
import numpy as np
from scipy.io import loadmat
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Polygon
ROOT=Path(__file__).resolve().parent.parent
BASE=ROOT.parent/'LN_fully_etched_HfO2_conformal300nm_BOX4p7um_20261129'

def main():
    rows=json.loads((ROOT/'results'/'optical_summary.json').read_text())
    old={r['tag']:r for r in json.loads((ROOT/'results'/'HfO2_only_reference_summary.json').read_text())}
    x=np.array([r['width_um'] for r in rows]);plots=ROOT/'plots'
    with PdfPages(plots/'comparison_and_power_report.pdf') as pdf:
        def save(fig,name):
            fig.savefig(plots/(name+'.png'),dpi=200,bbox_inches='tight');fig.savefig(plots/(name+'.pdf'),bbox_inches='tight');pdf.savefig(fig,bbox_inches='tight');plt.close(fig)
        fig,axes=plt.subplots(2,3,figsize=(15,8.5),constrained_layout=True)
        fig.suptitle('Fixed 300 nm total coating: HfO₂-only versus 100 nm SiO₂ + 200 nm HfO₂\nFully etched LN · 4.7 µm BOX · 1550 nm',fontsize=17)
        for ax,(key,oldkey,scale,title,label) in zip(axes.flat,[('neff_real','neff_real',1,'Effective index','Re(n_eff)'),('group_index','group_index',1,'Group index','n_g'),('effective_area_E2_um2','effective_area_E2_um2',1,'Effective mode area','|E|² area (µm²)'),('TE_fraction','TE_fraction',100,'TE polarization','TE fraction (%)'),('LN_power_fraction','LN_power_fraction_cellweighted',100,'Optical power in LN','LN signed power (%)')]):
            ax.plot(x,[old[r['tag']][oldkey]*scale for r in rows],'o--',label='HfO₂-only, 300 nm',color='#0077b6')
            ax.plot(x,[r[key]*scale for r in rows],'s-',label='SiO₂ 100 + HfO₂ 200 nm',color='#d95f02')
            ax.set(xticks=x,xlabel='Ridge top width (µm)',ylabel=label,title=title);ax.ticklabel_format(axis='y',useOffset=False);ax.grid(alpha=.2)
            ax.legend(fontsize=8)
        ax=axes[1,2];bottom=np.zeros(2)
        for key,label,color in [('LN_power_fraction','LN','#77bf6b'),('SiO2_upper_power_fraction','Upper SiO₂','#8ecae6'),('HfO2_upper_power_fraction','Upper HfO₂','#c6a4dd'),('BOX_power_fraction','BOX','#397db8'),('air_power_fraction','Air','#dddddd')]:
            vals=np.array([100*r[key] for r in rows]);ax.bar(['1.2','1.6'],vals,bottom=bottom,color=color,label=label);bottom+=vals
        ax.set(xlabel='Ridge top width (µm)',ylabel='Signed optical power (%)',ylim=(0,100),title='Bilayer: optical power by region');ax.legend(fontsize=8,loc='lower right')
        save(fig,'07_optical_comparison_and_confinement')

        fig,axes=plt.subplots(1,2,figsize=(12,4),constrained_layout=True)
        for ax,r in zip(axes,rows):
            d=loadmat(ROOT/r['optical_mat'],squeeze_me=True)
            sz=.5*np.real(d['eo_ex_1W']*d['eo_hy_1W'].conj()-d['eo_ey_1W']*d['eo_hx_1W'].conj());scale=np.max(abs(sz))
            im=ax.pcolormesh(d['eo_x_local_m']*1e6,d['eo_y_m']*1e6,(sz/scale).T,cmap='RdBu_r',vmin=-1,vmax=1,shading='auto',rasterized=True)
            for key,color in (('eo_hfo2_outer_envelope_vertices_m','black'),('eo_sio2_inner_envelope_vertices_m','#e76f51'),('eo_ln_vertices_m','green')):
                v=d[key]*1e6;v[:,0]-=20;ax.add_patch(Polygon(v,fill=False,ec=color,lw=.8))
            ax.set(xlim=(-2.8,2.8),ylim=(-.5,1.5),xlabel='x from ridge centre (µm)',ylabel='y (µm)',title='%.1f µm: signed longitudinal optical power flow'%r['width_um']);ax.set_aspect('equal')
            fig.colorbar(im,ax=ax,label='S_z / max(|S_z|), fields normalized to 1 W')
        save(fig,'08_optical_power_flow')
    with (plots/'bilayer_vs_HfO2_only.csv').open('w',newline='') as f:
        keys=['width_um','neff_real','HfO2_only_neff_real','group_index','HfO2_only_group_index','effective_area_E2_um2','HfO2_only_effective_area_E2_um2','LN_power_fraction','HfO2_only_LN_power_fraction','change_LN_power_percentage_points']
        writer=csv.DictWriter(f,fieldnames=keys);writer.writeheader();writer.writerows([{k:r[k] for k in keys} for r in rows])
    page=plots/'index.html';text=page.read_text()
    if '07_optical_comparison_and_confinement' not in text:
        extra='<p><a href="comparison_and_power_report.pdf">Comparison and power-flow report</a> · <a href="bilayer_vs_HfO2_only.csv">Comparison data</a></p>'
        for name,title in [('07_optical_comparison_and_confinement','Comparison with 300 nm HfO₂-only'),('08_optical_power_flow','Signed optical power flow')]:extra+='<section><h2>'+title+'</h2><img src="'+name+'.png"></section>'
        page.write_text(text.replace('</html>',extra+'</html>'))
    print('Generated baseline comparison and regional optical-power plots')
if __name__=='__main__':main()
