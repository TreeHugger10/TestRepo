"""Reintegrate four saved optical modes and plot a fair 1 W comparison.

No new optical solve and no RF assumptions. E/H phases and longitudinal
power flow are retained; field images alone are not the confinement metric.
"""
from pathlib import Path
import csv,hashlib,json
import numpy as np
from scipy.io import loadmat
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
from matplotlib.backends.backend_pdf import PdfPages

ROOT=Path(__file__).resolve().parent
if ROOT.name=='scripts':ROOT=ROOT.parent
BASE=ROOT.parent/'LN_fully_etched_HfO2_conformal300nm_BOX4p7um_20261129'
if (BASE/'HFSS_handoff').is_dir():BASE=BASE/'HFSS_handoff'
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    evidence=[];fields=[];checks=[]
    for tag,width in (('w1p2',1.2),('w1p6',1.6)):
        oldpath=BASE/'optical_fields'/(tag+'_PRIMARY_conformal300nm_BOX4p7um_1550nm.mat')
        newpath=ROOT/'optical_fields'/(tag+'_PRIMARY_Si100_Hf200_BOX4p7_1550nm.mat')
        pair=[]
        for name,path in (('300 nm HfO2 only',oldpath),('100 nm SiO2 + 200 nm HfO2',newpath)):
            d=loadmat(path,squeeze_me=True)
            sz=.5*np.real(d['eo_ex_1W']*d['eo_hy_1W'].conj()-d['eo_ey_1W']*d['eo_hx_1W'].conj())
            total=float(np.sum(sz*d['eo_integration_weights_m2']))
            ln=float(np.sum(sz*d['eo_LN_integration_weights_m2']))
            fraction=ln/total
            nodal=float(np.sum(sz*d['eo_ln_mask']*d['eo_integration_weights_m2'])/total)
            np.testing.assert_allclose(total,1,rtol=0,atol=1e-10)
            np.testing.assert_allclose(fraction,d['eo_LN_power_fraction_cellweighted'],rtol=0,atol=1e-12)
            record=dict(width_um=width,case=name,LN_power_percent=100*fraction,LN_power_nodal_percent=100*nodal,total_forward_power_W=total,LN_forward_power_W=ln,effective_area_E2_um2=float(d['eo_effective_area_E2_m2']*1e12),LN_integrated_area_m2=float(np.sum(d['eo_LN_integration_weights_m2'])),source_file=str(path),source_sha256=digest(path))
            evidence.append(record)
            e2=sum(abs(d['eo_'+k+'_1W'])**2 for k in ('ex','ey','ez'))
            pair.append((record,d,e2))
        old,new=pair
        np.testing.assert_allclose(old[1]['eo_ln_vertices_m'],new[1]['eo_ln_vertices_m'],rtol=0,atol=1e-15)
        np.testing.assert_allclose(old[0]['LN_integrated_area_m2'],new[0]['LN_integrated_area_m2'],rtol=1e-8,atol=1e-24)
        checks.append(dict(width_um=width,LN_geometry_equal=True,x_grid_identical=bool(np.array_equal(old[1]['eo_x_m'],new[1]['eo_x_m'])),y_grid_identical=bool(np.array_equal(old[1]['eo_y_m'],new[1]['eo_y_m'])),increase_cellweighted_percentage_points=new[0]['LN_power_percent']-old[0]['LN_power_percent'],increase_nodal_percentage_points=new[0]['LN_power_nodal_percent']-old[0]['LN_power_nodal_percent'],mode_area_reduction_percent=100*(1-new[0]['effective_area_E2_um2']/old[0]['effective_area_E2_um2'])))
        assert checks[-1]['increase_cellweighted_percentage_points']>0 and checks[-1]['increase_nodal_percentage_points']>0
        fields.append(pair)
    maximum=max(e2.max() for pair in fields for record,d,e2 in pair)
    with PdfPages(ROOT/'plots'/'confinement_evidence.pdf') as pdf:
        fig,axes=plt.subplots(2,2,figsize=(13,8),constrained_layout=True)
        for row,pair in enumerate(fields):
            for col,(record,d,e2) in enumerate(pair):
                ax=axes[row,col]
                im=ax.pcolormesh(d['eo_x_local_m']*1e6,d['eo_y_m']*1e6,(e2/maximum).T,cmap='jet',vmin=0,vmax=1,shading='auto',rasterized=True)
                v=d['eo_ln_vertices_m']*1e6;v[:,0]-=20
                ax.add_patch(Polygon(v,fill=False,ec='cyan',lw=1.1))
                if col==0:
                    v=d['eo_hfo2_vertices_m']*1e6;v[:,0]-=20
                    ax.add_patch(Polygon(v,fill=False,ec='white',lw=.7))
                if col==1:
                    for key,color in (('eo_sio2_inner_envelope_vertices_m','#ffb347'),('eo_hfo2_outer_envelope_vertices_m','white')):
                        v=d[key]*1e6;v[:,0]-=20;ax.add_patch(Polygon(v,fill=False,ec=color,lw=.7))
                ax.set(xlim=(-2.5,2.5),ylim=(-.4,1.3),xlabel='x from ridge centre (µm)',ylabel='y (µm)',title='%.1f µm · %s\nLN power = %.2f%%'%(record['width_um'],record['case'],record['LN_power_percent']))
                ax.set_aspect('equal')
        fig.suptitle('Optical fields at equal 1 W power and one shared intensity colour scale\n1550 nm · fully etched 600 nm LN · 4.7 µm BOX',fontsize=15)
        fig.colorbar(im,ax=axes.ravel().tolist(),label='|E|² / shared maximum over all four 1 W modes')
        fig.savefig(ROOT/'plots'/'confinement_field_comparison.png',dpi=190,bbox_inches='tight');pdf.savefig(fig,bbox_inches='tight');plt.close(fig)

        fig,axes=plt.subplots(1,2,figsize=(12,5.8),constrained_layout=True)
        x=np.arange(2);colors=('#0077b6','#d95f02');labels=('300 nm HfO₂ only','100 nm SiO₂ + 200 nm HfO₂')
        for col in range(2):
            power=[pair[col][0]['LN_power_percent'] for pair in fields]
            area=[pair[col][0]['effective_area_E2_um2'] for pair in fields]
            for ax,values in zip(axes,(power,area)):
                bars=ax.bar(x+(col-.5)*.32,values,.32,color=colors[col],label=labels[col])
                ax.bar_label(bars,labels=[('%.2f%%'%v if ax is axes[0] else '%.4f'%v) for v in values],padding=4,fontsize=10)
        for ax in axes:ax.set_xticks(x,['1.2','1.6']);ax.set_xlabel('Ridge top width (µm)');ax.grid(axis='y',alpha=.2)
        axes[0].set(ylim=(0,100),ylabel='Signed forward optical power in LN (%)',title='Direct power integration in the same LN region')
        axes[1].set(ylim=(0,1.5),ylabel='|E|² effective mode area (µm²)',title='Smaller effective mode area supports the comparison')
        fig.suptitle('Numerical evidence for increased calculated LN power confinement',fontsize=16)
        fig.legend(*axes[0].get_legend_handles_labels(),loc='upper center',bbox_to_anchor=(.5,.94),ncol=2,fontsize=10)
        fig.get_layout_engine().set(rect=(0,.16,1,.73))
        fig.text(.045,.065,'LN power fraction = ∫LN ½ Re(Ex Hy* − Ey Hx*) dA / ∫all ½ Re(Ex Hy* − Ey Hx*) dA.\nBoth cases use complex fields, 1 W normalization, the same LN geometry, and the same cell-area integration method.',fontsize=11)
        fig.savefig(ROOT/'plots'/'confinement_power_evidence.png',dpi=190,bbox_inches='tight');pdf.savefig(fig,bbox_inches='tight');plt.close(fig)
    with (ROOT/'plots'/'confinement_evidence.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(evidence[0]));writer.writeheader();writer.writerows(evidence)
    (ROOT/'results'/'confinement_verification.json').write_text(json.dumps(dict(method='Direct reintegration of saved complex E/H using signed forward Poynting power; geometry-weighted and nodal-mask checks',cases=evidence,comparisons=checks,experimental_validation=False,RF_overlap_computed=False),indent=2)+'\n')
    print(json.dumps(checks,indent=2))
if __name__=='__main__':main()
