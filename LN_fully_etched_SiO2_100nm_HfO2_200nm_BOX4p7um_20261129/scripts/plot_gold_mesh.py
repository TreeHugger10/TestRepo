from pathlib import Path
import json,csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent.parent
def main():
    checks=json.loads((ROOT/'results'/'gold_edge_mesh_summary.json').read_text())
    base={r['tag']:r for r in json.loads((ROOT/'results'/'optical_summary.json').read_text())}
    fig,ax=plt.subplots(figsize=(10,5),constrained_layout=True)
    for r,color in zip(checks,('#0077b6','#d95f02')):
        values=[base[r['tag']]['modal_loss_estimate_dB_cm'],r['edge_5nm_attenuation_dB_cm'],r['edge_2p5nm_attenuation_dB_cm']]
        ax.semilogy(range(3),values,'o-',label='%.1f µm ridge; final change %.2f%%'%(r['width_um'],100*r['relative_difference']),color=color)
    ax.set(xticks=range(3),xticklabels=['Inherited grid','5 nm × 10 nm edges','2.5 nm × 5 nm edges'],xlabel='Local Au edge mesh: dx × dy',ylabel='Modeled modal attenuation (dB/cm)',title='Gold-edge mesh check at 1550 nm: inherited Metal outer boundaries')
    ax.grid(alpha=.25,which='both');ax.legend()
    fig.get_layout_engine().set(rect=(0,.12,1,.88))
    fig.text(.05,.025,'The two finest edge grids agree within 5%. This is a numerical consistency check of the modeled Au loss.\nMain optical group indices use the inherited grid. Open-boundary loss, roughness and fabrication loss are not certified.',fontsize=10)
    for ext in ('png','pdf'):fig.savefig(ROOT/'plots'/('09_gold_edge_mesh_check.'+ext),dpi=200,bbox_inches='tight')
    plt.close(fig)
    with (ROOT/'results'/'gold_edge_mesh_summary.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(checks[0]));writer.writeheader();writer.writerows(checks)
    page=ROOT/'plots'/'index.html';text=page.read_text()
    if '09_gold_edge_mesh_check' not in text:page.write_text(text.replace('</html>','<section><h2>Gold-edge mesh consistency check</h2><a href="09_gold_edge_mesh_check.pdf">PDF</a><img src="09_gold_edge_mesh_check.png"></section></html>'))
    print('Generated gold-edge consistency figure and CSV')
if __name__=='__main__':main()
