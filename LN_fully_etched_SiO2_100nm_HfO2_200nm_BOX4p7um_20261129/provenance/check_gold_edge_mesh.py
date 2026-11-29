"""Separate 1550 nm gold-edge refinement diagnostics; main ng grid unchanged."""
from concurrent.futures import ProcessPoolExecutor
import multiprocessing
import json
import numpy as np
from scipy.io import loadmat
from calculate_optical import ROOT,lumapi,profile,candidates,scalar,set_solver,write

def width_check(tag,width):
    original=loadmat(ROOT/'fields'/(tag+'_bilayer100Si200Hf_1550nm_optical.mat'),squeeze_me=True)
    reference=profile(original['x_m'],original['y_m'],[original[k] for k in ('Ex','Ey','Ez')])
    seed=float(np.real(original['neff']));out=[]
    with lumapi.MODE(hide=True) as m:
        m.load(str(ROOT/'projects'/(tag+'_bilayer100Si200Hf_1550nm.lms')));m.switchtolayout()
        for name,xc in (('AuSignalEdge',17.5e-6),('AuGroundEdge',22.5e-6)):
            m.addmesh();m.set('name',name)
            for p,v in [('x min',xc-.15e-6),('x max',xc+.15e-6),('y min',-.05e-6),('y max',2.05e-6),('z',0),('z span',1e-6),('override x mesh',1),('override y mesh',1),('override z mesh',0),('set maximum mesh step',1)]:m.set(p,v)
        for dx in (5e-9,2.5e-9):
            key=tag+'_Au_edge_%g_nm'%(dx*1e9);path=ROOT/'results'/(key+'.json')
            if path.exists():out.append(json.loads(path.read_text()));continue
            print('LOSS CHECK START '+key,flush=True)
            m.switchtolayout()
            for name in ('AuSignalEdge','AuGroundEdge'):
                m.setnamed(name,'dx',dx);m.setnamed(name,'dy',2*dx)
            set_solver(m,1550e-9,seed);m.eval('edge_count=findmodes;')
            count=int(scalar(m.getv('edge_count')))
            records,best=candidates(m,count,width,reference)
            assert best is not None and best[0]['correlation']>.99
            r=best[0];loss=40*np.pi*r['neff_imag']/(1550e-9*np.log(10)*100)
            data=dict(tag=tag,width_um=width*1e6,Au_edge_dx_nm=dx*1e9,Au_edge_dy_nm=2*dx*1e9,wavelength_nm=1550,**r,modeled_modal_attenuation_dB_cm=float(loss),solver_boundaries='Metal inherited; open-boundary loss not certified',group_index_recomputed_on_this_grid=False)
            write(path,data);out.append(data)
            print('LOSS CHECK PASS %s: attenuation %.7g dB/cm; overlap %.8f'%(key,loss,r['correlation']),flush=True)
    return out

def main():
    with ProcessPoolExecutor(max_workers=2,mp_context=multiprocessing.get_context('spawn')) as pool:
        futures=[pool.submit(width_check,t,w) for t,w in (('w1p2',1.2e-6),('w1p6',1.6e-6))]
        results=[f.result() for f in futures]
    summary=[]
    for values in results:
        coarse,fine=values;relative=abs(coarse['modeled_modal_attenuation_dB_cm']-fine['modeled_modal_attenuation_dB_cm'])/max(abs(fine['modeled_modal_attenuation_dB_cm']),1e-30)
        summary.append(dict(tag=fine['tag'],width_um=fine['width_um'],edge_5nm_attenuation_dB_cm=coarse['modeled_modal_attenuation_dB_cm'],edge_2p5nm_attenuation_dB_cm=fine['modeled_modal_attenuation_dB_cm'],relative_difference=relative,edge_mesh_5percent_consistency_passed=relative<.05,open_boundary_loss_certified=False))
    write(ROOT/'results'/'gold_edge_mesh_summary.json',summary)
    print('GOLD EDGE DIAGNOSTICS COMPLETE',flush=True)
if __name__=='__main__':main()
