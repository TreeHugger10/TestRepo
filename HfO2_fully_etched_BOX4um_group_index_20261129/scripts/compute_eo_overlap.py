"""Use registered, terminal-voltage-normalized HFSS data; see HFSS_HANDOFF.md."""
from pathlib import Path
import argparse,json
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from optical_math import load_optical,coupling_per_volt,rotate_eo_tensor
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--optical',type=Path,required=True)
    parser.add_argument('--rf',type=Path,required=True,help='Registered RF NPZ containing x_m,y_m,E_per_V,frequency_Hz')
    parser.add_argument('--metadata',type=Path,required=True)
    parser.add_argument('--tensor',type=Path,required=True,help='NPY full tensor [3,3,3], m/V')
    parser.add_argument('--tensor-axes',choices=('mode','crystal'),required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    meta=json.loads(args.metadata.read_text())
    required=dict(coordinates='MODE_absolute_m',components='MODE_xyz',normalization='per_1V_signal_minus_ground',voltage_convention='peak_terminal_V',phasor_convention='exp(-i*omega*t)')
    for k,v in required.items():
        if meta.get(k)!=v:raise ValueError('Register/normalize RF first: metadata %s must be %r'%(k,v))
    for k in ('rf_material_sources','eo_tensor_source','crystal_domain_orientation','rf_slice_z_m','rf_mesh_description'):
        if not meta.get(k) and meta.get(k)!=0:raise ValueError('Document required input '+k)
    d,e,h=load_optical(args.optical)
    rf=np.load(args.rf,allow_pickle=False)
    x=np.asarray(rf['x_m']).ravel();y=np.asarray(rf['y_m']).ravel();a=rf['E_per_V']
    if not(np.all(np.diff(x)>0) and np.all(np.diff(y)>0)):raise ValueError('RF coordinates must increase')
    if a.shape!=(len(x),len(y),3):raise ValueError('RF E_per_V shape must be [Nx,Ny,3]')
    frequency=float(np.asarray(rf['frequency_Hz']).item())
    if not np.isfinite(frequency) or frequency<0:raise ValueError('Invalid RF frequency')
    X,Y=np.meshgrid(d['eo_x_m'].ravel(),d['eo_y_m'].ravel(),indexing='ij')
    active=d['eo_LN_integration_weights_m2']>0
    query=np.column_stack((X[active],Y[active]))
    registered=np.zeros(e.shape,dtype=complex)
    for k in range(3):
        registered[...,k][active]=RegularGridInterpolator((x,y),a[...,k],bounds_error=True)(query)
    r=np.load(args.tensor,allow_pickle=False)
    if args.tensor_axes=='crystal':r=rotate_eo_tensor(r,d['eo_R_mode_from_crystal'])
    kw=dict(e=e,h=h,weight=d['eo_integration_weights_m2'],epsr_ln_xyz=d['eo_epsr_LN_xyz'],rf_per_V=registered,r_mode=r,wavelength_m=float(d['eo_lambda_m']))
    kappa=coupling_per_volt(ln_weight=d['eo_LN_integration_weights_m2'],**kw)
    nodal=coupling_per_volt(ln_weight=d['eo_ln_mask']*d['eo_integration_weights_m2'],**kw)
    vpil=None if abs(kappa)==0 else float(100*np.pi/abs(kappa))
    result=dict(method='first-order conjugated optical-field EO perturbation; weak-loss approximation',arm_convention='single right arm per peak signal-minus-ground terminal volt',rf_frequency_Hz=frequency,kappa_rad_per_m_V_real=kappa.real,kappa_rad_per_m_V_imag=kappa.imag,abs_kappa_rad_per_m_V=abs(kappa),dn_eff_per_V_real=(kappa*float(d['eo_lambda_m'])/(2*np.pi)).real,dn_eff_per_V_imag=(kappa*float(d['eo_lambda_m'])/(2*np.pi)).imag,VpiL_single_arm_magnitude_V_cm=vpil,nodal_mask_kappa_real=nodal.real,nodal_mask_kappa_imag=nodal.imag,cell_vs_nodal_relative_difference=None if abs(kappa)==0 else abs(kappa-nodal)/abs(kappa),group_index=float(d['eo_group_index']),RF_optical_overlap_converged=False,traveling_wave_response_calculated=False,metadata=meta)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    if args.output.exists():raise FileExistsError('Refusing to overwrite '+str(args.output))
    args.output.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
if __name__=='__main__':main()
