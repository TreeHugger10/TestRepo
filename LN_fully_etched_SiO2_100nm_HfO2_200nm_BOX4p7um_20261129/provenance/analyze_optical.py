"""Full native-grid optical analysis and EO-ready export; no assumed RF data."""
from pathlib import Path
import csv,hashlib,json
import numpy as np
from scipy.io import loadmat,savemat
from matplotlib.path import Path as PolygonPath
from optical_math import EPS0,C0,poly_area,clip_poly,forward_power

ROOT=Path(__file__).resolve().parent
BASELINE=ROOT.parent/'LN_fully_etched_HfO2_conformal300nm_BOX4p7um_20261129'

def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
    return h.hexdigest()
def write(path,data):path.write_text(json.dumps(data,indent=2)+'\n')
def axis_cells(nodes,lo,hi):
    edges=np.r_[nodes[0],.5*(nodes[:-1]+nodes[1:]),nodes[-1]]
    return np.clip(edges[:-1],lo,hi),np.clip(edges[1:],lo,hi)
def polygon_fraction(xl,xr,yl,yr,vertices):
    """Exact clipping near edges; interior cells are classified in vectorized C."""
    X,Y=np.meshgrid((xl+xr)/2,(yl+yr)/2,indexing='ij')
    fraction=PolygonPath(vertices).contains_points(np.column_stack((X.ravel(),Y.ravel()))).reshape(X.shape).astype(float)
    boundary=np.zeros(X.shape,bool)
    for a,b in zip(vertices,np.roll(vertices,-1,axis=0)):
        ix=np.flatnonzero((xr>=min(a[0],b[0]))&(xl<=max(a[0],b[0]))&(xr>xl))
        iy=np.flatnonzero((yr>=min(a[1],b[1]))&(yl<=max(a[1],b[1]))&(yr>yl))
        boundary[np.ix_(ix,iy)]=True
    for i,j in zip(*np.where(boundary)):
        v=vertices
        for axis,limit,greater in ((0,xl[i],True),(0,xr[i],False),(1,yl[j],True),(1,yr[j],False)):
            v=clip_poly(v,axis,limit,greater)
            if not len(v):break
        fraction[i,j]=np.clip(poly_area(v)/((xr[i]-xl[i])*(yr[j]-yl[j])),0,1)
    return fraction
def rectangle_fraction(xl,xr,yl,yr,a):
    fx=np.maximum(0,np.minimum(xr,a['x max'])-np.maximum(xl,a['x min']))/np.maximum(xr-xl,1e-300)
    fy=np.maximum(0,np.minimum(yr,a['y max'])-np.maximum(yl,a['y min']))/np.maximum(yr-yl,1e-300)
    return fx[:,None]*fy[None,:]

def main():
    completion=json.loads((ROOT/'results'/'completion.json').read_text());assert completion['complete']
    rows=json.loads((ROOT/'results'/'group_index_results.json').read_text())
    (ROOT/'optical_fields').mkdir(exist_ok=True)
    baseline={r['tag']:r for r in json.loads((BASELINE/'HFSS_handoff'/'results'/'optical_export_checks.json').read_text())}
    summaries=[]
    for row in rows:
        tag=row['tag'];raw=ROOT/'fields'/(tag+'_bilayer100Si200Hf_1550nm_optical.mat')
        d=loadmat(raw,squeeze_me=True);x=d['x_m'];y=d['y_m']
        a=json.loads((ROOT/'results'/(tag+'_geometry.json')).read_text())['after']
        bounds=np.array([a['FDE'][p] for p in ('x min','x max','y min','y max')])
        xl,xr=axis_cells(x,*bounds[:2]);yl,yr=axis_cells(y,*bounds[2:]);w=(xr-xl)[:,None]*(yr-yl)[None,:]
        e=np.stack([d[k] for k in ('Ex','Ey','Ez')],axis=-1)
        h=np.stack([d[k] for k in ('Hx','Hy','Hz')],axis=-1)
        raw_power=forward_power(e,h,w);assert raw_power>0 and np.isfinite(raw_power)
        e=e/np.sqrt(raw_power);h=h/np.sqrt(raw_power)
        power=forward_power(e,h,w);np.testing.assert_allclose(power,1,atol=1e-12,rtol=0)
        f={}
        for name,key in (('LNRib','LN'),('SiO2InnerEnvelope','inner_envelope'),('HfO2OuterEnvelope','outer_envelope')):
            vertices=np.asarray(a[name]['vertices'])
            f[key]=polygon_fraction(xl,xr,yl,yr,vertices)
            np.testing.assert_allclose(np.sum(f[key]*w),poly_area(vertices),rtol=1e-8,atol=1e-24)
        for difference in (f['inner_envelope']-f['LN'],f['outer_envelope']-f['inner_envelope']):assert difference.min()>-1e-8
        f['SiO2_upper']=np.clip(f.pop('inner_envelope')-f['LN'],0,1)
        f['HfO2_upper']=np.clip(f.pop('outer_envelope')-f['LN']-f['SiO2_upper'],0,1)
        for name,key in (('SiO2Box','BOX'),('SiHandle','Si'),('Signal','Au_signal'),('Ground','Au_ground')):f[key]=rectangle_fraction(xl,xr,yl,yr,a[name])
        used=sum(f.values());assert used.max()<1+1e-8
        f['air']=np.clip(1-used,0,1)
        np.testing.assert_allclose(sum(f.values()),1,atol=1e-8,rtol=0)
        sz=.5*np.real(e[...,0]*h[...,1].conj()-e[...,1]*h[...,0].conj())
        intensity=np.sum(abs(e)**2,axis=-1)
        region_power={name:float(np.sum(sz*fraction*w)) for name,fraction in f.items()}
        region_e2={name:float(np.sum(intensity*fraction*w)/np.sum(intensity*w)) for name,fraction in f.items()}
        np.testing.assert_allclose(sum(region_power.values()),1,atol=1e-10,rtol=0)
        np.testing.assert_allclose(sum(region_e2.values()),1,atol=1e-10,rtol=0)
        effective_area=float(np.sum(intensity*w)**2/np.sum(intensity**2*w))
        X,Y=np.meshgrid(x,y,indexing='ij');width=row['width_um']*1e-6
        ln_mask=(Y>=0)&(Y<=.6e-6)&(abs(X-20e-6)<=width/2+(.6e-6-Y)/np.tan(np.deg2rad(75)))
        point=json.loads((ROOT/'results'/(tag+'_lambda1550_nm.json')).read_text())
        nxyz=np.array(point['LN_index_xyz_real']);eps=nxyz**2
        wavelength=float(d['wavelength_m']);omega=2*np.pi*C0/wavelength
        material=np.load(ROOT/'fields'/(tag+'_material_map.npz'))
        gold_index=complex(material['index_x'][np.argmin(abs(material['x_m']-16e-6)),np.argmin(abs(material['y_m']-1e-6))])
        assert np.imag(gold_index**2)>0
        au_fraction=f['Au_signal']+f['Au_ground']
        au_bulk_absorption_density=.5*omega*EPS0*np.imag(gold_index**2)*intensity
        gold_absorption=float(np.sum(au_bulk_absorption_density*au_fraction*w))
        alpha_gold_dB_cm=10/np.log(10)*gold_absorption/100
        alpha_modal_dB_cm=float(40*np.pi*np.imag(d['neff'])/(wavelength*np.log(10)*100))
        active=(f['LN']*w)>0;ln_weights=f['LN']*w
        # This optical-only kernel is not a physical RF overlap or VpiL result.
        ea=e[active];kernel=-(omega*EPS0/(4*power))*np.einsum('ni,nj,i,j,n->nij',ea.conj(),ea,eps,eps,ln_weights[active])
        np.savez_compressed(ROOT/'optical_fields'/(tag+'_optical_EO_kernel.npz'),x_m=X[active],y_m=Y[active],K_per_delta_eta_rad_per_m=kernel,ln_area_weights_m2=ln_weights[active],R_mode_from_crystal=np.array([[0,0,1],[1,0,0],[0,1,0]]),definition='Sum K[n,i,j]*delta_eta_per_V[n,i,j] gives d(beta)/dV; delta_eta_ij=sum_k r_ijk*E_RF_k; no RF field or EO coefficients assumed')
        data=dict(eo_x_m=x[:,None],eo_y_m=y[:,None],eo_x_local_m=(x-20e-6)[:,None],eo_lambda_m=wavelength,eo_frequency_Hz=C0/wavelength,
                  eo_neff=d['neff'],eo_group_index=row['group_index'],eo_group_index_available=1,eo_group_index_2nm_step=row['group_index_2nm_step'],eo_group_index_step_difference=row['wavelength_step_difference'],
                  eo_group_velocity_m_s=C0/row['group_index'],eo_group_delay_ps_cm=1e10*row['group_index']/C0,eo_native_mode_number=row['native_mode'],eo_TE_fraction=row['TE_fraction'],
                  eo_ridge_width_m=width,eo_ridge_center_x_m=20e-6,eo_LN_height_m=.6e-6,eo_BOX_thickness_m=4.7e-6,eo_SiO2_inner_thickness_m=100e-9,eo_HfO2_outer_thickness_m=200e-9,eo_total_coating_thickness_m=300e-9,
                  eo_layer_order='LN -> SiO2 100 nm -> HfO2 200 nm -> air',eo_ln_vertices_m=np.asarray(a['LNRib']['vertices']),eo_sio2_inner_envelope_vertices_m=np.asarray(a['SiO2InnerEnvelope']['vertices']),eo_hfo2_outer_envelope_vertices_m=np.asarray(a['HfO2OuterEnvelope']['vertices']),
                  eo_polygon_scope='Nested envelopes include their interiors; Boolean subtract LN from inner envelope, then inner envelope from outer envelope to form separate RF material volumes',
                  eo_forward_power_native_W=raw_power,eo_normalized_forward_power_W=power,eo_integration_weights_m2=w,eo_ln_mask=ln_mask.astype(np.uint8),eo_ln_area_fraction=f['LN'],eo_LN_integration_weights_m2=ln_weights,
                  eo_LN_power_fraction_cellweighted=region_power['LN'],eo_LN_power_fraction_nodal=float(np.sum(sz*ln_mask*w)),eo_effective_area_E2_m2=effective_area,
                  eo_ln_index_xyz=nxyz,eo_epsr_LN_xyz=eps,eo_hfo2_index=2.056,eo_sio2_index=1.444,eo_silicon_index=3.476,eo_Au_index_at_1550nm=gold_index,
                  eo_R_mode_from_crystal=np.array([[0.,0.,1.],[1.,0.,0.],[0.,1.,0.]]),eo_axis_mapping='MODE x=crystal Z; MODE y=crystal X; MODE z=crystal Y propagation',
                  eo_array_order='[Nx,Ny]; first dimension x, second y; coordinates metres',eo_field_units='Complex peak optical E (V/m) and H (A/m), normalized together to 1 W forward power',
                  eo_physical_bounds_m=bounds,eo_core_mesh_step_m=7.5e-9,eo_gold_thickness_m=2e-6,eo_gap_m=5e-6,eo_signal_width_m=35e-6,
                  eo_loss_modal_estimate_dB_cm=alpha_modal_dB_cm,eo_Au_absorption_cellweighted_estimate_dB_cm=alpha_gold_dB_cm,eo_loss_converged=0,eo_overlap_converged=0,eo_RF_fields_included=0,eo_EO_tensor_included=0,eo_single_mode_certified=0,
                  eo_source_fields_sha256=sha(raw),eo_boundary_type='Inherited Metal outer boundaries; optical loss/open-boundary convergence unverified')
        for i,name in enumerate(('ex','ey','ez')):data['eo_'+name+'_1W']=e[...,i]
        for i,name in enumerate(('hx','hy','hz')):data['eo_'+name+'_1W']=h[...,i]
        for name,fraction in f.items():data['eo_area_fraction_'+name]=fraction
        target=ROOT/'optical_fields'/(tag+'_PRIMARY_Si100_Hf200_BOX4p7_1550nm.mat')
        savemat(target,data,do_compression=True,long_field_names=True)
        checked=loadmat(target,squeeze_me=True)
        er=np.stack([checked['eo_'+k+'_1W'] for k in ('ex','ey','ez')],axis=-1);hr=np.stack([checked['eo_'+k+'_1W'] for k in ('hx','hy','hz')],axis=-1)
        np.testing.assert_array_equal(er,e);np.testing.assert_array_equal(hr,h)
        np.testing.assert_allclose(forward_power(er,hr,checked['eo_integration_weights_m2']),1,rtol=0,atol=1e-12)
        old=baseline[tag]
        summary=dict(tag=tag,width_um=row['width_um'],neff_real=row['neff_real'],neff_imag=row['neff_imag'],group_index=row['group_index'],group_index_step_difference=row['wavelength_step_difference'],TE_fraction=row['TE_fraction'],
                     effective_area_E2_um2=effective_area*1e12,LN_power_fraction=region_power['LN'],SiO2_upper_power_fraction=region_power['SiO2_upper'],HfO2_upper_power_fraction=region_power['HfO2_upper'],BOX_power_fraction=region_power['BOX'],air_power_fraction=region_power['air'],
                     group_velocity_m_s=C0/row['group_index'],group_delay_ps_cm=1e10*row['group_index']/C0,target_RF_phase_index_for_velocity_matching=row['group_index'],modal_loss_estimate_dB_cm=alpha_modal_dB_cm,Au_absorption_cellweighted_estimate_dB_cm=alpha_gold_dB_cm,optical_loss_converged=False,
                     normalized_forward_power_W=power,native_grid_shape=list(w.shape),LN_polygon_area_m2=poly_area(np.asarray(a['LNRib']['vertices'])),LN_integrated_area_m2=float(np.sum(ln_weights)),region_power_sum=sum(region_power.values()),region_intensity_fraction_sum=sum(region_e2.values()),
                     HfO2_only_neff_real=old['neff_real'],HfO2_only_group_index=old['group_index'],HfO2_only_LN_power_fraction=old['LN_power_fraction_cellweighted'],HfO2_only_effective_area_E2_um2=old['effective_area_E2_um2'],
                     change_neff=row['neff_real']-old['neff_real'],change_group_index=row['group_index']-old['group_index'],change_LN_power_percentage_points=100*(region_power['LN']-old['LN_power_fraction_cellweighted']),optical_mat=str(target.relative_to(ROOT)),optical_mat_sha256=sha(target))
        summaries.append(summary)
        write(ROOT/'results'/(tag+'_regional_optical_properties.json'),dict(region_signed_power_fractions=region_power,region_E2_fractions=region_e2,Au_index_real=gold_index.real,Au_index_imag=gold_index.imag,loss_scope='Modal and bulk-Au cell-weighted absorption estimates only; no optical-loss convergence certification'))
        print('%s: ng=%.9f; LN power=%.3f%%; Aeff=%.4f um^2; MAT=%.1f MiB'%(tag,row['group_index'],100*region_power['LN'],effective_area*1e12,target.stat().st_size/2**20),flush=True)
    write(ROOT/'results'/'optical_summary.json',summaries)
    with (ROOT/'results'/'optical_summary.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(summaries[0]));writer.writeheader();writer.writerows(summaries)
    write(ROOT/'results'/'analysis_completion.json',dict(optical_analysis_complete=True,normalized_MAT_roundtrip_passed=True,one_watt_power_passed=True,geometric_region_areas_passed=True,region_power_and_E2_sums_passed=True,EO_kernels_exported=True,physical_RF_overlap_calculated=False,physical_VpiL_calculated=False,RF_impedance_calculated=False,RF_velocity_matching_calculated=False,pending_RF_inputs='Matching bilayer RF fields per terminal volt, RF material data and full LN EO tensor required'))
if __name__=='__main__':main()
