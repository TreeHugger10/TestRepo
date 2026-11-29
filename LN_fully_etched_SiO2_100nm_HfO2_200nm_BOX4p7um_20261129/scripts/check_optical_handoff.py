"""Verify package, full complex optical fields, 1 W power and EO kernel export."""
from pathlib import Path
import hashlib,json
import numpy as np
from optical_math import load_optical,forward_power,poly_area,coupling_per_volt
ROOT=Path(__file__).resolve().parent.parent
def digest(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for block in iter(lambda:f.read(8*1024*1024),b''):h.update(block)
    return h.hexdigest()
def main():
    for record in json.loads((ROOT/'PACKAGE_MANIFEST.json').read_text())['files']:
        p=ROOT/record['path'];assert p.stat().st_size==record['bytes'] and digest(p)==record['sha256'],record['path']
    for path in sorted((ROOT/'optical_fields').glob('*.mat')):
        d,e,h=load_optical(path);w=d['eo_integration_weights_m2'];lw=d['eo_LN_integration_weights_m2']
        assert e.shape==h.shape==(len(d['eo_x_m']),len(d['eo_y_m']),3)
        assert np.isfinite(e).all() and np.isfinite(h).all()
        assert np.all(np.diff(d['eo_x_m'])>0) and np.all(np.diff(d['eo_y_m'])>0)
        np.testing.assert_allclose(forward_power(e,h,w),1,atol=1e-10,rtol=0)
        np.testing.assert_allclose(lw.sum(),poly_area(d['eo_ln_vertices_m']),rtol=1e-8,atol=1e-24)
        np.testing.assert_allclose([d['eo_BOX_thickness_m'],d['eo_SiO2_inner_thickness_m'],d['eo_HfO2_outer_thickness_m']],[4.7e-6,100e-9,200e-9],rtol=0,atol=1e-15)
        tag=path.name.split('_')[0];kernel=np.load(ROOT/'optical_fields'/(tag+'_optical_EO_kernel.npz'))
        # Synthetic coefficient and uniform RF only verify the exported kernel;
        # they are not physical EO parameters or an HFSS calculation.
        rf=np.zeros_like(e);rf[...,0]=1e5;r=np.zeros((3,3,3));r[0,0,0]=1e-12
        direct=coupling_per_volt(e,h,w,lw,d['eo_epsr_LN_xyz'],rf,r,float(d['eo_lambda_m']))
        indirect=np.sum(kernel['K_per_delta_eta_rad_per_m'][:,0,0])*1e-7
        np.testing.assert_allclose(indirect,direct,rtol=1e-10,atol=1e-15)
        print('%s: 1 W verified; ng=%.9f; LN power=%.3f%%; EO kernel verified'%(path.name,d['eo_group_index'],100*d['eo_LN_power_fraction_cellweighted']))
    print('PASS: package checksums, both optical exports and synthetic EO-kernel contraction')
if __name__=='__main__':main()
