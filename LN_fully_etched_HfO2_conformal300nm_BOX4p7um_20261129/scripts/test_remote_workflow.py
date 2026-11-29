"""Synthetic RF fixture checks the real-file CLI, registration and input guards.

This creates no physical HFSS result. Synthetic coefficients/fields are temporary.
"""
from pathlib import Path
import json,subprocess,sys,tempfile
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
def main():
    with tempfile.TemporaryDirectory(prefix='hfss-handoff-test-') as folder:
        p=Path(folder)
        a=np.zeros((4,3,3),complex);a[...,0]=1e5
        np.savez(p/'rf.npz',x_m=np.linspace(17e-6,23e-6,4),y_m=np.linspace(-1e-6,2e-6,3),E_per_V=a,frequency_Hz=0.)
        r=np.zeros((3,3,3));r[0,0,0]=1e-12;np.save(p/'r.npy',r)
        meta=json.loads((ROOT/'hfss_inputs'/'rf_metadata_TEMPLATE.json').read_text())
        meta.update(rf_material_sources='Synthetic test only',eo_tensor_source='Synthetic test only',crystal_domain_orientation='Synthetic test only',rf_slice_z_m=0.,rf_mesh_description='Synthetic uniform field on 4x3 grid')
        (p/'meta.json').write_text(json.dumps(meta))
        command=[sys.executable,str(ROOT/'scripts'/'compute_eo_overlap.py'),'--optical',str(ROOT/'optical_fields'/'w1p2_PRIMARY_conformal300nm_BOX4p7um_1550nm.mat'),'--rf',str(p/'rf.npz'),'--metadata',str(p/'meta.json'),'--tensor',str(p/'r.npy'),'--tensor-axes','mode','--output',str(p/'out.json')]
        good=subprocess.run(command,capture_output=True,text=True)
        assert good.returncode==0,good.stderr
        result=json.loads((p/'out.json').read_text())
        assert np.isfinite(result['VpiL_single_arm_magnitude_V_cm'])
        assert result['arm_convention'].startswith('single right arm')
        # Wrong voltage convention must fail, rather than silently introducing sqrt(2).
        meta['voltage_convention']='RMS';(p/'meta.json').write_text(json.dumps(meta))
        wrong=subprocess.run(command,capture_output=True,text=True)
        assert wrong.returncode!=0 and 'voltage_convention' in wrong.stderr
        # A transverse RF slice that misses LN must fail, rather than zero-fill.
        meta['voltage_convention']='peak_terminal_V';(p/'meta.json').write_text(json.dumps(meta))
        np.savez(p/'rf.npz',x_m=np.linspace(1e-6,2e-6,4),y_m=np.linspace(-1e-6,2e-6,3),E_per_V=a,frequency_Hz=0.)
        missing=subprocess.run(command,capture_output=True,text=True)
        assert missing.returncode!=0 and 'out of bounds' in missing.stderr
    print('PASS: synthetic RF-to-real-optical-file CLI; rejects wrong voltage convention and missing LN coverage')
if __name__=='__main__':main()
