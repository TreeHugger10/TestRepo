"""Verify checksums, complex field dimensions, 1 W power, and LN area."""
from pathlib import Path
import hashlib,json
import numpy as np
from optical_math import load_optical,forward_power,poly_area
ROOT=Path(__file__).resolve().parent.parent
def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for data in iter(lambda:f.read(8*1024*1024),b''):h.update(data)
    return h.hexdigest()
def main():
    for r in json.loads((ROOT/'PACKAGE_MANIFEST.json').read_text())['files']:
        p=ROOT/r['path'];assert p.stat().st_size==r['bytes'] and sha(p)==r['sha256'],r['path']
    for p in sorted((ROOT/'optical_fields').glob('*.mat')):
        d,e,h=load_optical(p);x=d['eo_x_m'].ravel();y=d['eo_y_m'].ravel()
        assert e.shape==h.shape==(len(x),len(y),3)
        assert np.isfinite(e).all() and np.isfinite(h).all()
        assert np.all(np.diff(x)>0) and np.all(np.diff(y)>0)
        w=d['eo_integration_weights_m2'];lw=d['eo_LN_integration_weights_m2']
        assert np.all(w>=0) and np.all(lw>=0) and np.all(lw<=w)
        power=forward_power(e,h,w)
        np.testing.assert_allclose(power,1,atol=1e-10,rtol=0)
        np.testing.assert_allclose(np.sum(lw),poly_area(d['eo_ln_vertices_m']),atol=1e-24,rtol=1e-8)
        np.testing.assert_allclose(d['eo_BOX_thickness_m'],4.7e-6,atol=1e-15,rtol=0)
        assert d['eo_group_index_available']==1 and np.isfinite(d['eo_group_index'])
        print('%s: grid=%s; power=%.12f W; ng=%.10f; LN power=%.3f%%'%(p.name,e.shape[:2],power,d['eo_group_index'],100*d['eo_LN_power_fraction_cellweighted']))
    print('PASS: package checksums and both optical handoffs')
if __name__=='__main__':main()
