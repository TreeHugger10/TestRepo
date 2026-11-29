from pathlib import Path
import json
import numpy as np
ROOT=Path(__file__).resolve().parent
def main():
    checks=[]
    for file in sorted((ROOT/'results').glob('*_geometry.json')):
        a=json.loads(file.read_text())['after'];ln=np.asarray(a['LNRib']['vertices'])
        inside=np.asarray(a['SiO2InnerEnvelope']['vertices']);outside=np.asarray(a['HfO2OuterEnvelope']['vertices'])
        np.testing.assert_allclose(a['SiO2Box']['y max']-a['SiO2Box']['y min'],4.7e-6,rtol=0,atol=1e-15)
        np.testing.assert_allclose(ln[:,1].max(),.6e-6,rtol=0,atol=1e-15)
        np.testing.assert_allclose(inside[:,1].max(),.7e-6,rtol=0,atol=1e-15)
        np.testing.assert_allclose(outside[:,1].max(),.9e-6,rtol=0,atol=1e-15)
        t=ln[2]-ln[1];normal=np.array([t[1],-t[0]]);normal/=np.linalg.norm(normal)
        inner_distance=(inside[[3,4]]-ln[1])@normal
        outer_distance=(outside[[3,4]]-ln[1])@normal
        np.testing.assert_allclose(inner_distance,100e-9,rtol=0,atol=1e-15)
        np.testing.assert_allclose(outer_distance-inner_distance,200e-9,rtol=0,atol=1e-15)
        for polygon,radius in ((inside,100e-9),(outside,300e-9)):
            assert len(polygon)==98
            np.testing.assert_allclose(np.linalg.norm(polygon[4:50]-ln[2],axis=1),radius,rtol=0,atol=1e-15)
            np.testing.assert_allclose(np.linalg.norm(polygon[50:96]-ln[3],axis=1),radius,rtol=0,atol=1e-15)
        assert a['LNRib']['mesh order']<a['SiO2InnerEnvelope']['mesh order']<a['HfO2OuterEnvelope']['mesh order']
        checks.append(dict(tag=file.name.split('_')[0],LN_height_nm=600,SiO2_inner_normal_thickness_nm=100,HfO2_outer_normal_thickness_nm=200,BOX_um=4.7,passed=True))
    assert len(checks)==2
    (ROOT/'results'/'geometry_validation.json').write_text(json.dumps(checks,indent=2)+'\n')
    print('PASS: actual top, sidewall and corner offsets; layer order; fully etched LN; 4.7 um BOX for both widths')
if __name__=='__main__':main()
