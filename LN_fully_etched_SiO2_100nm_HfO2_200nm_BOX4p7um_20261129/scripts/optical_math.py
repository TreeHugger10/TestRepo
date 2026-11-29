"""Optical quadrature and first-order EO coupling; all axes are MODE xyz.

Fields are peak complex phasors and P=integral Re(E cross H*)/2 dA.
Coupling uses the conjugated-field, weak-loss perturbation approximation.
It does not calculate RF fields, a full traveling-wave response, or adjoint loss.
"""
import numpy as np
EPS0=8.8541878128e-12
C0=299792458.

def poly_area(v):
    if len(v)<3:return 0.
    v=np.asarray(v)-v[0]
    return .5*abs(np.dot(v[:,0],np.roll(v[:,1],-1))-np.dot(v[:,1],np.roll(v[:,0],-1)))

def clip_poly(vertices,axis,bound,greater):
    result=[]
    if not len(vertices):return np.empty((0,2))
    prev=vertices[-1];inside=(prev[axis]>=bound) if greater else (prev[axis]<=bound)
    for curr in vertices:
        new_inside=(curr[axis]>=bound) if greater else (curr[axis]<=bound)
        if new_inside!=inside:result.append(prev+(bound-prev[axis])/(curr[axis]-prev[axis])*(curr-prev))
        if new_inside:result.append(curr)
        prev=curr;inside=new_inside
    return np.asarray(result).reshape(-1,2)

def quadrature(x,y,bounds,vertices):
    def cells(a,lo,hi):
        edge=np.r_[a[0],.5*(a[:-1]+a[1:]),a[-1]]
        left=np.maximum(edge[:-1],lo);right=np.minimum(edge[1:],hi)
        return left,right,np.maximum(right-left,0)
    xl,xr,wx=cells(x,*bounds[:2]);yl,yr,wy=cells(y,*bounds[2:])
    weight=wx[:,None]*wy[None,:];frac=np.zeros_like(weight)
    ix=np.flatnonzero((xr>vertices[:,0].min())&(xl<vertices[:,0].max())&(xr>xl))
    iy=np.flatnonzero((yr>vertices[:,1].min())&(yl<vertices[:,1].max())&(yr>yl))
    for i in ix:
        for j in iy:
            v=vertices
            for axis,bound,greater in ((0,xl[i],True),(0,xr[i],False),(1,yl[j],True),(1,yr[j],False)):
                v=clip_poly(v,axis,bound,greater)
                if not len(v):break
            frac[i,j]=np.clip(poly_area(v)/weight[i,j],0,1)
    return weight,frac

def forward_power(e,h,weight):
    return float(np.sum(.5*np.real(e[...,0]*h[...,1].conj()-e[...,1]*h[...,0].conj())*weight))

def rotate_eo_tensor(r_crystal,R_mode_from_crystal):
    r=np.asarray(r_crystal);R=np.asarray(R_mode_from_crystal)
    if r.shape!=(3,3,3) or R.shape!=(3,3):raise ValueError('Expected full 3x3x3 EO tensor and 3x3 rotation')
    np.testing.assert_allclose(R@R.T,np.eye(3),atol=1e-12)
    if np.linalg.det(R)<0:raise ValueError('Use a right-handed rotation')
    return np.einsum('ia,jb,kc,abc->ijk',R,R,R,r)

def coupling_per_volt(e,h,weight,ln_weight,epsr_ln_xyz,rf_per_V,r_mode,wavelength_m):
    """Return complex d(beta)/dV [rad/(m V)] for ONE arm and local RF phase.

    r_mode[i,j,k] defines delta(1/epsr)_ij=sum_k r_ijk E_RF,k.
    r units m/V; RF units (V/m)/V; optical epsr is relative, not RF epsr.
    No assumed r33, RF voltage, EO symmetry, or MZI factor is introduced.
    """
    e=np.asarray(e);h=np.asarray(h);rf=np.asarray(rf_per_V);r=np.asarray(r_mode)
    if e.shape!=h.shape or e.shape!=rf.shape or e.shape[-1]!=3:raise ValueError('E, H and RF must have shape [Nx,Ny,3]')
    if r.shape!=(3,3,3) or not np.isfinite(r).all():raise ValueError('Supply a finite full EO tensor in m/V')
    np.testing.assert_allclose(r,r.swapaxes(0,1),atol=1e-20,rtol=1e-10)
    if np.iscomplexobj(r) and np.any(r.imag):raise ValueError('This helper expects real Pockels coefficients')
    if not np.all(np.isfinite(e)) or not np.all(np.isfinite(h)):raise ValueError('Nonfinite optical field')
    active=ln_weight>0
    if not np.all(np.isfinite(rf[active])):raise ValueError('RF data do not cover every LN integration cell')
    if not np.isfinite(wavelength_m) or wavelength_m<=0:raise ValueError('Invalid wavelength')
    power=forward_power(e,h,weight)
    if not np.isfinite(power) or power<=0:raise ValueError('Expected positive forward optical power')
    eps=np.asarray(epsr_ln_xyz).reshape(3)
    if np.max(abs(np.imag(eps)))>1e-12:raise ValueError('This helper assumes lossless optical LN permittivity')
    total=0j
    for i in range(3):
        for j in range(3):
            deta=np.einsum('k,nk->n',r[i,j,:],rf[active])
            deps=-EPS0*eps[i]*eps[j]*deta
            total+=np.sum(e[...,i][active].conj()*deps*e[...,j][active]*ln_weight[active])
    omega=2*np.pi*C0/wavelength_m
    return complex(omega*total/(4*power))

def load_optical(path):
    from scipy.io import loadmat
    d=loadmat(path,squeeze_me=True)
    e=np.stack([d['eo_'+k+'_1W'] for k in ('ex','ey','ez')],axis=-1)
    h=np.stack([d['eo_'+k+'_1W'] for k in ('hx','hy','hz')],axis=-1)
    return d,e,h
