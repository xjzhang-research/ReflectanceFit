"""Scientific sanity checks (run python -m unittest -v)."""
import unittest
import tempfile
from pathlib import Path
import numpy as np
import pandas as pd
from numpy.testing import assert_allclose
from optics import reflectance,bruggeman,build_films
from materials import interpolate,table
from main import observations
from scipy.optimize import least_squares


class PhysicsChecks(unittest.TestCase):
    def setUp(self):self.w=np.linspace(400,800,51)

    def test_bare_and_zero_layer(self):
        n=3.85+0.1j
        exact=abs((1-n)/(1+n))**2
        assert_allclose(reflectance(self.w,[],n),exact)
        assert_allclose(reflectance(self.w,[(np.full(51,1.46),0)],n),exact)

    def test_single_absorbing_layer_analytic(self):
        n=2+0.3j;sub=3.85+0.1j;d=137
        phase=np.exp(4j*np.pi*n*d/self.w)
        r01=(1-n)/(1+n);r12=(n-sub)/(n+sub)
        expected=abs((r01+r12*phase)/(1+r01*r12*phase))**2
        assert_allclose(reflectance(self.w,[(n,d)],sub),expected,rtol=1e-12)

    def test_absorbing_thick_layer_and_polarization(self):
        n=2+0.3j
        assert_allclose(reflectance(self.w,[(n,100000)],3.85),abs((1-n)/(1+n))**2)
        stack=[(1.46,80),(2.02,130)]
        assert_allclose(reflectance(self.w,stack,3.85,0,'s'),reflectance(self.w,stack,3.85,0,'p'))
        assert_allclose(reflectance(self.w,[],1.5,np.rad2deg(np.arctan(1.5)),'p'),0,atol=1e-28)

    def test_oblique_analytic_and_inverse(self):
        # Independent Snell-angle Fresnel expression for an absorbing film.
        from main import prepare_model
        for pol in ('s','p','unpolarized'):
            cfg={'angle_deg':60,'polarization':pol,'materials':{'Si':{'type':'constant','n':3.85,'k':0.02},'film':{'type':'constant','n':1.46}},'substrate':'Si','layers':[{'material':'film','thickness_nm':120,'bounds_nm':[80,180]}]}
            theta=np.deg2rad(60);n=[1,1.46,3.85+0.02j]
            c=[np.cos(np.arcsin(np.sin(theta)/complex(v))) for v in n]
            def analytic(p):
                if p=='s':r=[(n[j]*c[j]-n[j+1]*c[j+1])/(n[j]*c[j]+n[j+1]*c[j+1]) for j in (0,1)]
                else:r=[(n[j+1]*c[j]-n[j]*c[j+1])/(n[j+1]*c[j]+n[j]*c[j+1]) for j in (0,1)]
                z=np.exp(4j*np.pi*n[1]*c[1]*137/self.w)
                return abs((r[0]+r[1]*z)/(1+r[0]*r[1]*z))**2
            expected=(analytic('s')+analytic('p'))/2 if pol=='unpolarized' else analytic(pol)
            assert_allclose(reflectance(self.w,[(1.46,137)],n[-1],60,pol),expected,atol=1e-12)
            model,_,x,lo,hi=prepare_model(cfg,self.w,Path('.'))
            target=expected/reflectance(self.w,[],n[-1],60,pol)
            result=least_squares(lambda p:model(p)-target,x,bounds=(lo,hi),gtol=1e-12)
            assert_allclose(result.x,[137],atol=1e-5)

    def test_ema_equation_and_endpoints(self):
        a=np.full(51,2+0.1j);b=np.ones(51)
        assert_allclose(bruggeman(a,b,0),b)
        assert_allclose(bruggeman(a,b,1),a)
        e=bruggeman(a,b,0.5)**2
        assert_allclose(0.5*(a*a-e)/(a*a+2*e)+0.5*(b*b-e)/(b*b+2*e),0,atol=1e-14)

    def test_gaussian_zero_limit(self):
        layers=[{'material':'oxide','thickness_nm':137}]
        indices={'oxide':np.full(51,1.46)}
        smooth=reflectance(self.w,build_films(self.w,layers,indices,{'mode':'none'},0),3.85)
        graded=reflectance(self.w,build_films(self.w,layers,indices,{'mode':'gaussian'},1e-6),3.85)
        assert_allclose(smooth,graded,atol=1e-8)

    def test_multilayer_inverse_with_roughness(self):
        from main import prepare_model
        cfg={'materials':{'Si':{'type':'constant','n':3.85,'k':0.02},'oxide':{'type':'constant','n':1.46},'nitride':{'type':'constant','n':2.02}},'substrate':'Si','layers':[{'material':'oxide','thickness_nm':65,'bounds_nm':[20,150]},{'material':'nitride','thickness_nm':115,'bounds_nm':[20,200]}],'roughness':{'mode':'ema','value_nm':2,'bounds_nm':[0,10],'fit':True}}
        model,names,x0,lo,hi=prepare_model(cfg,self.w,Path('.'))
        truth=np.array([70,120,3])
        target=model(truth)
        result=least_squares(lambda p:model(p)-target,x0,bounds=(lo,hi),x_scale=hi-lo,gtol=1e-12,ftol=1e-12,xtol=1e-12)
        assert_allclose(result.x,truth,atol=1e-4)

    def test_gaussian_discretization_convergence(self):
        layers=[{'material':'oxide','thickness_nm':137}]
        indices={'oxide':np.full(51,1.46)}
        def spectrum(count):
            return reflectance(self.w,build_films(self.w,layers,indices,{'mode':'gaussian','slices':count},3),3.85)
        assert_allclose(spectrum(30),spectrum(120),atol=1e-5)

    def test_excel_baseline_ratio_and_no_extrapolation(self):
        with tempfile.TemporaryDirectory() as td:
            path=Path(td)
            df=pd.DataFrame({'wavelength_nm':self.w,'sample':50.,'bare':100.,'dark':10.})
            df.to_excel(path/'data.xlsx',index=False)
            cfg={'data':{'sample':{'path':'data.xlsx','intensity_column':'sample','dark_column':'dark'},'baseline':{'path':'data.xlsx','intensity_column':'bare','dark_column':'dark'}}}
            w,y=observations(cfg,path)
            assert_allclose(y,40/90)
            with self.assertRaises(ValueError):
                interpolate([300],pd.DataFrame({'wavelength_nm':[400,800],'n':[1,1],'k':[0,0]}))


if __name__=='__main__':unittest.main()
