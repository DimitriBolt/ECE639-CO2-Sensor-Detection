"""Small formula, calibration and error-metric tests for the research model."""
import unittest
import numpy as np
from scipy.stats import norm,chi2
from stage02_detector import (Gaussian,fit_gaussian,llr_features,llr_samples,calibrate,
    empirical_roc,error_rates,binomial_interval,gaussian_draw,theoretical_probability)


class GaussianChecks(unittest.TestCase):
    def test_sum_of_squares_and_features(self):
        y=np.random.default_rng(9).normal(500,30,(40,16));mu=430.
        m=y.mean(1);v=y.var(1,ddof=0)
        np.testing.assert_allclose(np.sum((y-mu)**2,1),16*(v+(m-mu)**2),rtol=1e-13)
        np.testing.assert_allclose(np.sum(y-m[:,None],1),0,atol=2e-12)
        a=Gaussian(530,45**2);b=Gaussian(500,4**2)
        np.testing.assert_allclose(llr_samples(y,a,b),llr_features(m,v,16,a,b),rtol=1e-13,atol=1e-9)

    def test_density_ratio_sign(self):
        y=np.array([[1.,2.,3.,4.],[-2.,0.,2.,0.]])
        a=Gaussian(0,4);b=Gaussian(2,1)
        direct=np.sum(norm.logpdf(y,b.mu,b.sigma)-norm.logpdf(y,a.mu,a.sigma),1)
        np.testing.assert_allclose(llr_samples(y,a,b),direct,rtol=1e-13)

    def test_equal_variance_linear_mean(self):
        y=np.array([[1.,2.,3.,4.],[4.,4.,4.,4.]])
        a=Gaussian(1,9);b=Gaussian(5,9)
        expected=4*((b.mu-a.mu)*y.mean(1)/9+(a.mu**2-b.mu**2)/18)
        np.testing.assert_allclose(llr_samples(y,a,b),expected)

    def test_same_mean_reduced_variance_energy(self):
        a=Gaussian(2,4);b=Gaussian(2,1);n=4
        self.assertGreater(llr_features(2,0,n,a,b),llr_features(2,1,n,a,b))
        self.assertGreater(llr_features(2,0,n,a,b),llr_features(3,0,n,a,b))
        gamma=n*np.log(2)-.5*(1-1/4)*4*chi2.ppf(.05,n)
        self.assertAlmostEqual(theoretical_probability('Gaussian LRT',gamma,n,a,a,b),.05,places=12)

    def test_mle(self):
        m=fit_gaussian([1.,2.,3.,4.]);self.assertEqual(m.mu,2.5);self.assertEqual(m.variance,1.25)
        with self.assertRaises(ValueError):fit_gaussian([5.,5.])
        with self.assertRaises(ValueError):Gaussian(0,-1)

    def test_calibration_strict_comparison_ties(self):
        x=np.arange(1.,101.);c=calibrate(x,.05)
        self.assertLessEqual(np.mean(x>c),.05)
        self.assertEqual(calibrate(np.ones(20),.05),1.)
        self.assertEqual(np.mean(np.ones(20)>1),0.)

    def test_error_rates_and_intervals(self):
        r=error_rates([0,1,2,3],[1,2,3,4],2)
        self.assertEqual(r['p_fa'],.25);self.assertEqual(r['p_d'],.5)
        lo,hi=binomial_interval(0,20000);self.assertEqual(lo,0);self.assertGreater(hi,0)
        lo,hi=binomial_interval(20000,20000);self.assertLess(lo,1);self.assertAlmostEqual(hi,1)

    def test_roc_ties_and_endpoints(self):
        roc,auc=empirical_roc([0,1],[1,2]);self.assertAlmostEqual(auc,.875)
        self.assertEqual(tuple(roc[['p_fa','p_d']].iloc[0]),(0.,0.))
        self.assertEqual(tuple(roc[['p_fa','p_d']].iloc[-1]),(1.,1.))
        self.assertTrue((roc[['p_fa','p_d']].diff().iloc[1:]>=0).all().all())
        for r in roc.itertuples():
            self.assertEqual(np.mean(np.array([0,1])>r.threshold),r.p_fa)
            self.assertEqual(np.mean(np.array([1,2])>r.threshold),r.p_d)

    def test_seed_streams(self):
        h=Gaussian(0,1)
        np.testing.assert_array_equal(gaussian_draw(h,4,20,.61,10),gaussian_draw(h,4,20,.61,10))
        self.assertFalse(np.array_equal(gaussian_draw(h,4,20,0,10),gaussian_draw(h,4,20,0,20)))


if __name__=='__main__':unittest.main(verbosity=2)
