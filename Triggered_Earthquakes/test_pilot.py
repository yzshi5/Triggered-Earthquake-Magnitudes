"""Deterministic unit and evidence checks. No catalog download required."""
import unittest
import numpy as np
from scipy.sparse import csr_matrix

import check
import pilot as p


class PilotTests(unittest.TestCase):
    def test_shape(self):
        w=.2
        x=np.array([-.5,-.1,-.05,0.,.05,.1,.5])
        np.testing.assert_allclose(p.hinge(x,w),[.5,.1,.0625,.05,.0625,.1,.5])
        np.testing.assert_allclose(p.hinge(x,0),abs(x))
        eps=1.e-7
        slope=(p.hinge(x+eps,w)-p.hinge(x-eps,w))/(2*eps)
        np.testing.assert_allclose(slope,[-1,-1,-.5,0,.5,1,1],atol=1e-6)
        with self.assertRaises(ValueError):
            p.hinge(x,-1.)

    def test_normalization_and_common_null(self):
        null=p.laws([2.2,2.1,0.],p.predictor_spec('no_bend'))[1]
        for name in ['0.00','no_bend','linear_slope']+check.WIDTH_NAMES:
            shape=p.predictor_spec(name)
            b,f=p.laws([2.2,2.1,.4],shape)
            self.assertGreater(np.min(f),0)
            np.testing.assert_allclose(b.sum(),1.,atol=1e-14)
            np.testing.assert_allclose(f.sum(axis=1),1.,atol=1e-14)
            np.testing.assert_allclose(p.laws([2.2,2.1,0],shape)[1],null)

    def test_fixed_break_matches_identical_mixture_components(self):
        b,f,_=p.fixed_law([2.3,2.1,.33,2.91])
        shape=np.broadcast_to(np.abs(p.M-2.91),(len(p.M),len(p.M)))
        bg,trigger=p.laws([2.3,2.1,.33],shape)
        np.testing.assert_allclose(bg,b)
        np.testing.assert_allclose(trigger,np.broadcast_to(f,trigger.shape))

    def test_log_slope_signs(self):
        _,f=p.laws([2.2,2.1,.4],p.predictor_spec('0.20'))
        diff=np.diff(np.log(f[100]))/.01
        np.testing.assert_allclose(diff[:90],-1.7,atol=1e-11)
        np.testing.assert_allclose(diff[110:],-2.5,atol=1e-11)

    def test_dense_vs_sparse_and_finite_differences(self):
        rng=np.random.default_rng(134)
        a=rng.dirichlet(np.ones(6),size=12)
        a[0,:]=[1,0,0,0,0,0]
        bg=a[:,0]
        w=np.zeros((len(a),len(p.M)))
        w[:,[0,7,36,132,298]]=a[:,1:]
        y=np.array([0,4,7,11,19,33,40,102,153,175,258,299])
        vec=np.array([2.3,2.1,.25])
        for name in ['0.00','0.20','no_bend','linear_slope']:
            shape=p.predictor_spec(name)
            score=p.Score(y,bg,csr_matrix(w),shape)
            def dense(v):
                b,f=p.laws(v,shape)
                return ((bg[:,None]*b+w@f)[np.arange(len(y)),y])
            def loss(v):
                return -np.log(dense(v)).sum()
            prob,grad=score.prob_and_grad(vec)
            np.testing.assert_allclose(prob,dense(vec),rtol=1e-12)
            h=1e-5
            numeric=[(loss(vec+d*h)-loss(vec-d*h))/(2*h) for d in np.eye(3)]
            np.testing.assert_allclose(grad,numeric,atol=1e-7)

    def test_causal_order_and_exclusions(self):
        # The day-1100 targets have one allowed predecessor exactly 300 days earlier.
        times=np.array([799.,800.,1099.,1100.,1100.,1101.])
        bins=np.array([1,2,3,4,5,6])
        a=dict(time=times,lat=np.full(6,34.),lon=np.array([-117.,-117.,-118.,-117.,-117.,-117.]),
               cell=np.zeros(6,int),bin=bins,mag=p.M[bins])
        _,bg,w=p.weights(a)
        for row in (3,4):
            self.assertEqual(w[row].indices.tolist(),[2])
        self.assertAlmostEqual(bg[3],bg[4])
        self.assertEqual(w[5].indices.tolist(),[4,5])
        a['bin'][3:]=[115,201,299]
        a['mag']=p.M[a['bin']]
        _,bg2,w2=p.weights(a)
        np.testing.assert_allclose(w[:5].toarray(),w2[:5].toarray())
        np.testing.assert_allclose(bg[:5],bg2[:5])

    def test_power_bound(self):
        self.assertAlmostEqual(check.power_max(1),.05)
        self.assertAlmostEqual(check.power_max(0),1.)
        rho=np.sqrt(.05*.8)+np.sqrt(.95*.2)
        self.assertAlmostEqual(check.power_max(rho),.80)
        with self.assertRaises(ValueError):
            check.power_max(1.001)

    def test_archived_evidence(self):
        stats=check.check(check.ROOT/'evidence')
        self.assertEqual(stats['hypothetical_n'],5389)
        self.assertAlmostEqual(stats['scores']['primary']['total_gains'][check.OTHERS.index('0.20')],.30674132,places=7)
        self.assertAlmostEqual(stats['fixed_parameter_resolution'][2]['power_upper_at_size_05'],.17977832,places=7)


if __name__=='__main__':
    unittest.main()
