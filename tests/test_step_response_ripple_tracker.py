import unittest
import numpy as np
from WorkingProjects.TLS_Spectroscopy.Client_modules.Helpers.step_response.ripple_tracker import track_map


def synthetic(seed=0, kind='ripples', dark=False):
    rng=np.random.default_rng(seed)
    t=np.r_[np.arange(1,21,2), np.arange(25,105,5),np.arange(110,510,10)].astype(float)
    f=np.arange(2236.,2255.01,.25)
    center=2245.3-4.4*np.exp(-t/65)+.35*np.exp(-((t-15)/7)**2)
    offsets=[0.] if kind=='single' else [-2.7,-1.55,0.,1.65,2.85,3.8]
    strengths=[4.] if kind=='single' else [.7,1.4,4.,3.2,1.4,.7]
    z=np.zeros((len(f),len(t)))
    for k,(o,a) in enumerate(zip(offsets,strengths)):
        variation=1+.30*np.sin(t/29+k*1.9)
        z+=a*variation*np.exp(-.5*((f[:,None]-center[None,:]-o)/(.29 if kind!='single' else .6))**2)
    z*=(-1 if dark else 1)
    z+=-84+.025*(f[:,None]-2245)+.8*np.sin(t[None,:]/70)+rng.normal(0,.16,z.shape)
    return t,f,z,center


class TestTracker(unittest.TestCase):
    def test_single_and_ripples_keep_identity(self):
        for kind in ['single','ripples']:
            for dark in [False,True]:
                t,f,z,true=synthetic(7,kind,dark)
                r=track_map(t,f,z,polarity='dark' if dark else 'bright',anchor_mhz=2245.3)
                ok=r['supported']
                self.assertGreater(np.mean(ok),.85)
                self.assertLess(np.sqrt(np.mean((r['frequency_mhz'][ok]-true[ok])**2)),.22)
                self.assertLess(np.max(np.abs(r['frequency_mhz'][ok]-true[ok])),.5)
    def test_missing_data_remain_missing(self):
        t,f,z,true=synthetic()
        z[:,20:24]=np.nan
        z[np.abs(f[:,None]-true[None,:])<.4]=np.nan
        r=track_map(t,f,z,anchor_mhz=2245.3)
        self.assertFalse(np.any(r['supported']))
        self.assertTrue(np.all(np.isnan(r['frequency_mhz'])))
    def test_empty_columns(self):
        t,f,z,true=synthetic()
        z[:,20:24]=np.nan
        r=track_map(t,f,z,anchor_mhz=2245.3)
        self.assertFalse(np.any(r['supported'][20:24]))
        self.assertTrue(np.all(np.isnan(r['frequency_mhz'][20:24])))
    def test_noise_does_not_become_a_trace(self):
        t,f,z,_=synthetic()
        z=np.random.default_rng(33).normal(0,1,z.shape)
        r=track_map(t,f,z)
        self.assertLess(np.mean(r['supported']),.1)
        self.assertFalse(r['quality_accepted'])
    def test_reversed_frequency_axis(self):
        t,f,z,_=synthetic()
        a=track_map(t,f,z,anchor_mhz=2245.3)
        b=track_map(t,f[::-1],z[::-1],anchor_mhz=2245.3)
        np.testing.assert_allclose(a['frequency_mhz'],b['frequency_mhz'],equal_nan=True)
    def test_crossing_is_withheld(self):
        t,f,z,c=synthetic(34,'single')
        crossing=2246.5-.03*t
        z+=4*np.exp(-.5*((f[:,None]-crossing[None,:])/.4)**2)
        r=track_map(t,f,z,anchor_mhz=2245.3)
        contact=abs(c-crossing)<.6
        self.assertFalse(np.any(r['supported'][contact]))
        self.assertTrue(r['identity_review_required'])

    def test_periodic_aliases_not_certified(self):
        t,f,_,_=synthetic()
        z=np.cos(2*np.pi*(f[:,None]-.1*t[None,:])/2)
        r=track_map(t,f,z)
        self.assertLess(np.mean(r['supported']),.1)
        self.assertFalse(r['quality_accepted'])

    def test_out_of_band_feature_not_replaced_by_noise(self):
        t,f,_,_=synthetic()
        true=2245+14*np.exp(-t/30)
        z=-84+4*np.exp(-.5*((f[:,None]-true[None,:])/.4)**2)
        z+=np.random.default_rng(80).normal(0,.1,z.shape)
        r=track_map(t,f,z,anchor_mhz=2245)
        absent=true>f[-1]+.7
        self.assertFalse(np.any(r['supported'][absent]))

    def test_sparse_late_template_does_not_mix_early_spectra(self):
        t=np.array([1,2,4,8,16,32,64,128,256,500.])
        f=np.arange(2234.,2255,.25);c=2245-7*np.exp(-t/200)
        z=-84+np.random.default_rng(2).normal(0,.1,(len(f),len(t)))
        for a,o in [(4,0),(3,1.7),(1,-1.4)]:
            z+=a*np.exp(-.5*((f[:,None]-c[None,:]-o)/.3)**2)
        r=track_map(t,f,z,anchor_mhz=c[-1])
        ok=r['supported']
        self.assertGreater(np.mean(ok),.8)
        self.assertLess(np.max(abs(r['frequency_mhz'][ok]-c[ok])),.2)

    def test_invalid_axes(self):
        t,f,z,_=synthetic()
        with self.assertRaises(ValueError):track_map(t[::-1],f,z)
        bad=f.copy();bad[10]=bad[9]
        with self.assertRaises(ValueError):track_map(t,bad,z)

if __name__=='__main__': unittest.main()


def moving_narrow_line(seed=31):
    t=np.r_[np.arange(0,11),np.arange(12,31,2),np.arange(35,101,5),np.arange(120,281,20),298.]
    f=np.arange(3675.,3720.01,.25)
    center=3708.-27.*np.exp(-t/260.)
    z=-70+.9*np.exp(-.5*((f[:,None]-center)/.28)**2)
    z+=np.random.default_rng(seed).normal(0,.09,z.shape)
    return t,f,z,center


def test_moving_late_narrow_line_is_not_erased_by_template_median():
    t,f,z,center=moving_narrow_line()
    r=track_map(t,f,z)
    assert r['quality_accepted']
    assert r['coverage']>=.8
    assert np.nanmax(abs(r['frequency_mhz']-center))<.3
    assert r['method']=='template_registration_aligned_single_line_v1'
    ref={'template_frequency_mhz':r['frequency_axis_mhz'],
         'template_profile':r['template'],'tracking_settings':r['settings']}
    on_center=3703.-2*np.exp(-t/12.)
    on=-70+.9*np.exp(-.5*((f[:,None]-on_center)/.28)**2)
    on+=np.random.default_rng(42).normal(0,.09,on.shape)
    result=track_map(t,f,on,template_reference=ref,anchor_mhz=r['anchor_mhz'])
    assert result['quality_accepted']
    assert np.nanmax(abs(result['frequency_mhz']-on_center))<.3


def test_moving_doublet_is_not_collapsed_to_single_line_fallback():
    t,f,z,center=moving_narrow_line()
    z+=.85*np.exp(-.5*((f[:,None]-center-1.5)/.28)**2)
    r=track_map(t,f,z)
    assert r['method']!='template_registration_aligned_single_line_v1'


def test_aligned_fallback_preserves_missing_columns_and_reversed_axis():
    t,f,z,center=moving_narrow_line()
    z[:,12:14]=np.nan
    a=track_map(t,f,z)
    b=track_map(t,f[::-1],z[::-1])
    assert not np.any(a['supported'][12:14])
    np.testing.assert_allclose(a['frequency_mhz'],b['frequency_mhz'],equal_nan=True)


def test_uncertain_columns_do_not_bridge_a_false_crossing_across_good_data():
    from unittest.mock import patch
    from WorkingProjects.TLS_Spectroscopy.Client_modules.Helpers.step_response import ripple_tracker as tracker
    t,f,z,center=synthetic(7,'single')
    original=tracker._path
    def path_with_uncertain_ends(time,shifts,scores,settings):
        out=original(time,shifts,scores,settings)
        for j,displacement in [(0,1.5),(-5,-1.5)]:
            out[j]=np.argmin(abs(shifts-(center[j]-center[-1]+displacement)))
            scores[:,j]*=.1
        return out
    with patch.object(tracker,'_path',path_with_uncertain_ends):
        r=track_map(t,f,z,anchor_mhz=2245.3)
    assert not r['supported'][0] and not r['supported'][-5]
    assert np.mean(r['supported'][1:-5])>.9


def test_narrow_window_retains_large_isolated_line_motion():
    t,f,z,center=moving_narrow_line()
    keep=(f>=3679)&(f<=3708)
    r=track_map(t,f[keep],z[keep])
    assert r['quality_accepted']
    assert r['coverage']>=.9
    assert np.nanmax(abs(r['frequency_mhz']-center))<.3
