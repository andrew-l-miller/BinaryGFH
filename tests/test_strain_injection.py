"""Injection into the strain, before the PSD is estimated."""
from types import SimpleNamespace
import numpy as np
import pytest
from pyhough import FFTing, time_conversions as tc
from pyhough.pbh_injections import MatlabPBHInjection
from pyhough.pbh_pn import initialize_pn_source, pn_frequency_amplitude
from binarygfh import data
from binarygfh.strain_injection import StrainInjection

GPS, FS, TBASE, BAND = 1368983715., 1024, 256, (71., 169.)


def source(h0=1e-23, mc=.0639, f0=100.):
    df0 = 96/5*np.pi**(8/3)*(6.674e-11*1.98847e30*mc/2.998e8**3)**(5/3)*f0**(11/3)
    s = dict(mc=mc, f0=f0, h0=h0, n=11/3, kn=-df0/f0**(11/3), a=40., d=20., psi=10.,
             cosiota=.5, t00=tc.gps2mjd(GPS))
    return initialize_pn_source(s, 3.5, 1, BAND[1])


def make_store(noise, **options):
    """Master FFTs with 50% overlap; the first usable sample is at GPS."""
    n = TBASE*FS
    masters = []
    for i in range((len(noise)-n)//(n//2)+1):
        head = SimpleNamespace(gps_sec=GPS-TBASE/4+i*TBASE/2, tbase=TBASE, tsamplu=1/FS,
                               normw=1., red=1)
        masters.append((head, np.fft.rfft(noise[i*n//2:i*n//2+n])[:-1]))
    return SimpleNamespace(masters=lambda *a: masters,
                           segments={"H": np.array([[GPS-1e4, GPS+1e4]])}, **options)


def noise(seconds, seed=1):
    return np.random.default_rng(seed).normal(size=int(seconds*FS))*4e-3


def test_same_signal_as_default_injection():
    s, freqs = source(), np.arange(71., 169.)
    old = MatlabPBHInjection(s, GPS, freqs, BAND, 1/FS, "H")
    new = StrainInjection(s, GPS, 400., BAND, 1/FS, "H")
    ratio = []
    for t in np.arange(0, new.end-2, 3.):
        a = abs(old.samples(GPS+t)["sim"])**2
        b = abs(np.fft.fft(new.strain(GPS+t+np.arange(FS)/FS)))[71:169]**2
        assert abs(int(a.argmax())-int(b.argmax())) <= 1
        k = slice(max(a.argmax()-2, 0), a.argmax()+3)
        ratio.append(b[k].sum()/a[k].sum())
    assert np.median(ratio) == pytest.approx(1, abs=.03)


@pytest.mark.parametrize("tfft", (.5, 1., 2.))
def test_signal_follows_the_source_frequency(tfft):
    s, n = source(mc=.098 if tfft < 1 else .0639), int(tfft*FS)
    new = StrainInjection(s, GPS, 400., BAND, 1/FS, "H")
    for t in np.arange(0, new.end-2*tfft, 3.):
        f = pn_frequency_amplitude(np.array([t, t+tfft]), s)[1]
        spectrum = abs(np.fft.fft(new.strain(GPS+t+np.arange(n)/FS)))[:n//2]
        assert f[0]-1/tfft <= spectrum.argmax()/tfft <= f[1]+1/tfft


def test_signal_is_continuous_across_masters():
    signal = StrainInjection(source(), GPS, 400., BAND, 1/FS, "H")
    store = make_store(np.zeros(2*TBASE*FS)+1e-30*np.arange(2*TBASE*FS))
    rng = np.random.default_rng(3)
    kept = []
    for head, z in store.masters():
        z = np.fft.rfft(rng.normal(size=TBASE*FS))[:-1]
        added = FFTing.get_original_strains(signal.add_to_master(z, head, 1.)-z).real
        kept.append(added[len(added)//4:3*len(added)//4])
    got = np.concatenate(kept)
    want = signal.strain(GPS+np.arange(len(got))/FS)
    np.testing.assert_allclose(got, want, atol=2e-5*abs(want).max())


def test_nothing_added_to_gaps():
    x = noise(TBASE)
    x[100*FS:140*FS] = 0
    head, z = make_store(x).masters()[0]
    signal = StrainInjection(source(1e-21), GPS, 400., BAND, 1/FS, "H")
    y = FFTing.get_original_strains(signal.add_to_master(z, head, 1.))
    gaps = lambda strains: FFTing.find_gaps(strains, 1/FS, *BAND, FS//2)
    np.testing.assert_array_equal(gaps(y), gaps(FFTing.get_original_strains(z)))
    assert gaps(y).sum() == 40*FS
    assert abs(y[70*FS:99*FS]).max() > 10*x.std()


def test_zero_master_and_out_of_range_master_are_unchanged():
    signal = StrainInjection(source(), GPS, 400., BAND, 1/FS, "H")
    head, z = make_store(noise(TBASE)).masters()[0]
    assert not np.any(signal.add_to_master(np.zeros_like(z), head, 1.))
    head.gps_sec = GPS+5000
    assert signal.add_to_master(z, head, 1.) is z


@pytest.mark.parametrize("method", ("standard", "long_hp"))
def test_option_raises_psd_and_default_is_unchanged(method):
    x = noise(2*TBASE)
    kw = dict(truth=source(3e-22))
    build = lambda store, **k: data.build_peakmap(store, "H", GPS, 100., 1., BAND,
                                                   psd_method=method, **k)[0]
    quiet = build(make_store(x))
    default = build(make_store(x), **kw)
    explicit = build(make_store(x, inject_before_psd=False), **kw)
    before = build(make_store(x, inject_before_psd=True), **kw)
    np.testing.assert_array_equal(default, explicit)
    # Row 2 is the peak power, row 4 the noise ASD at the peak.
    assert default[4].max() < 2*quiet[4].max()
    assert default[2].max() > 1.5*before[2].max()
    assert before[4].max() > 2*default[4].max()


def test_option_changes_campaign_name_only_when_used():
    from binarygfh.injection_metadata import batch_metadata, campaign_id
    from binarygfh.pbh_search_pm_gfh_v3 import SearchConfig
    cfg = SearchConfig(minf=71, maxf=169, TFFT=1., dur=577, Mcmin=.03017, Mcmax=.06931,
                       run="O4a", fap=.001)
    args = (0, 500, 5, 3, True)
    off = batch_metadata(cfg, [source()], SimpleNamespace(), *args)
    on = batch_metadata(cfg, [source()], SimpleNamespace(inject_before_psd=True), *args)
    assert "inject_before_psd" not in off and on["inject_before_psd"] is True
    assert campaign_id(off) != campaign_id(on)
