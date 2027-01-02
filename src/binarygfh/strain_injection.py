"""Add a PBH signal to the strain before the noise PSD is estimated."""
import numpy as np
from scipy.interpolate import CubicSpline
from pyhough import FFTing, time_conversions as tc
from pyhough.pbh_injections import MatlabPBHInjection
from pyhough.pbh_pn import pn_frequency_amplitude

STRAIN_SCALE = 1e20  # SFDB data hold strain multiplied by 1e20
SIDEREAL_DAY = 86164.09053083288


class StrainInjection:
    """One signal as a continuous time series, added to SFDB master FFTs.

    The default injection adds the signal to each short FFT after its PSD has
    been estimated. Here the signal is part of the data, as in a real search:
    it is windowed with the noise and raises the PSD estimate.

    Source, antenna response and amplitude are those of MatlabPBHInjection.
    The signal starts at gps_start and is zero outside the search band.
    """
    def __init__(self, source, gps_start, duration, band, dt, detector):
        self.gps_start = float(gps_start)
        self.band = tuple(map(float, band))
        # Reuse the source checks, sky position and sidereal response.
        self.ref = MatlabPBHInjection(source, gps_start, self.band, self.band, dt, detector)
        self.end = float(source.get("signal_duration", duration))
        grid = np.linspace(0., self.end, max(int(np.ceil(64*self.end)), 8)+1)
        amp, freq = self._track(grid)
        self.amp = CubicSpline(grid, amp)
        self.freq = CubicSpline(grid, freq)
        self.cycles = self.freq.antiderivative()

    def _track(self, t):
        if self.ref.pn:
            return pn_frequency_amplitude(t, self.ref.source)
        amp, freq = self.ref.provider(t, 0, None)
        if not np.all(np.isfinite(freq)) or np.max(freq) >= self.band[1]:
            raise ValueError("Reference track reaches band exit; initialize a gated 0PN source")
        return amp, freq

    def strain(self, gps):
        """Detector strain (times 1e20) at the given GPS times."""
        mjd = float(tc.gps2mjd(self.gps_start))
        t = np.asarray(gps, float)-self.gps_start+tc.tdt2tdb(mjd)
        out = np.zeros(t.shape)
        on = (t >= 0) & (t <= self.end)
        t = t[on]
        f = self.freq(t)
        ref = self.ref
        hours = tc.gmst(mjd)+t*(86400/SIDEREAL_DAY)/3600
        i = np.mod(np.floor(hours*(ref.nsid-1)/24+.5).astype(int), ref.nsid-1)
        response = ref.sky.Hp()*ref.sid1[i]+ref.sky.Hc()*ref.sid2[i]
        h = np.real(response*np.exp(2j*np.pi*np.mod(self.cycles(t), 1.)))
        in_band = (f >= self.band[0]) & (f <= self.band[1])
        out[on] = np.where(in_band, self.amp(t)*h*STRAIN_SCALE, 0.)
        return out

    def add_to_master(self, sft, head, tfft):
        """Return a copy of a one-sided master FFT with the signal added.

        Nothing is added to gaps, so missing data stay recognizable as missing.
        """
        sft = np.asarray(sft)
        dt, n = head.tsamplu, 2*len(sft)
        quarter = n//4
        # Only the central half of a master is used for short FFTs.
        keep = slice(quarter, 3*quarter)
        h = np.zeros(n)
        h[keep] = self.strain(head.gps_sec+dt*np.arange(quarter, 3*quarter))
        if not np.any(sft) or not np.any(h):
            return sft
        nfft = int(tfft/dt)
        chunk = max(min(nfft//2, int(round(.5/dt))), 1)
        gaps = FFTing.find_gaps(FFTing.get_original_strains(sft), dt, *self.band, chunk)
        h[gaps] = 0.
        return sft+np.fft.rfft(h)[:-1]
