"""Exact A/D conditioning settings for the paired coarse injection comparison."""
import math

import numpy as np

HP_STOP_HZ = 40.
HP_PASS_HZ = 60.


def psd_options(method="standard", duration=4., blocks=8, mode="raw"):
    if method not in ("standard", "long_hp"):
        raise ValueError("PSD method must be standard (A) or long_hp (D)")
    if duration not in (2., 3., 4.) or not math.isfinite(blocks) or blocks < 1 or int(blocks) != blocks:
        raise ValueError("Long PSD duration must be 2, 3 or 4 s and blocks a positive integer")
    if mode not in ("median", "ar", "raw"):
        raise ValueError("Long PSD mode must be median, ar or raw")
    if method == "long_hp" and (duration, blocks, mode) != (4., 8, "raw"):
        raise ValueError("Method D requires exactly L=4 s, K=8, mode=raw")
    return dict(psd_method=method, long_psd_duration=float(duration),
                long_psd_blocks=int(blocks), long_psd_mode=mode,
                highpass_stop_hz=HP_STOP_HZ if method=="long_hp" else 0.,
                highpass_pass_hz=HP_PASS_HZ if method=="long_hp" else 0.,
                highpass_kind="master_raised_cosine" if method=="long_hp" else "none")


def highpass_master(sft, tbase):
    """Apply the original laptop taper to DC-origin one-sided SFDB bins.

    Zero through 40 Hz, half cosine from 40 to 60 Hz, unity from 60 Hz.
    Return a copy: method A or later users of the master see unchanged data.
    Master frequency spacing is 1/tbase (no short-FFT bin approximation).
    """
    if not math.isfinite(tbase) or tbase <= 0:
        raise ValueError("Invalid master FFT duration")
    z = np.asarray(sft)
    if z.ndim != 1 or not len(z):
        raise ValueError("Expected a one-dimensional master spectrum")
    if (len(z)-1)/tbase < HP_PASS_HZ:
        raise ValueError("Method D master must include the entire 40–60 Hz transition")
    # Do not allocate a full double-precision frequency vector for large masters.
    end = min(len(z), int(math.ceil(HP_PASS_HZ*tbase))+1)
    f = np.arange(end, dtype=float)/tbase
    w = .5*(1.-np.cos(np.pi*np.clip((f-HP_STOP_HZ)/(HP_PASS_HZ-HP_STOP_HZ),0.,1.)))
    out = z.copy() if z.dtype.kind in "fc" else z.astype(float)
    out[:end] *= w
    return out
