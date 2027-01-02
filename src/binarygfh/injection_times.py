"""MATLAB-style H1/L1 injection-time selection, with optional local coverage."""
import sys
import numpy as np
from pyhough.FFTing import usable_interval


def merge_intervals(intervals):
    """Union of positive-length GPS intervals, sorted without filling gaps."""
    a=np.asarray(intervals,float).reshape(-1,2)
    if not np.isfinite(a).all() or np.any(a[:,1]<a[:,0]):
        raise ValueError("Invalid GPS intervals")
    merged=[]
    for lo,hi in sorted(a.tolist()):
        if hi<=lo:
            continue
        if merged and lo<=merged[-1][1]:
            merged[-1][1]=max(hi,merged[-1][1])
        else:
            merged.append([lo,hi])
    return np.asarray(merged,float).reshape(-1,2)


def intersect_intervals(a,b):
    """Intersect two sets of GPS intervals with a linear two-pointer sweep."""
    a,b=merge_intervals(a),merge_intervals(b)
    i=j=0
    out=[]
    while i<len(a) and j<len(b):
        lo=max(a[i,0],b[j,0])
        hi=min(a[i,1],b[j,1])
        if hi>lo:
            out.append([lo,hi])
        if a[i,1]<=b[j,1]:
            i+=1
        else:
            j+=1
    return np.asarray(out,float).reshape(-1,2)


def master_coverage(store,det):
    """Nominal short-SFT epoch coverage, using headers already in memory.

    FFTing.change_FFT_length labels the middle half of each master with
    short-SFT epochs starting at gps_sec+tbase/4; its span is tbase/2.
    Headers cannot certify nonzero strain within that span.
    """
    if hasattr(store,"index"):
        spans=[usable_interval(gps,tbase) for gps,tbase,*_ in store.index[det]]
    elif hasattr(store,"data"):
        spans=[usable_interval(h.gps_sec,h.tbase) for h,_ in store.data[det]]
    else:
        raise ValueError("SFDB coverage filtering requires indexed master headers")
    return merge_intervals(spans)


def resolve_sampling_domain(settings,domain=None,*,platform=None):
    """Auto: laptop/macOS uses header coverage; CNAF/Linux uses science."""
    mode=domain if domain is not None else settings.get("injection_sampling_domain","auto")
    if mode not in ("auto","science","sfdb"):
        raise ValueError("Injection sampling domain must be auto, science or sfdb")
    if mode!="auto":
        return mode
    site=str(settings.get("where_am_i","")).strip().lower()
    if not site:
        site="laptop" if (sys.platform if platform is None else platform)=="darwin" else ""
    return "sfdb" if site=="laptop" else "science"


def coincident_injection_intervals(store,duration,*,domain="science"):
    """Full nominal-duration H/L science windows, optionally in local data."""
    if not np.isfinite(duration) or duration<=0:
        raise ValueError("Injection duration must be positive")
    coin=intersect_intervals(store.segments["H"],store.segments["L"])
    if domain=="sfdb":
        for det in ("H","L"):
            coin=intersect_intervals(coin,master_coverage(store,det))
    elif domain!="science":
        raise ValueError("Resolve sampling domain before selecting intervals")
    return coin[coin[:,1]-coin[:,0]>=duration]


def get_independent_t0s(segments,duration):
    """MATLAB get_indep_t0s: tile each interval into duration-long windows."""
    starts=[lo+np.arange(int(np.floor((hi-lo)/duration)))*duration
            for lo,hi in segments]
    return np.concatenate(starts) if starts else np.empty(0,float)


def get_pbh_injection_times(store,duration,Ninj,batch_ind=1,*,domain="science",seed=None):
    """Sample segment starts or independent windows, without replacement.

    Matches MATLAB get_pbh_injection_times sampling policy and batch seed;
    NumPy's permutation is not assumed to match MATLAB randperm bit for bit.
    """
    if (int(Ninj)!=Ninj or Ninj<1 or int(batch_ind)!=batch_ind or batch_ind<1):
        raise ValueError("Positive integer injection count and batch required")
    segments=coincident_injection_intervals(store,duration,domain=domain)
    if not len(segments):
        raise ValueError(f"No coincident H/L science windows of {duration:g} s in {domain} domain")
    if seed is None and len(segments)>=Ninj:
        pool=segments[:,0]
        policy="Distinct coincident segments"
    else:
        pool=get_independent_t0s(segments,duration)
        policy="Independent duration-long windows"
    if len(pool)<Ninj:
        raise ValueError(f"Only {len(pool)} independent injection windows in {domain} domain; requested {Ninj}")
    if seed is None:
        seed=3000000+int(batch_ind)
        idx=np.random.RandomState(seed).choice(len(pool),size=int(Ninj),replace=False)
    else:
        idx=np.random.default_rng(seed).choice(len(pool),size=int(Ninj),replace=False)
    from .progress import section,field
    section("Automatic injection times")
    field("Sampling domain","H/L science + SFDB coverage" if domain=="sfdb" else "H/L science segments")
    field("Coincident segments",len(segments))
    field("Sampling policy",policy)
    field("Eligible start times",len(pool))
    field("Batch RNG seed",seed)
    field("Injection times drawn",Ninj)
    return pool[idx]
