"""Injection-batch provenance and MATLAB-compatible configuration names."""
from dataclasses import asdict
import hashlib
import json
from pathlib import Path
import numpy as np
from pyhough import physics
from .data import SyntheticNoiseStore

# get_pbh_V_mc_dmax.m: distances returned in Mpc there, kpc here.
DISTANCE_DEFAULTS = (
    (4., .010047321824274, .013132346371343, .938*1.7),
    (3., .013132346371343, .01854679248725, 1.074*1.7*1.5),
    (2., .01854679248725, .030170209348027, 1.230*1.7*1.4),
    (1., .030170209348027, .069312939695989, .716*1.7*4),
    (.5, .069312939695989, .1, .546*1.7*4),
)


def default_injection_dmax(config):
    if (config.minf, config.maxf) == (71, 169):
        for tfft, lo, hi, d in DISTANCE_DEFAULTS:
            if np.allclose((config.TFFT,config.Mcmin,config.Mcmax),
                           (tfft,lo,hi),rtol=0,atol=1e-8):
                return d*1000
    raise ValueError("No calibrated distance default for this configuration; specify dmax in kpc")


def campaign_id(metadata):
    return hashlib.sha256(json.dumps(metadata,sort_keys=True,separators=(",",":"),
                                    allow_nan=False).encode()).hexdigest()[:16]


def batch_metadata(config,sources,store,dmin,dmax,CR_thr,coin_dist,uncert_flag,*,science_weights=True):
    masses=[float(s["mc"] if "mc" in s else physics.calc_mc_with_k(abs(s["kn"]))) for s in sources]
    models=[(float(s.get("PN_order",0)),float(s.get("q",1)),
             "signal_duration" in s) for s in sources]
    homogeneous=all(m==masses[0] for m in masses) and all(m==models[0] for m in models)
    pn,q,bounded=models[0] if homogeneous else (None,None,None)
    meta={k:(float(v) if k!="run" else str(v)) for k,v in asdict(config).items()}
    meta.update(Mc=masses[0] if homogeneous else None,PN_order=pn,q=q,
                pn_campaign=bounded,Ninj=len(sources),dmin=float(dmin),dmax=float(dmax),
                CR_thr=float(CR_thr),coin_dist=float(coin_dist),uncert_flag=bool(uncert_flag),
                noise="white" if isinstance(store,SyntheticNoiseStore) else "real",
                homogeneous=homogeneous,followup_science_weights=bool(science_weights))
    # Only recorded when used, so names of existing campaigns do not change.
    if getattr(store,"inject_before_psd",False):
        meta["inject_before_psd"]=True
    if isinstance(store,SyntheticNoiseStore):
        meta.update(noise_seed=store.seed, noise_amp=store.ampnoise,
                    noise_sample_rate=store.sample_rate,noise_normw=store.normw)
    return meta


def catalogue_fingerprint(sources,distances,gps):
    # Physical draws, independent of the chosen PN override.
    values=[[float(s.get(k,np.nan)) for k in ("mc","f0","a","d","cosiota","psi","h0","kn")]
            +[float(d),float(t)] for s,d,t in zip(sources,distances,gps)]
    # Sort so an accidentally reordered catalogue is also recognized.
    a=np.asarray(values,dtype="<f8")
    rows=sorted(row.tobytes() for row in a)
    return hashlib.sha256(b"".join(rows)).hexdigest()


def campaign_output_path(root,config,meta,batch_ind):
    if not meta["homogeneous"]:
        raise ValueError("Campaign output requires a single chirp mass and waveform model per batch")
    label=(f"{config.run}_{config.tag}_Mc{meta['Mc']:.8g}_"
           f"d{meta['dmin']:.8g}-{meta['dmax']:.8g}_"
           f"PN{meta['PN_order']:g}_q{meta['q']:.8g}_{campaign_id(meta)}")
    return Path(root)/f"config_FU_{label}"/f"Vmc_FU_config_{label}_batch_{batch_ind:04d}.mat"
