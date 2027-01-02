"""Generate or load injection catalogues and dispatch production batches."""
from pathlib import Path
import hashlib
import json
import numpy as np
from .storage import loadmat
from .data import as_list
from .injection_times import get_pbh_injection_times, resolve_sampling_domain
from .injection_metadata import default_injection_dmax
from pyhough.pbh_pn import validate_pn_options

def make_example_catalogue(cfg, mc, dmax, gps, *, batch_ind=1, dmin=0., seed=None):
    """Draw the same example distributions as the MATLAB source generator.

    Uniform volume, f0 in [minf,maxf/2], uniform RA, declination, cos(iota)
    and polarization over the legacy MATLAB ranges. In particular, uniform
    declination (not isotropic sky) intentionally matches that example.
    Use a saved MATLAB catalogue for exact paired draws instead.
    """
    from pyhough import physics, time_conversions as tc
    gps = np.asarray(gps, float).ravel()
    if not (cfg.Mcmin <= mc <= cfg.Mcmax and 0 <= dmin < dmax
            and cfg.minf < cfg.maxf/2 and batch_ind >= 1 and len(gps)
            and np.all(np.isfinite(gps))):
        raise ValueError("Invalid example Monte Carlo setup")
    n = 11/3
    k = float(physics.calc_k(mc))
    const = physics.constants()
    sources, distances = [], []
    rng=np.random.default_rng(seed) if seed is not None else None
    for i, t in enumerate(gps, 1):
        global_inj = (batch_ind-1)*len(gps)+i
        u = rng.random() if rng is not None else np.random.RandomState(1000000+global_inj).rand()
        d = (dmin**3+u*(dmax**3-dmin**3))**(1/3)
        # Matches the parameter ranges and separate distance/source seeds
        # of gen_rand_pow_law_sig; do not assume cross-language RNG equality.
        v = rng.random(8) if rng is not None else np.random.RandomState(2000000+global_inj).rand(8)
        f0 = cfg.minf+(cfg.maxf/2-cfg.minf)*v[0]
        a, dec, ci, psi = 360*v[2], -90+180*v[3], -1+2*v[4], -90+180*v[5]
        # Legacy astro_coord equatorial -> ecliptic rotation.
        ar, dr, eps = np.deg2rad([a, dec, 23.4392911])
        x, y, z = np.cos(dr)*np.cos(ar), np.cos(dr)*np.sin(ar), np.sin(dr)
        e_y = y*np.cos(eps)+z*np.sin(eps)
        e_z = -y*np.sin(eps)+z*np.cos(eps)
        ecl = [float(np.rad2deg(np.arctan2(e_y,x))%360),
               float(np.rad2deg(np.arctan2(e_z,np.hypot(x,e_y))))]
        c, G, Msun = const["c"], const["G"], const["Msun"]
        h0 = 4/(d*const["units"]["kpc_to_m"])*(G*mc*Msun/c**2)**(5/3)*(np.pi*f0/c)**(2/3)
        epoch = float(tc.gps2mjd(t))
        sources.append(dict(a=a,d=dec,cosiota=ci,psi=psi,ecl=ecl,mc=mc,
            f0=f0,n=n,kn=k,df0=k*f0**n,x0=f0**(1-n),t00=epoch,
            pepoch=epoch,fepoch=epoch,h0=h0,h=h0,eta=-2*ci/(1+ci**2)))
        distances.append(d)
    return dict(source_all=sources,d_all=np.asarray(distances),t00_all=gps,dmin=dmin,dmax=dmax)


def run_injection_campaign(cfg,s,store,out,*,dmax=None,Ninj=None,PN_order=None,q=None,
        catalogue=None,starts=None,dmin=None,batch_ind=1,mc=None,
        uncert_flag=True,CR_thr=5.,coin_dist=3.,save_output=True,sampling_domain=None,
        path_resolver=Path,example_config=None,runner=None,
        psd=None,followup_enabled=None,paired=None,paired_seed=None):
    """Run one batch. Production defaults use MATLAB distance calibration."""
    if runner is None:
        from .pbh_inject_v3_V_calc_fu import pbh_inject_v3_V_calc_fu as runner
    if batch_ind<1 or (Ninj is not None and Ninj<1):
        raise ValueError("Positive batch and injection count required")
    from .psd_options import psd_options
    if psd is None:
        psd=psd_options(s.get("psd_method","standard"),s.get("long_psd_duration",4.),
                        s.get("long_psd_blocks",8),s.get("long_psd_mode","raw"))
    else:
        psd=psd_options(psd["psd_method"],psd["long_psd_duration"],
                        psd["long_psd_blocks"],psd["long_psd_mode"])
    followup_enabled=bool(s.get("followup_enabled",True) if followup_enabled is None else followup_enabled)
    paired=bool(s.get("paired",False) if paired is None else paired)
    paired_seed=int(s.get("paired_seed",0) if paired_seed is None else paired_seed)
    if paired_seed<0:
        raise ValueError("paired_seed must be nonnegative")
    if psd["psd_method"]=="long_hp" and (followup_enabled or cfg.TFFT not in (.5,1.) or s.get("icwhite",0)):
        raise ValueError("Method D requires real data, coarse-only recovery and TFFT=0.5 or 1 s")
    catalogue = catalogue if catalogue is not None else s.get("catalogue")
    domain="catalogue" if catalogue is not None else "explicit"
    if catalogue is None:
        dmin = float(s.get("dmin",0.) if dmin is None else dmin)
        dmax = float(s["dmax"] if dmax is None and "dmax" in s else (default_injection_dmax(cfg) if dmax is None else dmax))
        Ninj = s.get("Ninj",100) if Ninj is None else Ninj
        if int(Ninj)!=Ninj or Ninj<1: raise ValueError("Positive integer Ninj required")
        Ninj=int(Ninj)
        mc = s.get("mc") if mc is None else mc
        if mc is None: raise ValueError("Specify the injected chirp mass (mc)")
        PN_order, q = validate_pn_options(s.get("PN_order",0) if PN_order is None else PN_order,
                                           s.get("q",1) if q is None else q)
        # Seed by physical draw identity, independent of PSD and stable when
        # other shells are added. Separate GPS and source random streams.
        seed=None
        if paired:
            key=json.dumps([paired_seed,cfg.run,cfg.tag,float(mc),dmin,dmax,Ninj,batch_ind],
                           separators=(",",":"))
            seed=int.from_bytes(hashlib.sha256(key.encode()).digest()[:8],"little")
        requested=starts if starts is not None else s.get("starts",[])
        if isinstance(requested,str) and requested.lower()=="many" and starts is None:
            requested=[]
        available = np.asarray(requested,float).ravel()
        white=bool(s.get("icwhite",0))
        if starts is not None:
            if len(available) not in (1,Ninj):
                raise ValueError("Provide one explicit start or Ninj explicit starts")
            gps=np.repeat(available,Ninj) if len(available)==1 else available
        elif not white and (example_config is None or Ninj>1 or not len(available)):
            # MATLAB's t00='many': do not use the coarse-search starts list.
            domain=resolve_sampling_domain(s,sampling_domain)
            gps=get_pbh_injection_times(store,cfg.dur,Ninj,batch_ind,domain=domain,
                                         **({"seed":seed} if seed is not None else {}))
        elif not white:
            # Preserve the fixed single-injection MATLAB example.
            if example_config==1 and cfg.run=="O4a" and list(available)==[1368983715]:
                available=np.array([1369185155.])
            gps=available[:1]
        else:
            domain="synthetic"
            # Keep the existing synthetic timing and seeding policy.
            if not len(available):
                raise ValueError("Set starts or supply --starts for synthetic noise")
            if len(available)==1:
                gps=available[0]+((batch_ind-1)*Ninj+np.arange(Ninj))*(cfg.dur+cfg.TFFT)
            elif Ninj>1:
                gps=np.array([np.random.RandomState(3000000+(batch_ind-1)*Ninj+i+1).choice(available)
                              for i in range(Ninj)])
            else:
                gps=available[:1]
        # MATLAB expects the full nominal injection interval in both science segments.
        for det in (() if s.get("icwhite",0) else ("H","L")):
            seg=store.segments[det]
            if not all(np.any((seg[:,0]<=t)&(t+cfg.dur<=seg[:,1])) for t in gps):
                raise ValueError(f"Not all injection windows are in {det} science time")
        r=make_example_catalogue(cfg,mc,dmax,gps,batch_ind=batch_ind,dmin=dmin,seed=None if seed is None else seed+1)
    else:
        r=loadmat(path_resolver(str(catalogue).format(batch=batch_ind)),simplify_cells=True)
        if starts is not None or mc is not None or sampling_domain is not None:
            raise ValueError("GPS and chirp mass must come from the supplied catalogue")
        if Ninj is not None and Ninj!=len(as_list(r["source_all"])):
            raise ValueError("Ninj must equal the number of supplied catalogue sources")
        for key,value in (("dmin",dmin),("dmax",dmax)):
            if key in r and value is not None and not np.isclose(value,r[key]):
                raise ValueError(f"{key} must match the catalogue sampling volume")
        dmin = float(r.get("dmin",0.) if dmin is None else dmin)
        dmax = r.get("dmax",s.get("dmax")) if dmax is None else dmax
        if dmax is None:
            raise ValueError("Provide the original catalogue sampling dmax")
        dmax=float(dmax)
        if PN_order is None: PN_order=s.get("PN_order")
        if q is None: q=s.get("q")
        if PN_order is not None:
            PN_order,q=validate_pn_options(PN_order,s.get("q",1) if q is None else q)
        elif q is not None:
            raise ValueError("Provide PN_order when changing q")
    sources=as_list(r["source_all"])
    if not all(cfg.Mcmin<=float(src["mc"])<=cfg.Mcmax for src in sources):
        raise ValueError("Catalogue chirp masses are outside selected configuration")
    from .progress import field
    field("Injection batch",batch_ind)
    return runner(cfg,r,store,dmin=dmin,dmax=dmax,output=None,
        output_root=Path(out)/"inj" if save_output else None,batch_ind=batch_ind,
        sampling_domain=domain,
        CR_thr=CR_thr,coin_dist=coin_dist,uncert_flag=uncert_flag,PN_order=PN_order,q=q,
         science_weights=s.get("followup_science_weights",True),
         **({"psd":psd,"followup_enabled":followup_enabled,"paired_seed":paired_seed if paired else None}
            if paired or not followup_enabled or psd["psd_method"]!="standard" else {}))
