"""Readable plain-text progress, flushed for interactive and HTCondor jobs."""
from functools import partial
from pathlib import Path
import textwrap
import numpy as np

log = partial(print, flush=True)


def banner(title):
    log("\n" + "="*72)
    log(title)
    log("="*72)


def section(title):
    log("\n" + title)
    log("-"*min(72,len(title)))


def field(label, value, *, indent=2):
    """One labeled quantity per line; wrap long values under their column."""
    prefix = " "*indent + f"{label:<23} : "
    lines = textwrap.wrap(str(value),width=max(20,76-len(prefix)),
                          break_long_words=True,break_on_hyphens=False) or [""]
    log(prefix+lines[0])
    for line in lines[1:]:
        log(" "*len(prefix)+line)


def path_text(path):
    if path is None:
        return "In memory (not saved)"
    p=Path(path)
    try:
        return str(p.absolute().relative_to(Path.cwd()))
    except ValueError:
        return str(p)


def noise_label(store):
    name=type(store).__name__
    if name=="SyntheticNoiseStore":
        return f"Gaussian white noise (seed {store.seed})"
    return "Real data" if name in ("SFDBStore","FixtureStore") else name


def config_summary(c):
    field("Observing run",c.run)
    field("Frequency band",f"{c.minf:g} - {c.maxf:g} Hz")
    field("Chirp mass range",f"{c.Mcmin:.6g} - {c.Mcmax:.6g} Msun")
    field("FFT duration",f"{c.TFFT:g} s")
    field("Search duration",f"{c.dur:g} s")
    field("False alarm probability",f"{c.fap:g}")
    field("Reference fraction",f"{c.ref_perc_time:g}")


def trial_result(result):
    """Report existing veto decisions and distinguish CR from thresholds."""
    status = "VETO" if result["veto"] else "SURVIVES"
    reason = result.get("reason", "")
    l, h = (np.asarray(result.get(k, [])).ravel() for k in ("Lcand", "Hcand"))
    field("Trial outcome",status + (f" ({reason})" if reason and result["veto"] else ""),indent=4)
    if l.size >= 6 and h.size >= 6:
        field("Critical ratio (L1, H1)",f"{l[5]:.3f}, {h[5]:.3f}",indent=4)
        detail=f"{(l[5]+h[5])/2:.3f}"
        if "threshold" in result:
            detail += f" (threshold {result['threshold']:.3f})"
        field("Mean critical ratio",detail,indent=4)
    if reason == "projection":
        field("Projected counts (L1)",f"{result['nc_L_new']:.3g} / {l[4]:.3g} previous",indent=4)
        field("Projected counts (H1)",f"{result['nc_H_new']:.3g} / {h[4]:.3g} previous",indent=4)


def followup_map_summary(det, result):
    if "CR" not in result:
        return
    cr=np.asarray(result["CR"])
    finite=cr[np.isfinite(cr)]
    detail=f"{cr.shape[0]} x {cr.shape[1]} pixels"
    if finite.size:
        detail += f"; max CR {finite.max():.3f}"
    field(f"{det}1 follow-up map",detail,indent=4)
    field("Finite map pixels",f"{finite.size:,} / {cr.size:,}",indent=4)
    if "cand2" in result:
        cand=np.asarray(result["cand2"])
        field("Selected candidates",int(np.any(cand != 0,axis=0).sum()),indent=4)
