"""Explicit data access and MATLAB epoch/science conventions."""
from pathlib import Path
import hashlib
from .progress import log, field, section, path_text
from types import SimpleNamespace
import numpy as np
from scipy.io import savemat
from .storage import loadmat,backend,file_exists,materialize,list_files
from pyhough import FFTing, pm, time_conversions as tc, pbh_followup as fu
from pyhough.pbh_injections import MatlabPBHInjection
from .strain_injection import StrainInjection


class NoUsableData(RuntimeError):
    """A requested window has no usable peakmap (not an I/O failure)."""


def save_mat(path, data):
    path = Path(path)
    remote=backend(path)
    if remote:
        import tempfile
        if file_exists(path): raise FileExistsError(path)
        with tempfile.TemporaryDirectory(prefix="pbh_mat_") as d:
            local=Path(d)/path.name
            savemat(local,data,appendmat=False,long_field_names=True)
            remote.upload(local,path)
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        raise FileExistsError(path)
    tmp = path.with_suffix(".tmp")
    savemat(tmp, data, appendmat=False, long_field_names=True)
    tmp.replace(path)


def structs(rows):
    if not rows:
        return np.empty((0,0))
    a = np.empty((1,len(rows)), dtype=[(k,object) for k in rows[0]])
    for i,row in enumerate(rows):
        for k in a.dtype.names:
            a[k][0,i] = row[k]
    return a


def as_list(value):
    if isinstance(value,dict):
        return [value]
    return list(np.asarray(value,dtype=object).ravel())


def science_segments(path,*,merge=True):
    a = np.loadtxt(path, skiprows=1, ndmin=2)
    if a.shape[1]!=2 or not len(a) or not np.all(np.isfinite(a)):
        raise ValueError("Expected INI FIN science file")
    merged=[]
    for lo,hi in sorted(a.tolist()):
        if hi<=lo:
            continue
        if merge and merged and lo<=merged[-1][1]:
            merged[-1][1]=max(hi,merged[-1][1])
        else:
            merged.append([lo,hi])
    if not merged:
        raise ValueError("No valid science segments")
    return np.asarray(merged)


def science_flags(gps,tfft,segments,fraction):
    # MATLAB basic_info.tim = start + TFFT; science routine treats it as midpoint.
    mid = tc.mjd2gps(tc.gps2mjd(gps)+tfft/86400)
    lo,hi=mid-tfft/2,mid+tfft/2
    # Segments already merged. Search just the relevant local segments.
    overlapping=segments[(segments[:,1]>lo.min())&(segments[:,0]<hi.max())]
    covered=np.zeros_like(lo)
    for a,b in overlapping:
        covered+=np.maximum(0,np.minimum(hi,b)-np.maximum(lo,a))
    return np.clip(covered/tfft,0,1)>=fraction-100*np.finfo(float).eps


class SFDBStore:
    """Index real SFDB09 headers once; load only masters overlapping a window.

    Uses the gwosc-cw package's SFDB reader. No strain
    download, no search for implicit paths, and no MATLAB intermediate inputs.
    """
    def __init__(self, directories, science_dir, run, indices=None):
        from gwosc_cw.sfdb import sfdb_read_an_FFT
        self.reader=sfdb_read_an_FFT
        self.index={}
        self.segments={}
        self.file_sizes={}
        for det,directory in directories.items():
            if indices and det in indices:
                from .sfdb_index import read_index
                self.index[det],sizes=read_index(directory,indices[det])
                self.file_sizes.update(sizes)
                self.segments[det]=science_segments(Path(science_dir).expanduser()/f"Science{det}_{run}.txt")
                section(f"{det}1 reusable SFDB index")
                field("Master FFTs indexed",len(self.index[det]))
                continue
            if backend(directory):
                raise ValueError("GFAL SFDB access requires a reusable header index; run binarygfh.sfdb_index first")
            files=sorted(Path(directory).expanduser().glob("*.SFDB09"))
            if not files:
                raise FileNotFoundError(f"No SFDB09 files in {directory}")
            entries=[]
            section(f"{det}1 data index")
            field("SFDB directory",path_text(directory))
            field("SFDB files",len(files))
            for file_ind,path in enumerate(files,1):
                if file_ind==1 or file_ind%100==0 or file_ind==len(files):
                    log(f"  Indexing file {file_ind:,} / {len(files):,}...")
                with path.open("rb") as f:
                    while True:
                        pos=f.tell()
                        h,*_=self.reader(f,want_sft=False)
                        if h==0:
                            break
                        entries.append((h.gps_sec,h.tbase,path,pos))
            entries.sort(key=lambda x:x[0])
            if len({e[0] for e in entries})!=len(entries):
                raise ValueError(f"Duplicate master timestamps for {det}")
            self.index[det]=entries
            field("Master FFTs indexed",f"{len(entries):,}")
            self.segments[det]=science_segments(Path(science_dir).expanduser()/f"Science{det}_{run}.txt")
            field("Science segments",f"{len(self.segments[det]):,}")

    def masters(self,det,start,duration,tfft):
        for gps,tbase,path,pos in self.index[det]:
            lo,hi=FFTing.usable_interval(gps,tbase)
            if lo>start+duration+tfft/2:
                break
            if hi-tfft/2<start:
                continue
            local=materialize(path,expected_size=self.file_sizes.get(path))
            if path in self.file_sizes and local.stat().st_size!=self.file_sizes[path]:
                raise ValueError(f"SFDB size differs from index: {path}")
            with local.open("rb") as f:
                f.seek(pos)
                h,_,_,z=self.reader(f)
            if h==0 or h.gps_sec!=gps or h.tbase!=tbase:
                raise ValueError(f"SFDB header differs from index: {path} at {pos}")
            yield h,z


class FixtureStore:
    """Use user-exported master FFTs only; never borrow reference peakmaps."""
    def __init__(self, files, science_dir, run):
        self.data={}
        self.segments={}
        for det,paths in files.items():
            rows=[]
            for path in paths:
                r=loadmat(Path(path).expanduser(),simplify_cells=True)
                rows.append((SimpleNamespace(**r["master_piahead"]),r["master_sft"]))
            self.data[det]=sorted(rows,key=lambda x:x[0].gps_sec)
            self.segments[det]=science_segments(Path(science_dir).expanduser()/f"Science{det}_{run}.txt")

    def masters(self,det,start,duration,tfft):
        for h,z in self.data[det]:
            lo,hi=FFTing.usable_interval(h.gps_sec,h.tbase)
            if lo+tfft/2<=start+duration+tfft and hi-tfft/2>=start:
                yield h,z



class SyntheticNoiseStore:
    """Independent Gaussian short FFTs (MATLAB white-noise convention).

    No master SFDB or segment files are required. The same detector, GPS,
    TFFT and seed always produce the same noise, even for different bands.
    Overlapping FFTs and different FFT lengths are independent draws, not
    FFTs of a common time-domain realization.
    """
    def __init__(self, seed=0, ampnoise=7.94e-24, sample_rate=4096, normw=1.):
        if (int(seed)!=seed or seed<0 or not np.isfinite(ampnoise) or ampnoise<=0
                or int(sample_rate)!=sample_rate or sample_rate<=0
                or not np.isfinite(normw) or normw<=0):
            raise ValueError("Invalid synthetic noise settings")
        self.seed=int(seed)
        self.ampnoise=float(ampnoise)
        self.sample_rate=int(sample_rate)
        self.normw=float(normw)

    @classmethod
    def from_settings(cls, s):
        return cls(s.get("noise_seed",0),s.get("noise_amp",7.94e-24),
                   s.get("noise_sample_rate",4096),s.get("noise_normw",1.))

    def short_sft(self,det,gps,tfft,band):
        if det not in ("H","L"):
            raise ValueError("Expected H or L")
        n=int(round(tfft*self.sample_rate))
        if n<2 or n%2 or not np.isclose(n,tfft*self.sample_rate,rtol=0,atol=1e-8):
            raise ValueError("TFFT must contain an even integer number of samples")
        if not 0<=band[0]<band[1]<self.sample_rate/2:
            raise ValueError("Synthetic band must lie below Nyquist")
        dt=1/self.sample_rate
        normd=np.sqrt(dt/n)
        full_freqs=np.arange(n//2)/tfft
        i,j,*_=FFTing.get_sft_sps_and_f_inds(*band,len(full_freqs),1/tfft,1,1)
        # Stable across Python processes and independent of call order.
        key=f"{self.seed}:{det}:{float(gps).hex()}:{float(tfft).hex()}:{self.sample_rate}"
        seed=int.from_bytes(hashlib.blake2b(key.encode(),digest_size=16).digest(),"little")
        # SFDB/injection FFTs use strain multiplied by 1e20.
        z,asd=FFTing.sub_whitenoise(n//2,normd,self.normw,self.ampnoise*1e20,
                                    rng=np.random.default_rng(seed),band=slice(i,j))
        return full_freqs[i:j],z,asd,normd*self.normw

    def peakmap_rows(self,det,start,duration,tfft,band,truth,heterodyne):
        rows=[]
        injector=None
        for i in range(int(np.floor(duration/(tfft/2)))+2):
            gps=start+i*tfft/2
            if heterodyne is not None and not fu.complete_sft_mask(gps,start,duration,tfft):
                break
            freqs,z,asd,norm=self.short_sft(det,gps,tfft,band)
            if truth is not None:
                if injector is None:
                    injector=MatlabPBHInjection(truth,start,freqs,band,1/self.sample_rate,det)
                z=z+injector.samples(gps)["sim"]
            if heterodyne is not None:
                z=fu.heterodyne_short_sft(z,heterodyne,gps,1/(band[1]-band[0]))
            power=2*abs(z)**2*norm**2/asd**2
            rows.append((gps,asd,power))
        return rows, freqs if rows else None


def noise_output_path(out, settings):
    mode=settings.get("icwhite",0)
    if mode not in (0,1):
        raise ValueError("icwhite must be 0 or 1")
    return Path(out)/f"white_noise_seed_{settings.get('noise_seed',0)}" if mode else Path(out)


def build_peakmap(store,det,start,duration,tfft,band,*,truth=None,heterodyne=None,science_fraction=1.,psd_method="standard",
                  long_psd_duration=4.,long_psd_blocks=8,long_psd_mode="raw",
                  highpass_stop_hz=None,highpass_pass_hz=None,highpass_kind=None):
    """Method-A peakmap. Include the first SFT beyond the nominal end,
    matching find_start_end_ffts, for the coarse search only. For follow-up
    retain only whole SFTs in the clipped window. Preserve zero FFTs after the first master."""
    if not 0 < science_fraction <= 1:
        raise ValueError("Science coverage must be in (0, 1]")
    if heterodyne is not None:
        # The driver normally supplies the clipped duration. Repeat the
        # guard for direct calls and enforce complete overlapping SFTs.
        requested=duration
        duration=fu.band_limited_duration(heterodyne,duration,tfft,start=start)
        if duration<requested:
            field(f"{det}1 clipped duration",f"{requested:g} -> {duration:g} s")
        fu.validate_heterodyne_window(dict(heterodyne,tstart=start),duration)
    from .psd_options import psd_options, highpass_master
    opts=psd_options(psd_method,long_psd_duration,long_psd_blocks,long_psd_mode)
    for key,value in (("highpass_stop_hz",highpass_stop_hz),("highpass_pass_hz",highpass_pass_hz),("highpass_kind",highpass_kind)):
        if value is not None and value!=opts[key]:
            raise ValueError(f"Unexpected conditioning: {key}")
    synthetic=isinstance(store,SyntheticNoiseStore)
    if psd_method=="long_hp" and (synthetic or tfft not in (.5,1.) or heterodyne is not None or band[0]<60.):
        raise ValueError("Method D injection comparison requires real master SFDBs and coarse TFFT=0.5 or 1 s and a search band at or above 60 Hz")
    if heterodyne is not None:
        field(f"{det}1 heterodyne window",f"{duration:g} s; FFT {tfft:g} s")
        field("Heterodyne band",f"{band[0]:g} - {band[1]:g} Hz")
    else:
        log(f"  Building {det}1 peakmap...")
    if synthetic:
        log("  Generating synthetic short FFTs...")
        rows,freqs=store.peakmap_rows(det,start,duration,tfft,band,truth,heterodyne)
    else:
        rows=[]
        seen=set()
        first=True
        strain_signal=None
        end=start+duration
        for master_ind,(h,z0) in enumerate(store.masters(det,start,duration,tfft),1):
            log(f"  Master FFT {master_ind}: resizing to TFFT={tfft:g} s")
            if tfft>=h.tbase:
                raise ValueError("Only resized short FFTs are supported")
            if first and not np.any(z0):
                log("  Zero master FFT before first usable data -- skipping")
                continue
            first=False
            # Optional: the signal is in the data before the PSD is estimated.
            in_strain=truth is not None and getattr(store,"inject_before_psd",False)
            if in_strain:
                if strain_signal is None:
                    strain_signal=StrainInjection(truth,start,duration+2*tfft,band,h.tsamplu,det)
                    log("  Injecting into the strain, before the PSD estimate")
                z0=strain_signal.add_to_master(z0,h,tfft)
            if psd_method=="long_hp":
                # Condition the master before the IFFT, short windows AND reference PSD.
                z_hp=highpass_master(z0,h.tbase)
                t,f,z,a,p=FFTing.change_fft_length_longpsd(
                    z_hp,h,tfft,*band,L=long_psd_duration,K=long_psd_blocks,
                    mode=long_psd_mode,psd_method="ar")
            else:
                t,f,z,a,p=FFTing.change_FFT_length(z0,h,tfft,*band,psd_method="ar")
            i,j,*_=FFTing.get_sft_sps_and_f_inds(*band,len(f),1/tfft,1,1)
            freqs=f[i:j]
            norm=np.sqrt(h.tsamplu/(tfft/h.tsamplu))*h.normw
            injector=None if truth is None or in_strain else MatlabPBHInjection(
                truth,start,freqs,band,h.tsamplu,det)
            for k,gps in enumerate(t):
                if gps<start or gps in seen:
                    continue
                if heterodyne is not None:
                    if not fu.complete_sft_mask(gps,start,duration,tfft):
                        break
                elif gps>end+tfft/2+1e-7:
                    break
                noise=z[i:j,k]/np.sqrt(2)
                spec=noise
                if injector is not None and np.any(z[:,k]):
                    spec=spec+injector.samples(gps)["sim"]
                if heterodyne is not None and (injector is None or np.any(z[:,k])):
                    spec=fu.heterodyne_short_sft(spec,heterodyne,gps,1/(band[1]-band[0]))
                asd=a[i:j,k]*norm
                power=np.divide(2*abs(spec)**2*norm**2,asd**2,out=np.zeros_like(asd),where=asd>0)
                rows.append((gps,asd,power))
                seen.add(gps)
                if gps>end:
                    break
            if heterodyne is not None:
                if len(t) and t[-1]-start+tfft>duration:
                    break
            elif rows and rows[-1][0]>end:
                break
    if not rows:
        raise NoUsableData("No short SFTs in window")
    gps,asd,power=map(np.asarray,zip(*rows))
    if not np.all(np.diff(gps)>0):
        raise ValueError("Non-monotone SFT times")
    sci=(np.ones(len(gps),bool) if synthetic else
         science_flags(gps,tfft,store.segments[det],1. if heterodyne is not None else science_fraction))
    field("Science coverage required",f"{100*(1. if heterodyne is not None else science_fraction):g}%")
    field("Short FFTs",f"{len(gps):,} ({int(sci.sum()):,} in science)")
    field("FFT GPS range",f"{gps[0]:.3f} - {gps[-1]:.3f}")
    field("FFT frequency bins",f"{freqs[0]:g} - {freqs[-1]:g} Hz ({len(freqs)})")
    finite_power=power[np.isfinite(power)]
    if finite_power.size:
        stdev=np.std(finite_power,ddof=1) if finite_power.size>1 else 0.
        field("Equalized power (R)",f"mean {finite_power.mean():.3g}, median {np.median(finite_power):.3g}, std {stdev:.3g}")
    else:
        field("Equalized power (R)","No finite bins")
    del finite_power
    log("  Selecting local maxima (R > 2.5)...")
    pt,pf,pp,index=pm.make_peakmap_from_spectrogram(gps,freqs,power.T,2.5,include_edges=True)
    field("Peak count",f"{len(pt):,} ({len(pt)/len(gps):.2f} per FFT)")
    if len(pt)<50:
        raise NoUsableData("Fewer than 50 peaks")
    it=np.repeat(np.arange(len(gps)),np.diff(index))
    jf=np.searchsorted(freqs,pf)
    peaks=np.vstack((tc.gps2mjd(pt),pf,pp,np.where(sci[it],1.,1e-20),asd[it,jf]))
    basic=dict(tim=tc.gps2mjd(gps)+tfft/86400, freqs=freqs,index=np.asarray(index)+1,
               allsps=asd,is_science=sci,ntim=len(gps),dfr=1/tfft,tfft=tfft,det=det,
               science_fraction=1. if heterodyne is not None else science_fraction,
               freq_band=np.asarray(band),npeak_fft=np.diff(index),npeaks=len(pt))
    if synthetic:
        basic.update(icwhite=1,noise_seed=store.seed,noise_amp=store.ampnoise,
                     noise_sample_rate=store.sample_rate,noise_normw=store.normw)
    return peaks,basic
