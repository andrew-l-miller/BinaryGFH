"""File-based H1/L1 coincidence stage."""
from pathlib import Path
from .progress import log, banner, field, path_text, config_summary
from pyhough.pbh_coincidences import match_candidate_files, run_directory
from .storage import backend,list_files,materialize,copy_file,file_exists

def pbh_search_do_coincidences_v2(config,cand_root,outdir,*,lag=0,distance=3):
    directory=Path(cand_root)/f"config_{config.tag}"
    if backend(directory) or (outdir is not None and backend(outdir)):
        import tempfile,shutil
        with tempfile.TemporaryDirectory(prefix="pbh_coinc_") as d:
            local=Path(d)/"cand"/directory.name
            local.mkdir(parents=True)
            for path in list_files(directory,"[HL]_cand_*.mat"):
                shutil.copyfile(materialize(path),local/path.name)
            result,coins=_run(config,local,Path(d)/"coin" if outdir is not None else None,lag,distance,
                              remote_out=Path(outdir) if outdir is not None else None)
            return result,coins
    return _run(config,directory,outdir,lag,distance)


def _run(config,directory,outdir,lag,distance,remote_out=None):
    cand_root=directory.parent
    banner("PBH H1-L1 COINCIDENCES")
    config_summary(config)
    field("Coincidence radius",f"{distance:g} bins")
    field("Time lag",f"{lag} peakmaps")
    field("Candidate root",path_text(cand_root))
    field("Candidate files (L1)",sum(1 for _ in directory.glob("L_cand_*.mat")))
    field("Candidate files (H1)",sum(1 for _ in directory.glob("H_cand_*.mat")))
    field("Output directory",path_text(outdir))
    pairs=match_candidate_files(directory,config.dur,lag)
    if not pairs:
        log("No H/L candidate-file pairs available; no COIN file written.")
        return None,[]
    output=(Path(outdir)/f"COIN_{config.tag}_{pairs[0][0]:010.0f}_{pairs[-1][0]:010.0f}_lag_{lag}_.mat"
            if outdir is not None else None)
    target=remote_out/output.name if remote_out is not None and output is not None else output
    if target is not None and file_exists(target):
        raise FileExistsError(target)
    coins=run_directory(directory,output,config.dur,lag,distance)
    if coins and remote_out is not None:
        copy_file(output,target)
    return (target if coins else None),coins
