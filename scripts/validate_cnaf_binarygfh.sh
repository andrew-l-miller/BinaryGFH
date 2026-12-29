#!/usr/bin/env bash
# Full production regression, CNAF O4a, all five 71--169 Hz configurations.
# Run in the binarygfh conda environment on a node permitted to do this workload.
# Usage: bash scripts/validate_cnaf_binarygfh.sh {0.5|1|2|3|4} [--plan]
# Resume: OUT=/absolute/path/to/the/previous/work-directory bash scripts/validate_cnaf_binarygfh.sh TFFT
# Overrides: REPO REF SELECT MCR SCI BASE URL START NWINDOWS FU_SOURCES INJ_MC INJ_DMAX NINJ EXPECTED_PYHOUGH H_SFDB L_SFDB SFDB_DATE.
# Uses existing MATLAB executables; never compiles or modifies them.
# The separate pbh_validation_select executable runs selection and converts MAT files.
# No changes to the historical O4ab checkout, scientific source, or Git refs.
set -Eeuo pipefail
umask 077
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
SCRIPT_PATH=$(realpath "${BASH_SOURCE[0]}")
REPO=${REPO:-$(dirname "$(dirname "$SCRIPT_PATH")")}
REF=${REF:-$(dirname "$REPO")/o4-pbh-cw-reference}
export EXPECTED_PYHOUGH=${EXPECTED_PYHOUGH:-0.2.3}
export SCRIPT_PATH
MCR=${MCR:-/opt/exp_software/virgo/matlab_compiler_runtime/R2022b}
SCI=${SCI:-$REF/segments}
BASE=${BASE:-/storage/gpfs_virgo/virgo4/virgo/RomePSS}
URL=${URL:-https://xfer-archive.cr.cnaf.infn.it:8443/virgo4/virgo/RomePSS}
usage() {
    cat <<'EOF'
Usage: bash scripts/validate_cnaf_binarygfh.sh {0.5|1|2|3|4} [--plan]

Argument is TFFT in seconds (not configuration index).
--plan prints the selected defaults and exits without accessing data.
Override START, NWINDOWS, INJ_MC, INJ_DMAX (kpc), NINJ, FU_SOURCES,
SFDB_DATE (YYYYMMDD), H_SFDB, L_SFDB, or OUT through the environment.
Resume using the same argument, overrides and OUT.
EOF
}
if [[ ${1:-} == --help || ${1:-} == -h ]]; then usage; exit 0; fi
if [[ $# -lt 1 || $# -gt 2 || ( $# -eq 2 && $2 != --plan ) ]]; then
    usage >&2; exit 2
fi
# Exact chirp-mass edges from binarygfh.configurations.CONFIGS.
# The older May 24 H/L science overlap is only 8596 seconds.
# Longer windows use a May 27 coincident science segment (25037 s).
# SFDB/header availability is checked independently before starting MATLAB.
case "$1" in
    0.5|.5) TFFT=0.5; DUR=314; MCMIN=0.069312939695989; MCMAX=0.1
        default_start=1368983715; default_windows=10; default_date=20230524; default_mc=0.085; default_dmax=50 ;;
    1) TFFT=1; DUR=577; MCMIN=0.030170209348027; MCMAX=0.069312939695989
        default_start=1368983715; default_windows=10; default_date=20230524; default_mc=0.04; default_dmax=50 ;;
    2) TFFT=2; DUR=2307; MCMIN=0.018546792487250; MCMAX=0.030170209348027
        default_start=1368983715; default_windows=3; default_date=20230524; default_mc=0.024; default_dmax=20 ;;
    3) TFFT=3; DUR=5190; MCMIN=0.013132346371343; MCMAX=0.018546792487250
        default_start=1369205881; default_windows=4; default_date=20230527; default_mc=0.016; default_dmax=10 ;;
    4) TFFT=4; DUR=9226; MCMIN=0.010047321824274; MCMAX=0.013132346371343
        default_start=1369205881; default_windows=2; default_date=20230527; default_mc=0.012; default_dmax=5 ;;
    *) usage >&2; exit 2 ;;
esac
START=${START:-$default_start}
NWINDOWS=${NWINDOWS:-$default_windows}
SFDB_DATE=${SFDB_DATE:-$default_date}
FU_SOURCES=${FU_SOURCES:-2}
INJ_MC=${INJ_MC:-$default_mc}
INJ_DMAX=${INJ_DMAX:-$default_dmax}
NINJ=${NINJ:-2}
RUN=O4a
MINF=71 MAXF=169 FAP=0.001
[[ $START =~ ^[0-9]+$ && $NWINDOWS =~ ^[1-9][0-9]*$ && $FU_SOURCES =~ ^[1-9][0-9]*$ && $NINJ =~ ^[1-9][0-9]*$ && $SFDB_DATE =~ ^[0-9]{8}$ ]] || { echo "Invalid integer/date options"; exit 2; }
Tobs=$((DUR*NWINDOWS))
printf 'TFFT=%s s | duration=%s s | Mc=%s--%s Msun\n' "$TFFT" "$DUR" "$MCMIN" "$MCMAX"
printf 'GPS=%s--%s | windows/detector=%s | SFDB date=%s\n' "$START" "$((START+Tobs))" "$NWINDOWS" "$SFDB_DATE"
printf 'Injection: Mc=%s Msun | dmax=%s kpc | Ninj/PN=%s\n' "$INJ_MC" "$INJ_DMAX" "$NINJ"
if [[ ${2:-} == --plan ]]; then exit 0; fi
OUT=${OUT:-$REPO/work/O4a_TFFT${TFFT}_validation_$(date +%Y%m%d_%H%M%S)}
[[ $OUT = /* ]] || { echo "OUT must be an absolute path"; exit 2; }
[[ -d $REPO/src/binarygfh && -d $REF/codes && -d $MCR ]] || { echo "Check REPO, REF and MCR"; exit 2; }
# MATLAB CNAF follow-up and injections resolve this archive root internally.
[[ $BASE = /storage/gpfs_virgo/virgo4/virgo/RomePSS ]] || { echo "BASE must match MATLAB CNAF archive root"; exit 2; }
command -v python >/dev/null
export BEARER_TOKEN_FILE="${BEARER_TOKEN_FILE:-$HOME/maiproxy.jwt}"
[[ -s $BEARER_TOKEN_FILE && -x $HOME/gfal_with_token.sh ]] || { echo "Missing GFAL wrapper or token"; exit 2; }
export PYTHONPATH="$REPO/src:${PYTHONPATH:-}"
cd "$REPO"
# Do not mistake an installed, earlier BinaryGFH wheel for the validated checkout.
python - <<'PY'
import os
import binarygfh, pyhough, gwosc_cw
from importlib.metadata import version
from pathlib import Path
print("BinaryGFH source:", binarygfh.__file__)
for name in ("binarygfh", "pyhough", "gwosc-cw"):
    print(name, version(name))
if version("pyhough") != os.environ["EXPECTED_PYHOUGH"]:
    raise RuntimeError(f"Install pyhough=={os.environ['EXPECTED_PYHOUGH']} before validation")
from binarygfh import SearchConfig
import inspect
from binarygfh import compare_production as c
s=inspect.getsource(c.compare_files)
assert 'np.abs(p[3])' in s and 'np.abs(pc[3])' in s, "Use CNAF-validated BinaryGFH comparison code"
PY
for det in H L; do
    [[ -s "$SCI/Science${det}_O4a.txt" ]] || { echo "Missing science file for $det"; exit 2; }
done
mkdir -p "$OUT"/{logs,done,matlab_coarse,matlab_coin,matlab_sources_CR5,matlab_sources_CR1,matlab_fu_CR1,matlab_inj/PN0,matlab_inj/PN3.5,H,L,python}
# Guard against concurrent execution in the same run directory.
exec 9>"$OUT/.lock"
flock -n 9 || { echo "Another validation process is using $OUT"; exit 2; }
trap 'rc=$?; echo "VALIDATION STOPPED (exit $rc). See $OUT/logs; resume with OUT=$OUT bash $SCRIPT_PATH $TFFT (same overrides)"; exit "$rc"' ERR

# Reuse existing MATLAB executables. Fail immediately if any are missing.
COARSE="$REF/codes/search_codes/compiler/pbh_search_pm_gfh_v3/for_testing/run_pbh_search_pm_gfh_v3.sh"
COIN="$REF/codes/search_codes/compiler/pbh_search_do_coincidences_v2/for_testing/run_pbh_search_do_coincidences_v2.sh"
FU="$REF/codes/search_codes/compiler/pbh_search_follow_up_v2/for_testing/run_pbh_search_follow_up_v2.sh"
INJECT="$REF/codes/inject/compiler/pbh_inject_v3_V_calc_fu/for_testing/run_pbh_inject_v3_V_calc_fu.sh"
SELECT=${SELECT:-$REF/analyze/compiler/pbh_validation_select/for_testing/run_pbh_validation_select.sh}
binaries=()
for wrapper in "$COARSE" "$COIN" "$FU" "$INJECT" "$SELECT"; do
    name=${wrapper##*/run_}
    exe="$(dirname "$wrapper")/${name%.sh}"
    [[ -x $wrapper && -x $exe ]] || {
        echo "Existing MATLAB executable or wrapper missing: $exe / $wrapper"
        exit 2
    }
    binaries+=("$wrapper" "$exe")
done
# Record the binaries actually used, and verify them when resuming.
if [[ -f "$OUT/compiled.sha256" ]]; then
    sha256sum -c "$OUT/compiled.sha256"
    sha256sum "${binaries[@]}" | cmp -s - "$OUT/compiled.sha256" || {
        echo "Executable set changed: use a fresh OUT directory"; exit 2;
    }
else
    sha256sum "${binaries[@]}" > "$OUT/compiled.sha256"
fi
echo "Using existing MATLAB executables (no compilation)."

# Use existing SFDBs directly (symlinks, never copy multi-GB files).
# Retain the exact proven May 24 pair. Discover the May 27 files by date
# only when unique; otherwise require the user to provide the paths explicitly.
if [[ $SFDB_DATE == 20230524 ]]; then
    H_SFDB=${H_SFDB:-$BASE/H/sfdb/O4/C00/CLEAN_AR/2048/H1:GDS-CALIB_STRAIN_CLEAN_AR_20230524_161135.SFDB09}
    L_SFDB=${L_SFDB:-$BASE/L/sfdb/O4/C00/CLEAN_AR/2048/L1:GDS-CALIB_STRAIN_CLEAN_AR_20230524_143852.SFDB09}
fi
find_sfdb() (
    shopt -s nullglob
    local det=$1
    local files=("$BASE/$det/sfdb/O4/C00/CLEAN_AR/2048/"*"_${SFDB_DATE}_"*.SFDB09)
    if (( ${#files[@]} != 1 )); then
        printf '%s: expected exactly one SFDB for %s, found %s; set %s_SFDB explicitly.\n' "$det" "$SFDB_DATE" "${#files[@]}" "$det" >&2
        printf '%s\n' "${files[@]}" >&2
        exit 2
    fi
    printf '%s\n' "${files[0]}"
)
if [[ -z ${H_SFDB:-} ]]; then H_SFDB=$(find_sfdb H); fi
if [[ -z ${L_SFDB:-} ]]; then L_SFDB=$(find_sfdb L); fi
for det in H L; do
    if [[ $det = H ]]; then f=$H_SFDB; else f=$L_SFDB; fi
    [[ -r $f && -s $f ]] || { echo "SFDB unavailable: $f"; exit 2; }
    [[ $(readlink -f "$f") = "$(readlink -f "$BASE/$det/sfdb/O4/C00/CLEAN_AR/2048")/"* ]] || {
        echo "SFDB must be in MATLAB's CNAF $det archive: $f"; exit 2;
    }
    link="$OUT/$det/$(basename "$f")"
    if [[ -e $link || -L $link ]]; then
        [[ $(readlink -f "$link") = $(readlink -f "$f") ]] || { echo "Unexpected SFDB link: $link"; exit 2; }
    else
        ln -s "$f" "$link"
    fi
done
# For MATLAB CNAF mode science files and GFAL wrapper must be in the working dir.
for d in matlab_coarse matlab_coin matlab_fu_CR1 matlab_inj/PN0 matlab_inj/PN3.5; do
    ln -sfn "$SCI/ScienceH_O4a.txt" "$OUT/$d/"
    ln -sfn "$SCI/ScienceL_O4a.txt" "$OUT/$d/"
    ln -sfn "$HOME/gfal_with_token.sh" "$OUT/$d/gfal_with_token.sh"
    ln -sfn "$BEARER_TOKEN_FILE" "$OUT/$d/maiproxy.jwt"
done
# Each run gets its own RomePSS-relative destination. Never use historical output.
REMOTE=${REMOTE:-andrew/PBH/O4a/matlab_python_pilot/$(basename "$OUT")/}
[[ $REMOTE = andrew/PBH/O4a/matlab_python_pilot/*/ && $REMOTE != *..* ]] || { echo "Unsafe REMOTE"; exit 2; }

export REPO REF OUT SCI START NWINDOWS DUR TFFT MINF MAXF MCMIN MCMAX FAP FU_SOURCES NINJ INJ_MC INJ_DMAX H_SFDB L_SFDB REMOTE
# Configuration and provenance must match when resuming an existing directory.
python - <<'PY'
import os, json, subprocess, hashlib
from pathlib import Path
from importlib.metadata import version
from binarygfh import SearchConfig
e=os.environ; out=Path(e["OUT"])
cfg=SearchConfig(float(e["MINF"]),float(e["MAXF"]),float(e["TFFT"]),int(e["DUR"]),
                 float(e["MCMIN"]),float(e["MCMAX"]),"O4a",float(e["FAP"]),.5,1.)
assert cfg.Mcmin < float(e["INJ_MC"]) < cfg.Mcmax and float(e["INJ_DMAX"])>0
starts=[int(e["START"])+i*int(e["DUR"]) for i in range(int(e["NWINDOWS"]))]
settings={"config":dict(minf=cfg.minf,maxf=cfg.maxf,TFFT=cfg.TFFT,dur=cfg.dur,
                        Mcmin=cfg.Mcmin,Mcmax=cfg.Mcmax,run="O4a",fap=cfg.fap,
                        ref_perc_time=.5,science_fraction=1.),
    "sfdb_dirs":{d:str(out/d) for d in ("H","L")},"science_dir":e["SCI"],
    "output":str(out/"python"),"starts":starts,"search_batches":1,
    "save_pm_hm_flag":True,"CR_thr":5,"icwhite":0,"storage":"filesystem",
    "followup_science_weights":e.get("FU_SCIENCE_WEIGHTS","0")=="1"}
# Default to historical MATLAB references. Set FU_SCIENCE_WEIGHTS=1 only
# with independently recompiled science-weighted MATLAB executables.
def rev(repo):
    return subprocess.check_output(["git","-C",repo,"rev-parse","HEAD"],text=True).strip()
def diff(repo):
    return subprocess.check_output(["git","-C",repo,"diff","HEAD","--","src","codes","analyze"],text=True)
manifest={"settings":settings,
          "validation_script_sha256":hashlib.sha256(Path(e["SCRIPT_PATH"]).read_bytes()).hexdigest(),"binarygfh_commit":rev(e["REPO"]),"matlab_commit":rev(e["REF"]),
          "binarygfh_source_diff":hashlib.sha256(diff(e["REPO"]).encode()).hexdigest(),
          "matlab_source_diff":hashlib.sha256(diff(e["REF"]).encode()).hexdigest(),
          "dependencies":{x:version(x) for x in ("binarygfh","pyhough","gwosc-cw","numpy","scipy","numba")},
          "science_sha256":{d:hashlib.sha256((Path(e["SCI"])/f"Science{d}_O4a.txt").read_bytes()).hexdigest() for d in ("H","L")},
          "sfdb":{d:{"path":e[d+"_SFDB"],"size":Path(e[d+"_SFDB"]).stat().st_size,
                    "mtime_ns":Path(e[d+"_SFDB"]).stat().st_mtime_ns} for d in ("H","L")},
          "FU_SOURCES":int(e["FU_SOURCES"]),"NINJ":int(e["NINJ"]),
          "INJ_MC":float(e["INJ_MC"]),"INJ_DMAX":float(e["INJ_DMAX"]),"remote":e["REMOTE"]}
p=out/"manifest.json"
if p.exists() and json.loads(p.read_text())!=manifest:
    raise RuntimeError("Run provenance/config changed; use a fresh OUT directory")
p.write_text(json.dumps(manifest,indent=2)+"\n")
(out/"settings.json").write_text(json.dumps(settings,indent=2)+"\n")
(out/"tag.txt").write_text(cfg.tag+"\n")
(out/"starts.txt").write_text("\n".join(map(str,starts))+"\n")
print("Configuration:",cfg.tag,"GPS:",starts[0],"to",starts[-1],"work:",out)
PY
TAG=$(cat "$OUT/tag.txt")
SETTINGS="$OUT/settings.json"
export TAG SETTINGS
echo "Output: $OUT"
echo "Remote MATLAB outputs: $URL/$REMOTE"
printf 'Resume: OUT=%q bash %q %q (same overrides)\n' "$OUT" "$SCRIPT_PATH" "$TFFT"

# A stage is marked done only when its command AND in-stage checks return zero.
# Deleting a marker reruns that stage; incomplete output is never overwritten.
step() {
    local label=$1; shift
    if [[ -f "$OUT/done/$label" ]]; then
        printf '\n==== %s: already finished ====\n' "$label"
        return
    fi
    printf '\n==== %s ====\n' "$label"
    { time "$@"; } 2>&1 | tee "$OUT/logs/$label.log"
    touch "$OUT/done/$label"
}
require_file() { [[ -s $1 ]] || { echo "Expected output missing: $1"; return 1; }; }

# Preflight: check nominal science and header coverage for all requested windows.
# The actual coarse comparison checks the data, not just the header coverage.
preflight() {
    python - <<'PY'
import os,json,numpy as np
from binarygfh.data import SFDBStore
from binarygfh.injection_times import master_coverage
s=json.load(open(os.environ["SETTINGS"]))
store=SFDBStore(s["sfdb_dirs"],s["science_dir"],"O4a")
dur=s["config"]["dur"]; tfft=s["config"]["TFFT"]
for d in ("H","L"):
    for t in s["starts"]:
        for name,spans,end in [("science",store.segments[d],t+dur),
                               ("SFDB header",master_coverage(store,d),t+dur+tfft/2)]:
            if not np.any((spans[:,0]<=t)&(spans[:,1]>=end)):
                raise RuntimeError(f"{d}: {name} does not cover {t}--{end}; choose START/NWINDOWS or set H_SFDB/L_SFDB (and SFDB_DATE)")
print("PASS: nominal science and SFDB header coverage")
PY
}
step preflight preflight

# Verify ALL expected coarse files, recover local copies from remote when needed.
matlab_coarse() (
    det=$1
    cd "$OUT/matlab_coarse"
    "$COARSE" "$MCR" "$MINF" "$MAXF" "$DUR" "$TFFT" "$MCMIN" "$MCMAX" \
        "$START" "$Tobs" "$det" "$RUN" "${REMOTE}coarse/" cnaf gfh_nonuni \
        .5 0 gfh_nonuni "$FAP" 1 1 1 1 "$OUT/$det/" "$SCI/"
    while read -r gps; do
        for kind in pm hm cand; do
            name="${det}_${kind}_${TAG}_${gps}_.mat"
            remote="$BASE/${REMOTE}coarse/$kind/config_$TAG/$name"
            if [[ ! -s $name && -s $remote ]]; then cp -n "$remote" "$name"; fi
            require_file "$name"
        done
    done < "$OUT/starts.txt"
)
python_coarse() {
    python -m binarygfh coarse "$SETTINGS" --det "$1"
    local gps kind
    while read -r gps; do
        for kind in cand pm hm; do
            require_file "$OUT/python/$kind/config_$TAG/${1}_${kind}_${TAG}_${gps}_.mat"
        done
    done < "$OUT/starts.txt"
}
compare_coarse() {
    local det=$1 gps stem
    while read -r gps; do
        stem="${TAG}_${gps}_"
        echo "---- $det GPS $gps ----"
        python -m binarygfh.compare_production coarse-products \
            "$OUT/python/pm/config_$TAG/${det}_pm_${stem}.mat" \
            "$OUT/python/hm/config_$TAG/${det}_hm_${stem}.mat" \
            --matlab-pm "$OUT/matlab_coarse/${det}_pm_${stem}.mat" \
            --matlab-hm "$OUT/matlab_coarse/${det}_hm_${stem}.mat"
        # Also verify each actual coincidence input with its own saved Hough result.
        python - "$OUT" "$TAG" "$det" "$gps" <<'PY'
import sys
from pathlib import Path
from scipy.io import loadmat
from binarygfh.compare_production import check
out,tag,d,gps=sys.argv[1:]; out=Path(out)
for label,root in [("MATLAB",out/"matlab_coarse"),("Python",out/"python")]:
    a=[]
    for kind in ("cand","hm"):
        f=f"{d}_{kind}_{tag}_{gps}_.mat"
        path=root/f if label=="MATLAB" else root/kind/f"config_{tag}"/f
        a.append(loadmat(path,variable_names=["cand2"],simplify_cells=True)["cand2"])
    check(label+" saved candidate/HM identity",*a,exact=True)
PY
    done < "$OUT/starts.txt"
}
for det in H L; do
    step "matlab_coarse_$det" matlab_coarse "$det"
    step "python_coarse_$det" python_coarse "$det"
    step "compare_coarse_$det" compare_coarse "$det"
done

# MATLAB coincidence driver discovers files at RomePSS, not in the local CWD.
stage_candidates() (
    cd "$OUT/matlab_coin"
    for det in H L; do
        while read -r gps; do
            name="${det}_cand_${TAG}_${gps}_.mat"
            src="$OUT/matlab_coarse/$name"
            rel="${REMOTE}coarse/cand/config_$TAG/$name"
            if [[ ! -s "$BASE/$rel" ]]; then
                ./gfal_with_token.sh gfal-copy -p "$src" "$URL/$rel"
            fi
            cmp -s "$src" "$BASE/$rel" || { echo "Staged candidate differs: $rel"; return 1; }
        done < "$OUT/starts.txt"
    done
)
step stage_candidates stage_candidates
LAST=$((START+DUR*(NWINDOWS-1)))
COINNAME="COIN_${TAG}_${START}_${LAST}_lag_0_.mat"
export COINNAME
matlab_coin() (
    cd "$OUT/matlab_coin"
    if [[ ! -s $COINNAME ]]; then
        "$COIN" "$MCR" "$MINF" "$MAXF" "$DUR" "$TFFT" "$MCMIN" "$MCMAX" \
            "$RUN" "${REMOTE}coarse/" cnaf 0 cand
    fi
    if [[ ! -s $COINNAME && -s "$BASE/${REMOTE}coarse/coin/zero_lag/$COINNAME" ]]; then
        cp -n "$BASE/${REMOTE}coarse/coin/zero_lag/$COINNAME" .
    fi
    require_file "$COINNAME"
)
python_coin() {
    if [[ ! -s "$OUT/python/coin/$COINNAME" ]]; then
        python -m binarygfh coinc "$SETTINGS" --lag 0
    fi
    require_file "$OUT/python/coin/$COINNAME"
}
step matlab_coin matlab_coin
step python_coin python_coin

# The precompiled validation helper converts the original MATLAB COIN file
# and runs the actual MATLAB selector at CR=5 and CR=1.
matlab_select() (
    cd "$OUT/matlab_coin"
    "$SELECT" "$MCR" "$OUT" "$COINNAME"
    require_file "$OUT/matlab_coin/comparison_v7.mat"
    for thr in 5 1; do
        require_file "$OUT/matlab_sources_CR$thr/comparison_CR$thr.mat"
        require_file "$OUT/matlab_sources_CR$thr/O4a_SUMMARY_fu_cands_CRthr_$thr.mat"
    done
)
step matlab_select matlab_select
step compare_coin python -m binarygfh.compare_production coin "$OUT/python/coin/$COINNAME" "$OUT/matlab_coin/comparison_v7.mat"

python_select() {
    python - <<'PY'
import os
from pathlib import Path
from binarygfh import pbh_search_get_sig_coin_cands_v2
out=Path(os.environ["OUT"])
for thr in (5,1):
    target=out/"python"/f"sources_CR{thr}"
    if not (target/f"O4a_SUMMARY_fu_cands_CRthr_{thr}.mat").exists():
        pbh_search_get_sig_coin_cands_v2(out/"python/coin",target,fap=.01,CR_thr_imposed=thr,line_bands=None,lag=0)
PY
}
step python_select python_select
for thr in 5 1; do
    step "compare_select_CR$thr" python -m binarygfh.compare_production select \
        "$OUT/python/sources_CR$thr/O4a_SUMMARY_fu_cands_CRthr_$thr.mat" \
        "$OUT/matlab_sources_CR$thr/comparison_CR$thr.mat"
done

# Only test first two sources by default, as for the successful 0.5-s pilot.
# A completely empty list is NOT a meaningful follow-up test.
prepare_fu() {
    python - <<'PY'
import os,json
from pathlib import Path
from scipy.io import loadmat
from binarygfh.data import as_list
e=os.environ; out=Path(e["OUT"]); s=json.load(open(e["SETTINGS"]))
source=out/"python/sources_CR1/O4a_SUMMARY_fu_cands_CRthr_1.mat"
n=len(as_list(loadmat(source,simplify_cells=True)["sours_L"]))
if n==0: raise RuntimeError("No CR>=1 sources; try more windows or another GPS start")
n=min(n,int(e["FU_SOURCES"]))
s.update(source_file=str(source),output=str(out/"python/followup_CR1"),Nsours_per_batch=n,tfft_up_factor=2,uncert_flag=True)
(out/"settings_fu_CR1.json").write_text(json.dumps(s,indent=2)+"\n")
(out/"fu_count.txt").write_text(str(n)+"\n")
print("Follow-up sources:",n,"paired trials:",9*n)
PY
}
step prepare_fu prepare_fu
NFU=$(cat "$OUT/fu_count.txt")
FUNAME=$(printf 'FU_SUMMARY_O4a_SUMMARY_fu_cands_CRthr_1_batch_0001_sources_00001_%05d.mat' "$NFU")
matlab_fu() (
    cd "$OUT/matlab_fu_CR1"
    if [[ ! -s $FUNAME ]]; then
        "$FU" "$MCR" "$OUT/matlab_sources_CR1/O4a_SUMMARY_fu_cands_CRthr_1.mat" \
            "${REMOTE}followup_CR1/" "$RUN" het cnaf 2 1 1 "$NFU"
    fi
    require_file "$FUNAME"
)
python_fu() {
    if [[ ! -s "$OUT/python/followup_CR1/fu/$FUNAME" ]]; then
        python -m binarygfh followup "$OUT/settings_fu_CR1.json" --batch 1
    fi
    require_file "$OUT/python/followup_CR1/fu/$FUNAME"
}
step matlab_fu matlab_fu
step python_fu python_fu
step compare_fu python -m binarygfh.compare_production followup "$OUT/python/followup_CR1/fu/$FUNAME" "$OUT/matlab_fu_CR1/$FUNAME"

# Matched PN physical injection runs: same deterministic population draws in MATLAB,
# Python consumes the saved truth, not independent random-number streams.
matlab_injection() (
    pn=$1
    cd "$OUT/matlab_inj/PN$pn"
    shopt -s nullglob
    files=(Vmc_FU_*.mat)
    if (( ${#files[@]}==0 )); then
        "$INJECT" "$MCR" "$MINF" "$MAXF" "$DUR" "$TFFT" "$MCMIN" "$MCMAX" \
            "$INJ_DMAX" "$START" "$DUR" two "$RUN" "${REMOTE}injection_test/PN$pn/" \
            cnaf gfh_nonuni .5 0 "$NINJ" 1 5 3 0 "$INJ_MC" "$pn" 1
        files=(Vmc_FU_*.mat)
    fi
    [[ ${#files[@]} == 1 ]] || { echo "Expected exactly one MATLAB volume result for PN$pn"; return 1; }
    require_file "${files[0]}"
    target="$OUT/injection_equivalence/pn_q1/PN$pn/matlab/injection_reference.mat"
    mkdir -p "$(dirname "$target")"
    if [[ ! -e $target ]]; then cp -n "${files[0]}" "$target"; fi
    cmp -s "${files[0]}" "$target"
)
for pn in 0 3.5; do step "matlab_injection_PN$pn" matlab_injection "$pn"; done
python_injections() {
    local result="$OUT/python/injection_equivalence"
    # The existing validator refuses overwriting products. Archive any partial
    # previous Python attempt before repeating, keeping all earlier results.
    if [[ -d $result ]]; then mv "$result" "$result.previous.$(date +%s)"; fi
    python -m binarygfh.validate_pn production --q 1 --settings "$SETTINGS" \
        --reference-dir "$OUT/injection_equivalence" --output-dir "$result"
    # A numerical match of zero recoveries is insufficient to validate injection FU.
    python - <<'PY'
import os,numpy as np
from pathlib import Path
from scipy.io import loadmat
out=Path(os.environ["OUT"])
for pn in ("0","3.5"):
    r=loadmat(out/"python/injection_equivalence"/"pn_q1"/f"PN{pn}"/"injection_result.mat",simplify_cells=True)
    assert int(r["num_valid"])==int(os.environ["NINJ"]), f"PN{pn}: not all injections valid"
    assert np.any(r["recovered"]), f"PN{pn}: no recovered injection; use a stronger catalogue"
    assert np.any(np.asarray(r["recovered"],bool)&np.asarray(r["passed_fu"],bool)), f"PN{pn}: no post-FU recovery; positive branch not exercised"
    print(f"PASS PN{pn}: injection follow-up exercised with surviving signal")
PY
}
step paired_pn_injections python_injections
# Keep a compact report and full logs, no Git changes.
{
    echo "STRICT CNAF PRODUCTION VALIDATION: PASS"
    echo "Config: $TAG; $NWINDOWS windows per detector; GPS $START--$LAST"
    echo "Follow-up: $NFU sources, $((9*NFU)) paired trials"
    echo "Injections: $NINJ per PN order (0,3.5), Mc=$INJ_MC Msun, dmax=$INJ_DMAX kpc, q=1"
    echo "Validated: coarse, zero-lag coincidences, selection CR5/CR1, follow-up, paired PN injection/volume"
    echo "See manifest.json and logs/ for provenance, comparisons and elapsed times."
} | tee "$OUT/VALIDATION_RESULT.txt"

