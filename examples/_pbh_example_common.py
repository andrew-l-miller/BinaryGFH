"""Settings and the five configurations shared by the PBH examples."""
import argparse
from dataclasses import replace
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

from binarygfh.configurations import CONFIGS
INJECTED_MC = (.012, .015, .024, .045, .098)
DEFAULT_SETTINGS = ROOT / "configs/O4a/coarse.json"


def repo_path(path):
    p = Path(path).expanduser()
    return p if p.is_absolute() else ROOT / p


def settings_for(settings=DEFAULT_SETTINGS, config_ind=None, output=None, *, icwhite=None):
    """Use the settings' run, band and FAP; optionally select MATLAB's grid."""
    from binarygfh import SearchConfig
    from binarygfh.data import noise_output_path
    s = json.loads(repo_path(settings).read_text())
    cfg = SearchConfig(**s["config"])
    if config_ind is not None:
        if not 1 <= config_ind <= len(CONFIGS):
            raise ValueError("config_ind must be 1--5")
        if (cfg.minf, cfg.maxf) != (71, 169):
            raise ValueError("The five MATLAB configurations are for 71--169 Hz")
        dur, tfft, mcmin, mcmax = CONFIGS[config_ind-1]
        cfg = replace(cfg, dur=dur, TFFT=tfft, Mcmin=mcmin, Mcmax=mcmax)
    if icwhite is not None:
        s["icwhite"] = icwhite
    return s, cfg, noise_output_path(repo_path(output if output is not None else s["output"]), s)


def make_store(s, run, detectors=("H", "L")):
    from binarygfh.data import SFDBStore, FixtureStore, SyntheticNoiseStore
    if s.get("icwhite",0):
        return SyntheticNoiseStore.from_settings(s)
    science_dir = repo_path(s["science_dir"])
    if "masters" in s:
        files = {d: [repo_path(p) for p in s["masters"][d]] for d in detectors}
        return FixtureStore(files, science_dir, run)
    directories = {d: repo_path(s["sfdb_dirs"][d]) for d in detectors}
    return SFDBStore(directories, science_dir, run)


def print_config(cfg):
    print(f"{cfg.run} | {cfg.minf:g}--{cfg.maxf:g} Hz | "
          f"duration={cfg.dur:g} s | TFFT={cfg.TFFT:g} s | "
          f"Mc={cfg.Mcmin:.8g}--{cfg.Mcmax:.8g} Msun | FAP={cfg.fap:g}")


def common_parser(description, *, config=False, default_config=5, positional_noise=False):
    p = argparse.ArgumentParser(description=description)
    if config:
        p.add_argument("config_ind", nargs="?", type=int, choices=range(1, 6),
                       default=default_config, help="MATLAB configuration index 1--5")
    if not positional_noise:
        p.add_argument("--icwhite", type=int, choices=(0,1), help="0: real SFDB; 1: Gaussian white noise")
    p.add_argument("--settings", default=str(DEFAULT_SETTINGS))
    p.add_argument("--output", help="Override the output root in settings")
    p.add_argument("--no-save", action="store_true",
                   help="Run all calculations without writing new output files")
    return p


def example_start(s, start=None):
    if start is not None:
        return float(start)
    starts = s.get("starts", [])
    if not starts:
        raise ValueError("Set starts in the JSON settings or supply --start")
    return float(starts[0])
