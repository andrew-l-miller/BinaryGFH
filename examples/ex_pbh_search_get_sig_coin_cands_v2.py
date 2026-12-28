"""Example for selecting coincident candidates for follow-up."""
if __package__:
    from ._pbh_example_common import DEFAULT_SETTINGS, common_parser, repo_path, settings_for
else:
    from _pbh_example_common import DEFAULT_SETTINGS, common_parser, repo_path, settings_for


def ex_pbh_search_get_sig_coin_cands_v2(*, settings=DEFAULT_SETTINGS, output=None,
                                        icwhite=None, coin_dir=None, CR_thr=None, fap=.01, save_output=True):
    from binarygfh import pbh_search_get_sig_coin_cands_v2
    s, _, out = settings_for(settings, output=output, icwhite=icwhite)
    coin_dir = repo_path(coin_dir) if coin_dir else out/"coin"
    # A foreground example must not mix time slides into the source list.
    if any(not p.name.endswith("_lag_0_.mat") for p in coin_dir.glob("COIN_*.mat")):
        raise ValueError("Use a separate zero-lag coin directory for foreground follow-up")
    threshold = s.get("CR_thr", 5.) if CR_thr is None else CR_thr
    path, result = pbh_search_get_sig_coin_cands_v2(coin_dir, out/"sources" if save_output else None,
        fap=fap, CR_thr_imposed=threshold, line_bands=s.get("line_bands"))
    return path, result


if __name__ == "__main__":
    p = common_parser(__doc__)
    p.add_argument("--coin-dir")
    p.add_argument("--cr-thr", type=float)
    p.add_argument("--fap", type=float, default=.01)
    a = p.parse_args()
    ex_pbh_search_get_sig_coin_cands_v2(settings=a.settings, output=a.output,
        icwhite=a.icwhite, coin_dir=a.coin_dir, CR_thr=a.cr_thr, fap=a.fap, save_output=not a.no_save)
