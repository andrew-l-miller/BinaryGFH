"""Python counterpart of ex_pbh_search_follow_up_v2.m: first source by default."""
if __package__:
    from ._pbh_example_common import DEFAULT_SETTINGS, common_parser, make_store, repo_path, settings_for
else:
    from _pbh_example_common import DEFAULT_SETTINGS, common_parser, make_store, repo_path, settings_for


def ex_pbh_search_follow_up_v2(*, settings=DEFAULT_SETTINGS, output=None,
        icwhite=None, source_file=None, tfft_up_factor=2., uncert_flag=True,
        batch_ind=1, Nsours_per_batch=1, save_output=True):
    from binarygfh import pbh_search_follow_up_v2
    s, cfg, out = settings_for(settings, output=output, icwhite=icwhite)
    if source_file is None:
        default_source = out/"sources"/f"{cfg.run}_SUMMARY_fu_cands_CRthr_{s.get('CR_thr', 5.):g}.mat"
        source_file = s.get("source_file", default_source) if output is None and not s.get("icwhite",0) else default_source
    source_file = repo_path(source_file)
    if not source_file.is_file():
        raise FileNotFoundError(source_file)
    result = pbh_search_follow_up_v2(source_file, out/"fu" if save_output else None, make_store(s, cfg.run),
         tfft_up_factor=tfft_up_factor, uncert_flag=uncert_flag,
         batch_ind=batch_ind, Nsours_per_batch=Nsours_per_batch)
    return result


if __name__ == "__main__":
    p = common_parser(__doc__)
    p.add_argument("--source-file")
    p.add_argument("--factor", type=float, default=2.)
    p.add_argument("--batch", type=int, default=1)
    p.add_argument("--sources-per-batch", type=int, default=1)
    p.add_argument("--no-uncertainty", action="store_true")
    a = p.parse_args()
    ex_pbh_search_follow_up_v2(settings=a.settings, output=a.output,
        icwhite=a.icwhite, source_file=a.source_file, tfft_up_factor=a.factor,
        uncert_flag=not a.no_uncertainty, batch_ind=a.batch,
        Nsours_per_batch=a.sources_per_batch, save_output=not a.no_save)
