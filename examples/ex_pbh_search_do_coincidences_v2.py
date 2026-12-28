"""Example for the H1--L1 production coincidence driver."""
if __package__:
    from ._pbh_example_common import DEFAULT_SETTINGS, common_parser, settings_for
else:
    from _pbh_example_common import DEFAULT_SETTINGS, common_parser, settings_for


def ex_pbh_search_do_coincidences_v2(config_ind=5, *, settings=DEFAULT_SETTINGS,
                                      output=None, icwhite=None, lag=0, distance=3., save_output=True):
    from binarygfh import pbh_search_do_coincidences_v2
    _, cfg, out = settings_for(settings, config_ind, output, icwhite=icwhite)
    path, pairs = pbh_search_do_coincidences_v2(cfg, out/"cand", out/"coin" if save_output else None,
                                                lag=lag, distance=distance)
    return path, pairs


if __name__ == "__main__":
    p = common_parser(__doc__, config=True)
    p.add_argument("--lag", type=int, default=0)
    p.add_argument("--distance", type=float, default=3.)
    a = p.parse_args()
    ex_pbh_search_do_coincidences_v2(a.config_ind, settings=a.settings,
                                    output=a.output, icwhite=a.icwhite, lag=a.lag, distance=a.distance, save_output=not a.no_save)
