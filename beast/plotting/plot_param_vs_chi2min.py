#!/usr/bin/env python
"""
Plot the chi2min versus the fit parametrs
Used to explore where the bad (and good) fits are located
"""
import matplotlib.pyplot as plt
from astropy.table import Table
from matplotlib.colors import LogNorm

# local imports
from beast.plotting.beastplotlib import initialize_parser, plot_generic, set_params

__all__ = ["make_param_vs_chi2min_plots"]


def make_param_vs_chi2min_plots(stats, suffix="Exp", figsize=(20, 10)):
    """Makes a set of 6 diagnostic 2D histograms for BEAST output.

    Parameters
    ----------
    stats : astropy Table
        stats table from BEAST run
    suffix : str, optional
        Column type ('Exp', 'Best', 'p16', 'p50', 'p84').
        Defaults to 'Exp'.
    figsize : tuple of ints, optional
        Size of figure to return in inches (width, height).
        Defaults to (10, 5.5).

    Returns
    -------
    fig : matplotlib figure object
        Figure with diagnostic plots
    """

    base_cnames = ["Av", "logA", "M_ini", "Rv", "f_A", "Z"]
    base_cnames = [
        name for name in base_cnames if "{}_{}".format(name, suffix) in stats.colnames
    ]
    cnames = ["{}_{}".format(n, suffix) for n in base_cnames]
    ycol = "chi2min"
    plot_pairs = [[name, ycol] for name in cnames]
    xlog_decide = [name in ("M_ini",) for name in base_cnames]
    fig, axes = plt.subplots(2, 3, figsize=figsize)
    ax = axes.ravel()
    for i, pair in enumerate(plot_pairs):
        plot_generic(
            stats,
            pair[0],
            pair[1],
            fig,
            ax[i],
            xlog=xlog_decide[i],
            ylog=True,
            plot_kwargs={"norm": LogNorm()},
        )
    fig.tight_layout()
    return fig


if __name__ == "__main__":  # pragma: no cover
    parser = initialize_parser()
    parser.add_argument(
        "filename", type=str, help="Path to FITS file with output stats"
    )
    suffixes = ["Exp", "Best", "p50"]
    parser.add_argument(
        "--suffix",
        action="store",
        default="Exp",
        choices=suffixes,
        help='Choose column type to plot. \
                        Must be one of: "{}"'.format(
            '", "'.join(suffixes)
        ),
    )
    args = parser.parse_args()
    if args.tex:
        plt.rc({"usetex": True})
    basename = args.filename.replace(".fits", "_diagnostics")

    set_params(lw=2, fontsize=16, usetex=False)

    stats = Table.read(args.filename)
    fig = make_param_vs_chi2min_plots(stats, suffix=args.suffix)

    if args.savefig:
        fig.savefig("{}.{}".format(basename, args.savefig))
    else:
        plt.show()
