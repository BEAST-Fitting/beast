#!/usr/bin/env python
"""
Show diagnostic plots from BEAST runs
Meant as a quick check that the results are reasonable

.. history::
    Written 21 Dec 2015 by Karl D. Gordon
    Revised 21 Feb 2017 by Meredith J. Durbin
"""
import matplotlib.pyplot as plt
from astropy.table import Table
from matplotlib.colors import LogNorm

# local imports
from beast.plotting.beastplotlib import initialize_parser, plot_generic


def make_diagnostic_plots(statsfile, suffix="Exp", figsize=(10, 5.5)):
    """Makes a set of 6 diagnostic 2D histograms for BEAST output.

    Parameters
    ----------
    statsfile : str, file-like, list, pathlib.Path object
        File with BEAST output; see astropy.io.ascii.read docs for full
        description of allowed input types.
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
    stats = Table.read(statsfile)
    base_cnames = ["logT", "logL", "Av", "Rv", "f_A"]
    base_cnames = [
        name for name in base_cnames if "{}_{}".format(name, suffix) in stats.colnames
    ]
    cnames = ["{}_{}".format(n, suffix) for n in base_cnames]
    plot_pairs = []
    if "logT" in base_cnames and "logL" in base_cnames:
        plot_pairs.append([cnames[base_cnames.index("logT")], cnames[base_cnames.index("logL")]])
        plot_pairs.append([cnames[base_cnames.index("logT")], "chi2min"])
    if "Av" in base_cnames and "Rv" in base_cnames:
        plot_pairs.append([cnames[base_cnames.index("Rv")], cnames[base_cnames.index("Av")]])
    if "logT" in base_cnames and "Av" in base_cnames:
        plot_pairs.append([cnames[base_cnames.index("logT")], cnames[base_cnames.index("Av")]])
    if "logL" in base_cnames and "Av" in base_cnames:
        plot_pairs.append([cnames[base_cnames.index("logL")], cnames[base_cnames.index("Av")]])
    if "Av" in base_cnames and "f_A" in base_cnames:
        plot_pairs.append([cnames[base_cnames.index("Av")], cnames[base_cnames.index("f_A")]])
    fig, axes = plt.subplots(2, 3, figsize=figsize)
    ax = axes.ravel()
    for i, pair in enumerate(plot_pairs):
        plot_generic(
            stats, pair[0], pair[1], fig, ax[i], plot_kwargs={"norm": LogNorm()}
        )
    fig.tight_layout()
    return fig


if __name__ == "__main__":  # pragma: no cover
    parser = initialize_parser()
    parser.add_argument(
        "filename", type=str, help="Path to FITS file with output stats"
    )
    suffixes = ["Exp", "Best", "p16", "p50", "p84"]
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
    fig = make_diagnostic_plots(args.filename, suffix=args.suffix)
    if args.savefig:
        fig.savefig("{}.{}".format(basename, args.savefig))
    else:
        plt.show()
