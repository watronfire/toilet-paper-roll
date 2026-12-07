import marimo

__generated_with = "0.23.16"
app = marimo.App(width="medium")


@app.cell
def _():
    import marimo as mo
    import pandas as pd
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    import matplotlib.ticker as mticker
    import matplotlib as mpl
    from utils import setup_plotting_standards, basic_formatting, get_sample_types, get_samples
    import numpy as np

    setup_plotting_standards()

    sample_type_order, sample_type_long_dict, sample_type_display_dict = get_sample_types()
    samples = get_samples(threshold=0)
    return (
        Line2D,
        basic_formatting,
        mpl,
        np,
        pd,
        plt,
        sample_type_display_dict,
        sample_type_order,
        samples,
    )


@app.cell
def _(samples):
    samples
    return


@app.cell
def _(samples):
    samples.loc[samples["sample"]=="FP16"]
    return


@app.cell
def _(pd, samples):
    stats = pd.read_csv( "results/reports/qc_report_data/multiqc_general_stats.txt", sep='\t' ).rename( columns={"Sample" : "cell"} )
    stats = stats.merge( samples, on="cell", how="inner" )

    stats["qualimap_bamqc-mapped_reads"] = stats["qualimap_bamqc-mapped_reads"].fillna(0)
    #stats.loc[stats["fastp-filtering_result_passed_filter_reads"]<250_000, "qualimap_bamqc-mapped_reads"] = -1
    stats["plot_field"] = 3
    stats.loc[stats["qualimap_bamqc-mapped_reads"] < 2000, "plot_field"] = 2
    stats.loc[stats["fastp-filtering_result_passed_filter_reads"]<250_000,"plot_field"] = 1
    stats
    return (stats,)


@app.cell
def _(sample_type_order, stats):
    success = stats.pivot( index="sample", columns="sample_type", values="plot_field" ).reindex( columns=sample_type_order ).fillna(0)
    success
    return (success,)


@app.cell
def _(
    Line2D,
    mpl,
    np,
    plt,
    sample_type_display_dict,
    sample_type_order,
    success,
):
    col_config = [
        (0, sample_type_order[:4], "Isolates"),
        (1, sample_type_order[4:6], "APW"),
        (2, sample_type_order[6:], "Stool"),
    ]
    _cmap = mpl.colors.ListedColormap(['white', 'gainsboro', '#a6cee3', '#1f78b4'])

    _bounds = [-0.5, 0.5, 1.5, 2.5, 3.5]
    _norm = mpl.colors.BoundaryNorm(_bounds, _cmap.N)

    _fig, _axes = plt.subplots( dpi=200, figsize=(8,3), ncols=3, gridspec_kw={"width_ratios" : [4, 2, 4]} )

    for _ax, (_col_idx, _sample_subset, _x_label) in zip( _axes, col_config ):
        _plot_df = success[_sample_subset]

        _ax.imshow( _plot_df, cmap=_cmap, aspect="auto", norm=_norm )
        _ax.set_xticks( np.arange(_plot_df.shape[1]), [sample_type_display_dict[i].split( "\n" )[0] for i in _plot_df.columns] )
        _ax.set_xticks( np.arange(_plot_df.shape[1])-0.5, minor=True )
        _ax.set_yticks( np.arange( success.shape[0] )-0.5, minor=True )
        _ax.set_yticks( [] )
        _ax.set_ylabel( "Sample", fontsize=12 )
        _ax.grid( axis="both", which="minor", color="white", linewidth=0.75)

        [_ax.spines[j].set_visible( False ) for j in _ax.spines]

        _ax.tick_params( axis="x", which="both", direction="inout", length=0, labelsize=10  )
        _ax.tick_params( axis="y", which="both", direction="inout", length=0, labelsize=12 )

        _ax.set_xlabel( _x_label, fontsize=10, fontweight="medium")
        _ax.label_outer()

    legend2 = [
        Line2D([0], [0], linestyle='none', marker='s', color="#1f78b4", markeredgecolor="black", markeredgewidth=0.75, label="High quality library", markersize=10 ),
        Line2D([0], [0], linestyle='none', marker='s', color="#a6cee3", markeredgecolor="black", markeredgewidth=0.75, label="Lack cholera reads", markersize=10 ),
        Line2D([0], [0], linestyle='none', marker='s', color="gainsboro", markeredgecolor="black", markeredgewidth=0.75, label="Low quality library", markersize=10 ),
        Line2D([0], [0], linestyle='none', marker='s', color="white", markeredgecolor="black", markeredgewidth=0.75, label="Not sequenced", markersize=10 ),
    ]

    legend2 = _axes[0].legend( handles=legend2, loc="upper left", handletextpad=0.1, frameon=False, fontsize=8, alignment="left", title_fontproperties={ "size" : 8, "weight" : "bold" }, bbox_to_anchor = (-0.6,0.05,1,1) )


    plt.tight_layout( w_pad=0.5 )
    plt.savefig( "analysis/plots/figure1-cholera-reads-present.pdf", bbox_inches='tight', facecolor=None )
    plt.show()
    return


@app.cell
def _(basic_formatting, np, plt, stats):
    _fig, _ax = plt.subplots( figsize=(6,4) )
    _plot_df = stats.loc[stats["fastp-filtering_result_passed_filter_reads"]>250_000]
    _ax.hist( _plot_df["qualimap_bamqc-mapped_reads"] + 1, bins=np.power(10, np.arange( 0,9, 0.2 )), color="#DCDCDC", linewidth=0.75, edgecolor="black", zorder=100 )
    #_ax.hist( stats.loc[(stats["qualimap_bamqc-mapped_reads"] + 1)<2000, "qualimap_bamqc-mapped_reads"] + 1, bins=np.power(10, np.arange( 0,9, 0.2 )), color="#a6cee3", linewidth=0.75, edgecolor="black", zorder=150 )
    _ax.set_xscale( "log" )

    _ax.axvline( 5000, linewidth=0.75, color="#1f78b4", linestyle='dashed')
    _ax.text(4000, 39, "Threshold for\n'low cholera' samples", fontsize=8, ha="right", va="top")

    _ax.set_xticks( np.power(10, np.arange( 0,10, 1 ) ) )
    _log_ticks = np.array([d * 10**e for e in range(0, 9) for d in range(1, 10)])
    _ax.set_xticks( _log_ticks, minor=True )

    basic_formatting( _ax, spines=[], which="both", xlims=(0.8, 1e9), ylims=(-1,40), xlabel="Reads mapped to reference genome", ylabel="Sample" )

    plt.tight_layout()
    _fig.savefig( "analysis/plots/figureSX-reads-mapped-distribution.pdf", bbox_inches='tight' )
    _fig.savefig( "figures/figureS1.png", bbox_inches='tight' )
    plt.show()
    return


if __name__ == "__main__":
    app.run()
