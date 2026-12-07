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
    import seaborn as sns
    from utils import setup_plotting_standards, basic_formatting, get_sample_types, get_samples
    import numpy as np

    setup_plotting_standards()

    sample_type_order, sample_type_long_dict, sample_type_display_dict = get_sample_types()

    samples = get_samples()
    return (
        basic_formatting,
        pd,
        plt,
        sample_type_display_dict,
        sample_type_order,
        samples,
        sns,
    )


@app.cell
def _(pd, samples):
    var = pd.read_csv( "results/variants_subsample.csv", header=None, names=["cell", "reads", "pi", "pi_median", "af", "af_median", "variant_count"] )
    var = var.merge( samples, on="cell", how="inner" )
    var["reads"] = var["reads"] / 2
    var = var.sort_values( "reads" ).groupby( "cell" ).last().reset_index()
    return (var,)


@app.cell
def _(pd, samples, var):
    dis = pd.read_csv( "results/reports/consensus_distances.csv", header=None, names=["cell", "cellB", "snps"] )
    dis = dis.merge( samples[["cell","sample", "sample_type"]], on="cell", how="inner" ).merge( samples[["cell", "sample_type"]], left_on="cellB", right_on="cell", suffixes=["", "_Other"], how="inner")
    dis = dis.drop( columns=["cell_Other"] ).rename( columns={"sample_type_Other" : "sample_typeB"} )
    dis = dis.loc[(dis["sample_type"]=="QI")|(dis["sample_typeB"]=="QI")]
    dis.loc[dis["sample_type"]!="QI","comparison"] = dis["sample_type"]
    dis.loc[dis["comparison"].isna(),"comparison"] = dis["sample_typeB"]
    #dis = dis.pivot_table( index="sample", columns="comparison", values="snps", aggfunc="min" ).reindex( columns=sample_type_order ).drop( columns="QI" )
    dis["snps"] += 0.1
    problem_cells = ["plate1-H7", "plate1-A8"]
    for cell in problem_cells:
        dis = dis.loc[(dis["cell"]!=cell)&(dis["cellB"]!=cell)]
    dis = dis.merge( var, left_on=["sample", "comparison"], right_on=["sample", "sample_type"], how="left" )
    dis = dis.loc[dis["sample_type_x"].notna()&dis["sample_type_y"].notna()]
    dis
    return (dis,)


@app.cell
def _(
    basic_formatting,
    dis,
    plt,
    sample_type_display_dict,
    sample_type_order,
    sns,
):
    # 1. Store common boxplot styling in a single dictionary
    _cmap = {"Isolates" : "#66c2a5", "APW" : "#fc8d62", "Stool" : "#8da0cb"}
    _box_props = { "markeredgecolor": "black", "markeredgewidth": 0.75 }
    _style_kwargs = {
        "linecolor": "black",
        "fliersize": 5,
        "linewidth": 0.75,
        "formatter": lambda x: sample_type_display_dict[x].split("\n")[0],
        "medianprops": {"linewidth": 1.5},
        "capwidths": 0.15,
    }

    # 3. Create subplots
    _fig, _axes = plt.subplots(
        figsize=(12, 4), ncols=4, gridspec_kw={"width_ratios": [3, 2, 4, 3]}, sharey=True
    )

    # 2. Define panel grouping configurations
    panel_config = [
        (sample_type_order[1:4], "Isolates"),
        (sample_type_order[4:6], "APW"),
        (sample_type_order[6:], "Stool"),
        (None, "Within-host variant counts" )
    ]

    r2 = dis[["variant_count", "snps"]].corr().pow(2).iloc[0,1]

    # 4. Loop through panels to plot data and apply formatting
    for _ax, (_sample_subset, _label) in zip( _axes, panel_config ):
        if _sample_subset is not None:
            _subset_data = dis.loc[dis["comparison"].isin(_sample_subset)]

            sns.boxplot(
                data=_subset_data,
                x="comparison",
                y="snps",
                order=_sample_subset,
                ax=_ax,
                color=_cmap[_label],
                flierprops={ "markeredgecolor": "black", "markeredgewidth": 0.75, "markerfacecolor" : _cmap[_label]},
                **_style_kwargs,
            )
            _axes[-1].scatter( _subset_data["variant_count"], _subset_data["snps"], s=25, color=_cmap[_label], linewidth=0.75, edgecolor="black", zorder=100 )
        else:
            sns.regplot( x="variant_count", y="snps", data=dis, ci=95, scatter=False, color="black", line_kws={'linewidth' : 0.75, 'linestyle' : 'dashed', 'zorder' : 150 } )
            _ax.text( 0.05, 0.97, f"$R^2$= {r2:.2f}", transform=_ax.transAxes, fontsize=12, ha="left", va="top" )
            _ax.set_xticks(range(0,120,20))
            _ax.set_xticks( range(0,100,5), minor=True )

    
        #_ax.set_yticks( np.arange(0,6,1), )
        #_ax.set_yticks( np.arange(0,5,0.25), minor=True )

        basic_formatting(
            _ax,
            ylims=(0.09, 1001),
            xsize=14,
            ysize=14,
            spines=[],
            ylabel="SNP differences",
            which="y" if _sample_subset is not None else "both"
        )

        _ax.label_outer()
        _ax.set_xlabel( _label, fontsize=14, fontweight="medium" )
        _ax.set_yscale( "log" )
        _ax.set_yticks( [1e-1,1e0,1e1,1e2,1e3], ["Identical", "1", "10", "100", "1000"])

    plt.tight_layout(w_pad=0.5)
    plt.savefig( "analysis/plots/figureS2-consensus-comparison.pdf" )
    plt.savefig( "analysis/plots/figureS2-consensus-comparison.png" )
    plt.show()
    return


if __name__ == "__main__":
    app.run()
