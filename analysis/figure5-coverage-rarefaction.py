import marimo

__generated_with = "0.23.16"
app = marimo.App(width="medium")


@app.cell
def _():
    import marimo as mo
    import pandas as pd
    import seaborn as sns
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    import matplotlib.ticker as mticker
    import matplotlib.colors as mcolors
    from utils import setup_plotting_standards, basic_formatting, get_sample_types, get_samples
    import numpy as np
    from scipy.special import logit, expit

    import pytensor
    pytensor.config.cxx = ""
    import pymc as pm
    import arviz as az

    setup_plotting_standards()
    plt.rcParams['mathtext.fontset'] = 'custom'

    sample_type_order, sample_type_long_dict, sample_type_display_dict = get_sample_types()
    alt_display_dict = {
        'BI': 'Isolate - Boiled',
        'FP_IS_TCBS': 'Isolate - Filter paper',
        'FP_WS_APW': 'APW - Filter paper',
        'QI': 'Isolate - Qiagen',
        'RDT_IS_TCBS': 'Isolate - RDT',
        'RDT_WS_APW': 'APW - RDT',
        'WS_FP': 'Stool - Filter paper',
        'WS_Q': 'Stool - Qiagen',
        'WS_RDT': 'Stool - RDT',
        'WS_SW': 'Stool - Swab'
    }

    st_numeric = {st : i for i, st in enumerate(sample_type_order)}

    samples = get_samples()
    return (
        Line2D,
        alt_display_dict,
        az,
        basic_formatting,
        mcolors,
        mo,
        mticker,
        np,
        pd,
        plt,
        pm,
        sample_type_display_dict,
        sample_type_order,
        samples,
        sns,
        st_numeric,
    )


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # 1 - Data
    """)
    return


@app.cell
def _(pd):
    ct = pd.read_csv( "resources/WGS-qPCR.csv", usecols=["cell", "O1", "toxR", "ctxA"] )
    ct = ct.dropna( subset=["cell"] )
    ct.head()
    return (ct,)


@app.cell
def _(ct, np, pd, samples, st_numeric):
    rare = pd.read_csv( "results/coverage_subsample.csv", header=None, names=["cell","reads", "coverage", "median_depth"])
    rare = rare.merge( samples, on="cell", how="inner" ).merge( ct, on="cell", how="left" )
    rare = rare.loc[rare["reads"]<rare["total_reads"]]
    rare = rare.loc[rare["reads"].isin([100_000,250_000,500_000,1_000_000,2_500_000,5_000_000])].dropna( subset=["O1", "coverage"] )
    rare["sample_type_numeric"] = rare["sample_type"].apply( lambda x: st_numeric[x] )
    rare["coverage"] = rare["coverage"].clip(1e-6, 1 - 1e-6)
    rare["log_reads"] = np.log( rare["reads"] )
    rare
    return (rare,)


@app.cell
def _(pd):
    sample_character = pd.read_csv( "resources/sample_characteristics.csv", index_col=0, true_values=["Yes"] ).fillna(False )
    sample_character = sample_character.loc[sample_character.index != "Additionaly lab requirements"]
    sample_character = sample_character.rename( index={"Room temperature storage" : "Room temperature\nstorage"})
    sample_character
    return (sample_character,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # 2a - Correlation model
    """)
    return


@app.cell
def correlation_plot(
    Line2D,
    alt_display_dict,
    basic_formatting,
    mticker,
    np,
    plt,
    rare,
    sample_type_order,
    sns,
):
    _fig, _axis = plt.subplots( dpi=200, figsize=(12,4), ncols=2, sharex=True, sharey=True )
    _legend = list()
    for idx, _st in enumerate( sample_type_order ):
        for _ax, _reads in zip( _axis, [1_000_000, 5_000_000] ):
            _points = _ax.scatter( "O1", "coverage", data=rare.loc[(rare["reads"]==_reads)&(rare["sample_type"]==_st)], color=f"C{idx}", edgecolor="black", linewidth=0.75, zorder=100 )
            _points.set_clip_on(False )
        _legend.append( Line2D([0], [0], linestyle='none', marker='o', color=f"C{idx}", markeredgecolor="black", markeredgewidth=0.75, label=alt_display_dict[_st], markersize=10 ) )

    _axis[0].set_yticks( np.arange(0,1.25,0.25))
    _axis[0].set_yticks( np.arange(0,1.0,0.05), minor=True)
    _axis[0].set_xticks( np.arange(0,45,10))
    _axis[0].set_xticks( np.arange(0,40,2), minor=True)
    _axis[0].yaxis.set_major_formatter( mticker.PercentFormatter(1) )
    _axis[1].label_outer()

    sns.regplot( data=rare.loc[(rare["reads"]==1_000_000)], x="O1", y="coverage", scatter=False, ax=_axis[0], line_kws={ "color" : "black", "zorder" : 20, "linewidth" : 0.75, "linestyle" : "dashed"}, logistic=True )
    sns.regplot( data=rare.loc[(rare["reads"]==5_000_000)], x="O1", y="coverage", scatter=False, ax=_axis[1], line_kws={ "color" : "black", "zorder" : 20, "linewidth" : 0.75, "linestyle" : "dashed"}, logistic=True )

    basic_formatting(_axis[0], spines=[], which="both", xlims=(-1,40), ylims=(-0.03,1), xlabel="O1 $\\mathrm{C_T}$ value", ylabel="Coverage w/\n 1 million reads" )
    basic_formatting(_axis[1], spines=[], which="both", xlims=(-1,40), ylims=(-0.03,1), xlabel="O1 $\\mathrm{C_T}$ value", ylabel="Coverage w/\n 5 million reads" )

    _axis[1].legend( title="Sample type", handles=_legend, handletextpad=0, loc="center right", frameon=False, fontsize=10, alignment="left", title_fontproperties={ "size" : 10, "weight" : "bold" }, bbox_to_anchor = (0,0,1.5,1) )

    plt.tight_layout()
    _fig.savefig( "analysis/plots/figureSX-coverage-vs-ct-all.pdf" )
    _fig.savefig( "analysis/plots/figureSX-coverage-vs-ct-all.png" )
    plt.show()
    return


@app.cell
def correlation_stats(np, pd, rare):
    import statsmodels.api as sm

    # Same model seaborn fits for regplot(logistic=True): Binomial GLM, coverage ~ O1.
    # Coverage is a proportion, so the binomial variance is overdispersed; the
    # quasi-binomial (Pearson chi2 scale) p-value is the appropriate one to report.
    _rows = []
    for _reads in [1_000_000, 5_000_000]:
        _d = rare.loc[rare["reads"] == _reads]
        _model = sm.GLM(_d["coverage"], sm.add_constant(_d["O1"]), family=sm.families.Binomial())
        _fit = _model.fit()
        _quasi = _model.fit(scale="X2")
        _rows.append({
            "reads": _reads,
            "n": int(_fit.nobs),
            "slope (log-odds per Ct)": _fit.params["O1"],
            "p (binomial)": _fit.pvalues["O1"],
            "p (quasi-binomial)": _quasi.pvalues["O1"],
            "dispersion": _quasi.scale,
            "McFadden pseudo-R2": _fit.pseudo_rsquared("mcf"),
            "R2 (observed vs fitted)": np.corrcoef(_d["coverage"], _fit.fittedvalues)[0, 1] ** 2,
        })
    logistic_fit_stats = pd.DataFrame(_rows).set_index("reads")
    logistic_fit_stats
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # 2 - Coverage model
    """)
    return


@app.cell
def _(pm, rare, sample_type_order):
    with pm.Model(coords={"sample_type": sample_type_order}) as rarefaction_model:

        # --- Data ---
        _ct_values       = pm.Data("ct", rare["O1"].values)
        _log_reads       = pm.Data("log_reads", rare["log_reads"] )  # work on log scale
        _coverage        = pm.Data("coverage", rare["coverage"].values)
        _sample_type_idx = pm.Data("sample_type_idx", rare["sample_type_numeric"].values)

        # --- Hyperpriors for alpha (log-reads midpoint intercept) ---
        # log(1e6) ≈ 13.8: prior centered on ~1M reads for 50% coverage at Ct=0
        # the Ct term (beta * ct) will shift this to realistic values
        _mu_alpha    = pm.Normal("mu_alpha", mu=13, sigma=3)
        _sigma_alpha = pm.HalfNormal("sigma_alpha", sigma=2)

        # --- Hyperpriors for beta (how midpoint shifts per Ct unit) ---
        # Positive: higher Ct → midpoint shifts right → more reads needed
        _mu_beta    = pm.Normal("mu_beta", mu=0.3, sigma=0.5)
        _sigma_beta = pm.HalfNormal("sigma_beta", sigma=0.5)

        # --- Hyperpriors for k_r (rarefaction curve steepness) ---
        # Positive, so use HalfNormal; steepness on log-read scale
        # kr on log scale to prevent sign flips
        _mu_log_kr    = pm.Normal("mu_log_kr",    mu=0,  sigma=1)
        _sigma_log_kr = pm.HalfNormal("sigma_log_kr",    sigma=0.5)

        # --- Partially pooled per-sample-type parameters ---
        _alpha_offset = pm.Normal("alpha_offset", mu=0, sigma=1, dims="sample_type")
        _alpha = pm.Deterministic("alpha", _mu_alpha + _alpha_offset * _sigma_alpha, dims="sample_type")

        _beta_offset = pm.Normal("beta_offset", mu=0, sigma=1, dims="sample_type")
        _beta = pm.Deterministic("beta", _mu_beta + _beta_offset * _sigma_beta, dims="sample_type")

        _kr_offset = pm.Normal("kr_offset",    mu=0, sigma=1, dims="sample_type")
        _kr = pm.Deterministic("kr", pm.math.exp(_mu_log_kr + _kr_offset * _sigma_log_kr), dims="sample_type")

        # --- Midpoint in log-read space as a function of Ct ---
        _midpoint = _alpha[_sample_type_idx] + _beta[_sample_type_idx] * _ct_values

        # --- Logistic in log(reads) ---
        _mu = pm.Deterministic( "mu", 1 / (1 + pm.math.exp(-_kr[_sample_type_idx] * (_log_reads - _midpoint) ) ) )

        # --- Beta likelihood: keeps predictions in (0, 1) ---
        _kappa = pm.HalfNormal("kappa", sigma=1)
        _y = pm.Normal( "y", mu=_mu, sigma=_kappa, observed=_coverage)

        rarefaction_trace = pm.sample(draws=1000, tune=5000, return_inferencedata=True, nuts_sampler="nutpie" )
        rarefaction_trace = pm.compute_log_likelihood(rarefaction_trace)
        rarefaction_trace = pm.sample_posterior_predictive(rarefaction_trace, sample_vars=["y", "mu"], extend_inferencedata=True)
    return (rarefaction_trace,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # 3 - Quality control
    """)
    return


@app.cell
def _(az, rarefaction_trace):
    az.summary( rarefaction_trace ).sort_values( "r_hat", ascending=False )
    return


@app.cell
def _(basic_formatting, np, plt, rare, rarefaction_trace):
    # Posterior mean prediction for each observation
    mu_samples = (1 / (1 + np.exp(
        -rarefaction_trace.posterior["kr"].values[:, :, rare["sample_type_numeric"].values] *
        (rare["log_reads"].values -
         rarefaction_trace.posterior["alpha"].values[:, :, rare["sample_type_numeric"].values] -
         rarefaction_trace.posterior["beta"].values[:, :, rare["sample_type_numeric"].values] *
         rare["O1"].values)
    ))).mean(axis=(0, 1))  # average over chains and draws

    residuals = rare["coverage"].values.clip(1e-6, 1 - 1e-6) - mu_samples

    fig, axes = plt.subplots(1, 3, figsize=(12, 4))
    axes[0].scatter(rare["O1"],  residuals, alpha=0.4, linewidth=0, zorder=100)
    axes[1].scatter(rare["log_reads"], residuals, alpha=0.4, linewidth=0, zorder=100)
    axes[2].scatter(mu_samples, residuals, alpha=0.4, linewidth=0, zorder=100)
    for ax, _label in zip( axes, ["O1 $\\mathrm{C_T}$ value", "log Reads", "Fitted value"] ):
        ax.axhline(0, color="red", linestyle="--", zorder=150)
        ax.label_outer()
        basic_formatting( ax, spines=[], which="both", xlabel=_label, ylabel="Residual")

    plt.tight_layout()
    plt.savefig( "analysis/plots/figureSX-coverage-vs-ct-residuals.pdf" )
    plt.show()
    return


@app.cell
def _(az, rarefaction_trace):
    az.residual_r2( data=rarefaction_trace, pred_mean="mu", ci_prob=0.99 )
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # 4 - Coverage and success plots
    """)
    return


@app.cell
def _(
    alt_display_dict,
    mticker,
    np,
    plt,
    rarefaction_trace,
    sample_type_order,
):
    ct_grid    = np.linspace(0, 40, 50)
    reads_grid = np.logspace(4, 9, 50)
    log_reads_grid = np.log(reads_grid)

    X, Y = np.meshgrid( ct_grid, log_reads_grid )
    data_extent = [ct_grid.min(), ct_grid.max(), log_reads_grid.min(), log_reads_grid.max()]

    log_ticks = np.log( np.array([d * 10**e for e in range(4, 9) for d in range(1, 10)]) )

    _fig, _axes = plt.subplots( dpi=200, figsize=(11,4), nrows=2, ncols=5, sharex=True, sharey=True )

    for _ax, _st_name in zip( _axes.flatten(), sample_type_order ):
        _alpha_post = rarefaction_trace.posterior["alpha"].sel(sample_type=_st_name).stack(sample=("chain", "draw")).values   # (chain, draw)
        _beta_post  = rarefaction_trace.posterior["beta"].sel(sample_type=_st_name).stack(sample=("chain", "draw")).values 
        _kr_post    = rarefaction_trace.posterior["kr"].sel(sample_type=_st_name).stack(sample=("chain", "draw")).values 

        # midpoint[draw, ct]: shape (draws, n_ct)
        _midpoint = _alpha_post[:, None] + _beta_post[:, None] * ct_grid[None, :]

        # pred: (n_reads, n_samples, n_ct)
        _pred = 1 / (1 + np.exp(-_kr_post[None, :, None] * (log_reads_grid[:, None, None] - _midpoint[None, :, :])))

        # posterior mean coverage surface [reads x ct]
        _pred_mean = _pred.mean(axis=1)

        _im = _ax.imshow( _pred_mean, aspect="auto", cmap="YlGnBu", origin="lower", extent=data_extent, vmin=0, vmax=1 )
        _ax.set_ylim(np.log( 5e4 ),np.log( 4e8 ) )
        _ax.set_xlim(0,40 )

        _CS = _ax.contour( X, Y, _pred_mean, levels=[0.5, 0.95], colors=["white", "white"], extent=[0,40, np.log( 5e4 ),np.log( 4e8 )], linewidths=1, linestyles=["dashed","solid"] )
        # place each label on the part of its contour that lies inside the visible frame, inset from the
        # edges so the text isn't clipped; stagger levels vertically (50% low, 95% high) so they don't collide
        _x_lo, _x_hi = 0, 40
        _y_lo, _y_hi = np.log( 3e4 ), np.log( 4e8 )
        _x_pad, _y_pad = 0.12 * (_x_hi - _x_lo), 0.08 * (_y_hi - _y_lo)
        _label_positions = []
        for _segs, _quantile in zip( _CS.allsegs, [0.3, 0.7] ):
            _verts = np.concatenate( [_s for _s in _segs if len( _s )] ) if any( len( _s ) for _s in _segs ) else np.empty( (0, 2) )
            _inside = _verts[(_verts[:, 0] > _x_lo + _x_pad) & (_verts[:, 0] < _x_hi - _x_pad) & (_verts[:, 1] > _y_lo + _y_pad) & (_verts[:, 1] < _y_hi - _y_pad)]
            if len( _inside ):
                _inside = _inside[np.argsort( _inside[:, 1] )]
                _label_positions.append( tuple( _inside[int( _quantile * (len( _inside ) - 1) )] ) )
        _ax.clabel(_CS, _CS.levels, fmt=lambda x: f"{x:.0%}", fontsize=10, inline_spacing=6, inline=True, manual=_label_positions )

        _ax.set_title( alt_display_dict[_st_name], fontsize=9, fontweight="medium", loc="left", pad=5 )
        _ax.set_yticks( np.log([1e5, 1e6,1e7, 1e8]), ["$10^5$", "$10^6$", "$10^7$", "$10^8$" ] )
        _ax.set_yticks( log_ticks, minor=True )
        _ax.set_xticks( np.arange(0,45,10 ) )
        _ax.set_xticks( np.arange(0,40,1 ), minor=True )
        _ax.set_ylabel( "Reads", fontsize=10 )
        _ax.set_xlabel( "O1 $\\mathrm{C_T}$ value", fontsize=10 )
        _ax.label_outer()
        _ax.tick_params( axis="both", which="both", labelsize=10, color="silver" )
        _ax.tick_params( axis="both", which="major", length=5 )
        _ax.set_ylim(np.log( 3e4 ),np.log( 4e8 ) )
        [_ax.spines[j].set_visible( False ) for j in _ax.spines]

    _cbar = _fig.colorbar(_im, ax=_axes.ravel(), shrink=0.5, orientation='vertical', format=mticker.PercentFormatter(1), fraction=0.05, pad=0.03, aspect=12 )
    _cbar.set_label('Coverage', rotation=270, fontsize=10, labelpad=10 )
    _cbar.outline.set_visible(False)
    _cbar.ax.tick_params( axis="both", direction="in", left=True, right=True, labelsize=10, color="#E5E4E2" )

    #plt.tight_layout()
    _fig.savefig( "analysis/plots/figure5-coverage-vs-reads-vs-ct.pdf", bbox_inches="tight" )
    plt.show()
    return X, Y, ct_grid, data_extent, log_reads_grid, log_ticks


@app.cell
def _(
    X,
    Y,
    alt_display_dict,
    ct_grid,
    data_extent,
    log_reads_grid,
    log_ticks,
    mticker,
    np,
    plt,
    rarefaction_trace,
    sample_type_order,
):
    _fig, _axes = plt.subplots( dpi=200, figsize=(11.5,4.5), nrows=2, ncols=5, sharex=True, sharey=True )

    for _ax, _st_name in zip( _axes.flatten(), sample_type_order ):
        _alpha_post = rarefaction_trace.posterior["alpha"].sel(sample_type=_st_name).stack(sample=("chain", "draw")).values   # (chain, draw)
        _beta_post  = rarefaction_trace.posterior["beta"].sel(sample_type=_st_name).stack(sample=("chain", "draw")).values 
        _kr_post    = rarefaction_trace.posterior["kr"].sel(sample_type=_st_name).stack(sample=("chain", "draw")).values 

        # midpoint[draw, ct]: shape (draws, n_ct)
        _midpoint = _alpha_post[:, None] + _beta_post[:, None] * ct_grid[None, :]

        # pred: (n_reads, n_samples, n_ct)
        _pred = 1 / (1 + np.exp(-_kr_post[None, :, None] * (log_reads_grid[:, None, None] - _midpoint[None, :, :])))

        # posterior mean coverage surface [reads x ct]
        _succ = (_pred > 0.9).mean(axis=1)

        _im = _ax.imshow( _succ, aspect="auto", cmap="GnBu", origin="lower", extent=data_extent, vmin=-.1, vmax=1 )
        _ax.set_ylim(np.log( 5e4 ),np.log( 4e8 ) )
        _ax.set_xlim(0,40 )

        _CS = _ax.contour( X, Y, _succ, levels=[0.5, 0.95], colors=["white", "white"], extent=data_extent, linewidths=1, linestyles=["dashed","solid"] )
        # place each label on the part of its contour that lies inside the visible frame, inset from the
        # edges so the text isn't clipped; stagger levels vertically (50% low, 95% high) so they don't collide
        _x_lo, _x_hi = 0, 40
        _y_lo, _y_hi = np.log( 3e4 ), np.log( 4e8 )
        _x_pad, _y_pad = 0.12 * (_x_hi - _x_lo), 0.08 * (_y_hi - _y_lo)
        _label_positions = []
        for _segs, _quantile in zip( _CS.allsegs, [0.3, 0.7] ):
            _verts = np.concatenate( [_s for _s in _segs if len( _s )] ) if any( len( _s ) for _s in _segs ) else np.empty( (0, 2) )
            _inside = _verts[(_verts[:, 0] > _x_lo + _x_pad) & (_verts[:, 0] < _x_hi - _x_pad) & (_verts[:, 1] > _y_lo + _y_pad) & (_verts[:, 1] < _y_hi - _y_pad)]
            if len( _inside ):
                _inside = _inside[np.argsort( _inside[:, 1] )]
                _label_positions.append( tuple( _inside[int( _quantile * (len( _inside ) - 1) )] ) )
        _ax.clabel(_CS, _CS.levels, fmt=lambda x: f"{x:.0%}", fontsize=10, inline_spacing=6, inline=True, manual=_label_positions )

        _ax.set_title( alt_display_dict[_st_name], fontsize=10, fontweight="medium", loc="left", pad=5 )
        _ax.set_yticks( np.log([1e5, 1e6,1e7, 1e8]), ["$10^5$", "$10^6$", "$10^7$", "$10^8$" ] )
        _ax.set_yticks( log_ticks, minor=True )
        _ax.set_xticks( np.arange(0,45,10 ) )
        _ax.set_xticks( np.arange(0,40,1 ), minor=True )
        _ax.set_ylabel( "Reads", fontsize=12 )
        _ax.set_xlabel( "O1 $\\mathrm{C_T}$ value", fontsize=12 )
        _ax.label_outer()
        _ax.tick_params( axis="both", which="both", labelsize=12, color="silver" )
        _ax.tick_params( axis="both", which="major", length=5 )
        _ax.set_ylim(np.log( 3e4 ),np.log( 4e8 ) )
        [_ax.spines[j].set_visible( False ) for j in _ax.spines]
        #_ax.grid( axis="both", which="major", color="#CDCDCD" )

    _cbar = _fig.colorbar(_im, ax=_axes.ravel(), shrink=0.5, orientation='vertical', format=mticker.PercentFormatter(1), fraction=0.05, pad=0.03, aspect=12 )
    _cbar.set_label('Pr(complete genome)', rotation=270, fontsize=12, labelpad=12 )
    _cbar.outline.set_visible(False)
    _cbar.ax.tick_params( axis="both", direction="in", left=True, right=True, labelsize=12, color="#E5E4E2" )
    _cbar.ax.set_ylim(0, 1)

    #plt.tight_layout()
    _fig.savefig( "analysis/plots/figure5-sequencing-success-vs-reads-vs-ct.pdf", bbox_inches="tight" )
    plt.show()
    return


@app.cell
def _(
    alt_display_dict,
    az,
    ct_grid,
    mticker,
    np,
    plt,
    rare,
    rarefaction_trace,
    sample_type_order,
):
    for _mod in [1, 5]:
        _fig, _axes = plt.subplots( dpi=200, figsize=(11,4.5), nrows=2, ncols=5, sharex=True, sharey=True )
        _reads = 1_000_000 * _mod

        for _ax, _st_name in zip( _axes.flatten(), sample_type_order ):
            _alpha_post = rarefaction_trace.posterior["alpha"].sel(sample_type=_st_name).stack(sample=("chain", "draw")).values   # (chain, draw)
            _beta_post  = rarefaction_trace.posterior["beta"].sel(sample_type=_st_name).stack(sample=("chain", "draw")).values 
            _kr_post    = rarefaction_trace.posterior["kr"].sel(sample_type=_st_name).stack(sample=("chain", "draw")).values 

            # midpoint[draw, ct]: shape (draws, n_ct)
            _midpoint = _alpha_post[:, None] + _beta_post[:, None] * ct_grid[None, :]

            # pred: (n_reads, n_samples, n_ct)
            _pred = 1 / (1 + np.exp(-_kr_post[None, :, None] * (np.log(_reads) - _midpoint[None, :, :])))
            _pred_mean = _pred.mean(axis=1)[0]
            _pred_hdi = az.hdi(_pred[0].T, prob=0.95 )

            _ax.plot( ct_grid, _pred_mean, color='black', linewidth=1, linestyle='dashed', zorder=10 )
            _ax.fill_between( ct_grid, _pred_hdi[:,0], _pred_hdi[:,1], color='black', linewidth=0, alpha=0.1, zorder=5 )

            _points = _ax.scatter( "O1", "coverage", data=rare.loc[(rare["sample_type"]==_st_name)&(rare["reads"]==_reads)], zorder=20, alpha=0.4, linewidth=0)
            _points.set_clip_on( False )
            _ax.set_title( alt_display_dict[_st_name], fontsize=10, fontweight="bold", loc="left" )
            _ax.tick_params( axis="both", which="both", labelsize=12, length=0)
            _ax.set_yticks( np.arange(0,1.25,0.25))
            _ax.set_yticks( np.arange(0,1.0,0.05), minor=True)
            _ax.set_xticks( np.arange(0,45,10))
            _ax.set_xticks( np.arange(0,40,2), minor=True)
            _ax.set_ylim(-0.01,1.01)
            _ax.set_xlim(-0.1,40.1)

            [_ax.spines[j].set_visible( False ) for j in _ax.spines]
            _ax.yaxis.set_major_formatter( mticker.PercentFormatter(1) )
            _ax.set_xlabel( "O1 $\\mathrm{C_T}$ value", fontsize=12)
            _ax.set_ylabel( f"Coverage w/\n{_mod} million reads", fontsize=12)
            _ax.grid( which="major", color="#efefef", linewidth=1 )
            _ax.grid( which="minor", color="#efefef", linewidth=0.5 )
            _ax.label_outer()

        plt.tight_layout()
        plt.savefig( f"analysis/plots/figureSX-coverage-vs-ct-{_mod}mil.pdf")
        plt.show()
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # 5 - Pricing
    """)
    return


@app.cell
def _(np, pd, rare, rarefaction_trace, sample_type_order):
    reads_required = dict()

    _prob_wanted = 0.9
    _prob_value = _prob_wanted / (1 - _prob_wanted)

    for _st_name in sample_type_order:
        #_st_data = ct.loc[ct["sample_type"]==_st_name].dropna( subset="toxR" )
        _st_data = rare.loc[(rare["reads"]==5_000_000)&(rare["coverage"]>0.9)&(rare["sample_type"]==_st_name)]

        _alpha_post = rarefaction_trace.posterior["alpha"].sel(sample_type=_st_name).stack(sample=("chain", "draw")).values   # (chain, draw)
        _beta_post  = rarefaction_trace.posterior["beta"].sel(sample_type=_st_name).stack(sample=("chain", "draw")).values 
        _kr_post    = rarefaction_trace.posterior["kr"].sel(sample_type=_st_name).stack(sample=("chain", "draw")).values 

        _random_ct = _st_data["O1"].mean()
        _midpoint = _alpha_post + (_beta_post * _random_ct)
        _reads = np.exp( _midpoint ) * np.power( _prob_value, 1 / _kr_post )
        reads_required[_st_name] = _reads

    reads_required = pd.DataFrame( reads_required )
    reads_summary = reads_required.describe(percentiles=[0.025,0.5,0.975]).T
    reads_summary[["2.5%", "50%", "97.5%"]]
    return (reads_required,)


@app.cell
def _(np, pd, reads_required, sample_type_order):
    genome_pooling = dict()
    genome_pricing = dict()
    genome_pooling_raw = dict() 
    flowcell_labels = ["NextSeq 2000 P1", "NextSeq 2000 P2", "NextSeq 2000 P3","NextSeq 2000 P4", "NextSeq 550 High-output", "NextSeq 550 Mid-output", "MiSeq v2", "MiSeq v3"]
    _prices = [1600, 3750, 5000, 6400, 6300, 2800, 1400, 2000]
    _reads_values = [ 100, 400, 1_200, 1_800, 400, 130, 25, 50]


    for _reads, _price in zip( _reads_values, _prices ):
        _actual_reads = _reads * 1_000_000
        _read_results = dict()
        _price_results = dict()
        _read_results_raw = dict()
        for _st_name in sample_type_order:
            _data = np.clip( np.floor( _actual_reads / reads_required[_st_name] ), a_min=0, a_max=384 )
            #_price_string = f"${np.median( _price / _data):,.0f} ({np.quantile(_price / _data, 0.025):,.0f}-{np.quantile(_price / _data, 0.975):,.0f})"
            #_price_string = f"${np.median( _price / _data):,.0f}"
            _price_string = np.median( _price / _data)
            _st_string = f"{np.median( _data):,.0f} ({np.quantile(_data, 0.025):,.0f}-{np.quantile(_data, 0.975):,.0f})"
            _read_results[_st_name] = _st_string
            _read_results_raw[_st_name] = np.median( _data )
            _price_results[_st_name] = _price_string
        genome_pooling[_reads] = _read_results
        genome_pooling_raw[_reads] = _read_results_raw
        genome_pricing[_reads] = _price_results

    used_flowcells = ["NextSeq 2000 P4", "NextSeq 2000 P3", "NextSeq 2000 P2", "NextSeq 550 High-output", "NextSeq 550 Mid-output", "NextSeq 2000 P1", "MiSeq v3", "MiSeq v2", ]

    genome_pricing = pd.DataFrame( genome_pricing).reindex( columns=_reads_values)
    genome_pooling = pd.DataFrame( genome_pooling).reindex( columns=_reads_values)
    genome_pooling_raw = pd.DataFrame( genome_pooling_raw).reindex( columns=_reads_values)
    #genome_pooling_raw = np.round(genome_pooling_raw / 8, 0 ) * 8

    #genome_pricing = genome_pricing.drop( index=["WS_RDT"] ) - 1
    genome_pricing.columns = flowcell_labels
    genome_pooling.columns = flowcell_labels
    #genome_pooling_raw = genome_pooling_raw.drop( index=["WS_RDT"] )
    genome_pooling_raw.columns = flowcell_labels
    genome_pricing = genome_pricing[used_flowcells]
    genome_pooling_raw = genome_pooling_raw[used_flowcells]

    genome_pooling.T
    return (genome_pooling_raw,)


@app.cell
def _(
    genome_pooling_raw,
    mcolors,
    np,
    pd,
    plt,
    sample_type_display_dict,
    sample_type_order,
):
    def round_to_8( num ):
        if num == 0:
            return ""
        if num < 8:
            return "<8" 
        return f"{np.round( num / 8 ) * 8:.0f}"

    col_config = [
        (0, sample_type_order[:4], "Isolates"),
        (1, sample_type_order[4:6], "APW"),
        (2, sample_type_order[6:], "Stool"),
    ]


    #bounds = [5, 10, 50, 100, 500, 1000, 2000]
    bounds = [1, 8, 16, 32, 64, 128, 256, 384]
    _cmap = plt.get_cmap('summer_r', len(bounds) - 1)
    _cmap.set_bad( "gainsboro" )
    _cmap.set_under( "gainsboro" )
    _norm = mcolors.BoundaryNorm(bounds, _cmap.N)

    _fig, _axes = plt.subplots( dpi=200, figsize=(10,5), ncols=3, sharey=True, gridspec_kw={"width_ratios" : [4, 2, 5]} )

    for _ax, (_col_idx, _sample_subset, _x_label) in zip( _axes, col_config ):
        _plot_df = genome_pooling_raw.T[_sample_subset]

        _im = _ax.imshow( _plot_df, aspect="auto", cmap=_cmap, norm=_norm )

        for _i in range( _plot_df.shape[0] ):
            for _j in range( _plot_df.shape[1] ):
                _value = _plot_df.iloc[_i,_j]
                if pd.isna( _value ) | (_value == 0):
                    continue 
                _ax.text( _j, _i, f"{round_to_8( _value )}", color="black" if _value < 32 else "white" , size=10, ha="center", va="center" )

        _ax.set_yticks( range(_plot_df.shape[0]), _plot_df.index )
        _ax.set_yticks( np.arange(_plot_df.shape[0])-0.5, minor=True )
        _ax.set_xticks( np.arange( _plot_df.shape[1] ), [sample_type_display_dict[i].split( "\n" )[0] for i in _plot_df.columns] )
        _ax.set_xticks( np.arange( _plot_df.shape[1] )-0.5, minor=True )
        _ax.set_title(_x_label, fontsize=12, fontweight="medium", )

        _ax.grid( axis="both", which="minor", color="white", linewidth=0.75)

        [_ax.spines[j].set_visible( False ) for j in _ax.spines]

        _ax.tick_params( axis="x", which="both", direction="inout", length=0, labelsize=12, labeltop=True, labelbottom=False )
        _ax.tick_params( axis="y", which="both", direction="inout", length=0, labelsize=12 )

        _ax.label_outer()

    _cbar = _fig.colorbar(_im, ax=_axes[-1], ticks=bounds, shrink=0.75, extend="min" )
    _cbar.set_label('Number of samples to pool', rotation=270, labelpad=12, size=10 )
    _cbar.ax.tick_params( labelsize=10, direction="in", left=True, right=True, color="white", size=3 )
    _cbar.outline.set_visible( False )

    plt.tight_layout( w_pad=0.5)
    plt.savefig( "analysis/plots/figure5-pooling-estimates-genome.pdf" )
    plt.show()
    return


@app.cell
def _(np, plt, sample_character, sample_type_display_dict, sample_type_order):
    _col_config = [
        (0, sample_type_order[:4], "Isolates"),
        (1, sample_type_order[4:6], "APW"),
        (2, sample_type_order[6:], "Stool"),
    ]

    _fig, _axes = plt.subplots( dpi=200, figsize=(10,4), ncols=3, sharey=True, gridspec_kw={"width_ratios" : [4, 2, 4]} )

    for _ax, (_col_idx, _sample_subset, _x_label) in zip( _axes, _col_config ):
        _plot_df = sample_character[_sample_subset].astype( float )
        for _i in range( _plot_df.shape[0] ):
            for _j in range(_plot_df.shape[1]):
                _value = _plot_df.iloc[_i,_j]
                if not _value:
                    continue
                _ax.scatter([_j], [_i], marker="o", s=250, color="#66c2a5", edgecolor="black", zorder=50)
                if _x_label != "Stool":
                    _ax.scatter([_j], [_i], marker="+", s=100, color="black", zorder=100)

        _ax.set_xlim(-0.5, len( _sample_subset )-0.5 )
        _ax.set_ylim(-0.49, sample_character.shape[0]-0.51 )
        _ax.set_xticks( np.arange( _plot_df.shape[1] ), [sample_type_display_dict[i].split( "\n" )[0] for i in _plot_df.columns] )
        _ax.set_xticks( np.arange( _plot_df.shape[1] )-0.5, minor=True )
        _ax.set_xlabel(_x_label, fontsize=12, fontweight="medium" )
        _ax.tick_params( axis="x", which="both", direction="inout", length=0, labelsize=12 )
        _ax.tick_params( axis="y", which="both", direction="inout", length=0, labelsize=12 )
        _ax.grid( which="major", color="#efefef", linewidth=1 )
        _ax.grid( which="minor", color="#efefef", linewidth=0.5 )
        [_ax.spines[j].set_visible( False ) for j in _ax.spines]
        #_ax.imshow( _plot_df, aspect="auto", )

    _axes[0].set_yticks( range( sample_character.shape[0] ), sample_character.index )

    _axes[0].invert_yaxis()
    plt.tight_layout(w_pad=0.6)
    plt.savefig( "analysis/plots/figure5-sample-type-characteristics.pdf" )
    plt.show()
    return


if __name__ == "__main__":
    app.run()
