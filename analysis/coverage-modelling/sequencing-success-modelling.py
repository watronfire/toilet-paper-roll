import marimo

__generated_with = "0.23.16"
app = marimo.App(width="medium", app_title="Sequencing success model")


@app.cell
def _():
    import marimo as mo
    import pandas as pd
    import pymc as pm
    import numpy as np
    import arviz as az
    import xarray as xr
    from scipy.special import logit, expit

    sample_type_order = ['QI', 'BI', 'FP_IS_TCBS', 'RDT_IS_TCBS', 'FP_WS_APW', 'RDT_WS_APW', 'WS_Q', 'WS_SW', 'WS_FP', 'WS_RDT']
    st_numeric = {st : i for i, st in enumerate(sample_type_order)}
    return logit, np, pd, pm, sample_type_order, st_numeric


@app.cell
def _(logit, np, pd, st_numeric):
    samples = pd.read_csv( "resources/samples.csv" )

    st_dict = {
        'RDTWS_APW' : 'RDT_WS_APW',
        'FPWS_APW' : 'FP_WS_APW',
        'RDTIS_TCBS' : 'RDT_IS_TCBS',
        'FPIS_TCBS' : 'FP_IS_TCBS'
    }

    ct = pd.read_csv( "resources/WGS-Sample-type-QPCR.csv" )
    ct["toxR"] = ct["toxR"].replace( {"XX": np.nan, "0" : np.nan} ).astype(float)
    ct["ctxA"] = ct["ctxA"].replace( {"XX": np.nan, "0" : np.nan} ).astype(float)
    ct["sample_type"] = ct["WS Qiagen"].apply( lambda x: "_".join( x.split( "_" )[1:] ) ).replace( st_dict )
    ct = ct.drop( columns=["WS Qiagen"] ).rename( columns={"Sample ID" : "sample"} )

    rare = pd.read_csv( "results/coverage_subsample.csv", header=None, names=["cell","reads", "coverage", "median_depth"])
    rare = rare.merge( samples, on="cell", how="left" ).merge( ct, on=["sample", "sample_type"], how="left" )
    rare = rare.dropna( subset=["toxR", "coverage"] )

    # This is necessary for now. The read counts for "all" are incorrect at the moment as they pull from the BAM file, which has been filtered and stuff.
    rare = rare.loc[rare["reads"].isin([100_000,250_000,500_000,1_000_000,2_500_000,5_000_000])].dropna( subset=["toxR", "coverage"] )
    rare["sample_type_numeric"] = rare["sample_type"].apply( lambda x: st_numeric[x] )
    rare["coverage"] = rare["coverage"].clip(1e-6, 1 - 1e-6)
    rare["coverage_logit"] = logit( rare["coverage"] )
    rare
    return (rare,)


@app.cell
def _(np, pm, rare, sample_type_order):
    with pm.Model(coords={"sample_type": sample_type_order}) as rarefaction_model:

        # --- Data ---
        _ct_values       = pm.Data("ct", rare["toxR"].values)
        _log_reads       = pm.Data("log_reads", np.log(rare["reads"].values))  # work on log scale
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

        rarefaction_trace = pm.sample(draws=1000, tune=5000, return_inferencedata=True, nuts_sampler="pymc" )
        rarefaction_trace = pm.compute_log_likelihood(rarefaction_trace)
        rarefaction_trace = pm.sample_posterior_predictive(rarefaction_trace, sample_vars=["y", "mu"], extend_inferencedata=True)
    return


@app.cell
def _():
    return


if __name__ == "__main__":
    app.run()
