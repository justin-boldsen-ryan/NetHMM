
# NetHMM: Penalized Estimation in High-Dimensional Hidden Markov Models

**NetHMM** is an R package for segmenting high-dimensional time-series data using a Hidden Markov Model (HMM) with Gaussian emission distributions. It is particularly designed for detecting state-specific graphical models (networks) via $\ell_1$-penalized estimation (Graphical Lasso).

This package implements the methods described in:
*Städler, N. and Mukherjee, S. (2013). Penalized estimation in high-dimensional hidden Markov models with state-specific graphical models. Annals of Applied Statistics.*

## Key Features

*   **State-Specific Networks**: Estimates a sparse inverse covariance matrix (Gaussian Graphical Model) for each hidden state.
*   **High-Dimensional Support**: Uses $\ell_1$ penalization to handle cases where the number of variables ($p$) exceeds the sample size, or to enforce sparsity.
*   **Missing Data Handling**: Automatically handles missing data by treating rows with `NA` values as "virtual" observations (bridging the HMM chain without influencing emission estimates).

## Recent Updates (2026)

The following critical fixes have been applied to ensure compatibility with modern R environments and dependencies:

1.  **Fixed NA Handling Crash (Namespace Collision)**
    *   **Issue**: The package `mclust` (a dependency) introduced a `dmvnorm` function that masks the `mvtnorm` version. The `mclust` version crashes on `NA` values, whereas `NetHMM` relies on `mvtnorm`'s behavior of returning `NA` (which is then handled by the algorithm).
    *   **Fix**: Explicitly namespace-qualified all calls to `mvtnorm::dmvnorm` and `mvtnorm::rmvnorm` to prevent the crash.

2.  **Fixed Fortran Type Precision Errors**
    *   **Issue**: Modern R/Fortran interfaces are stricter about type safety. Passing R matrices that weren't strictly `double` precision to the Fortran backend caused `prob.trans is not double precision` errors.
    *   **Fix**: Added explicit casting `as.double()` for transition probability and emission probability matrices before passing them to the Fortran `forwardback` routine.

3.  **Numerical Stability Improvements**
    *   **Issue**: In rare edge cases (e.g., severe outliers or poor initialization), probabilities could underflow to `-Inf` in log-space, causing `NaN` propagation during scaling.
    *   **Fix**: Added checks for `-Inf` in `max.logprob` to handle underflow gracefully.

4.  **Initialization Logic Fix**
    *   **Issue**: The `hmmglasso_init` function had a bug where valid initialized parameters were overwritten with `NULL` if optional initialization arguments were not provided.
    *   **Fix**: Corrected the logic to correctly use the estimated parameters from the M-step when optional arguments are missing.
