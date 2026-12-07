# ==============================================================================
# CAULDRON - basilisk Python environment definitions
# ==============================================================================
# All Python environments used by CAULDRON are declared here at the package
# level. basilisk reads these at load time to manage isolated conda
# environments — users never interact with conda or pip directly.
#
# Naming convention: .cauldron_<tool>_env_<version_suffix>
# Increment the version suffix when package pins change so that basilisk
# creates a fresh environment rather than trying to update an existing one.
# ==============================================================================

# ── scVelo ─────────────────────────────────────────────────────────────────────
# Versions matched to a validated working environment (user's scvelo conda env).
# scVelo 0.3.3 rewrote the stochastic mode internals, resolving the numpy >= 1.24
# leastsq_generalized bug present in 0.2.x. All three modes (deterministic,
# stochastic, dynamical) work with this stack.
# legacy-api-wrap is required by scVelo 0.3.x for backward-compatibility shims.
# NOTE (2026-12-03): libexpat==2.6.1 removed from `packages`. That pin targeted
# a conda-specific forked-child-process SONAME conflict (see the old comment on
# .cauldron_celltypist_env's history, kept below for the full mechanism this
# used to work around). basilisk 1.26.0's setupBasiliskEnv() no longer creates a
# conda environment at all -- it concatenates `packages` and `pip` into one list
# (packages <- c(packages, pip)) and installs everything via
# reticulate::virtualenv_create(), a plain pip venv. libexpat has never been a
# PyPI package (it's the system Expat C library, not a Python package), so pip
# can never resolve it and env creation fails outright regardless of version.
#
# NOTE (2026-12-03): pynndescent==0.6.0 added to `pip`. basilisk 1.26.0 forced
# this env to be rebuilt from scratch for the first time since March 2026 (new
# version-keyed cache path under the conda->pip migration above) -- all
# explicitly pinned top-level versions resolved identically to the last known-
# working conda-built env, confirmed by diffing installed dist-info across both,
# but pynndescent (an unpinned transitive dep of scanpy, used for its default
# approximate KNN graph construction) had drifted from 0.6.0 (the version
# present in the last known-working env) to 0.8.0 (whatever was latest on PyPI
# at rebuild time). That drift broke sc.pp.neighbors(): AttributeError:
# 'csr_array' object has no attribute 'getnnz' inside scanpy's
# _ind_dist_shortcut (neighbors/_common.py), which assumes the sparse KNN graph
# pynndescent hands back is a scipy csr_matrix. Reproduced with both
# mode="dynamical" and mode="stochastic" -- the crash is in the shared
# neighbors() call itself, before any mode-specific branch.
# CONFIRMED (2026-12-03): this is dataset-SIZE-dependent -- pynndescent only
# switches from brute-force to its approximate NNDescent path (the one that
# returns a csr_array under 0.8.0) above a cell-count threshold; small
# synthetic repros (~2k cells) never trigger it under either version, which
# is why this looked unconfirmed initially. Verified directly at the real
# dataset's scale (~18k cells): 0.8.0 reproduces the exact crash,
# downgrading only pynndescent to 0.6.0 in the same env fixes it end to end
# (sc.pp.neighbors -> scv.pp.moments -> scv.tl.velocity -> velocity_graph).
# See TRIPODES_STATUS.txt for the full test and for why an earlier
# in-session retest of this same pin looked like a failure (short version:
# cauldron_scvelo_6 was never actually built -- the env on disk was still
# the pre-pin cauldron_scvelo_5 -- so that test silently reran against the
# old, unpinned env rather than disproving the pin).
.cauldron_scvelo_env <- basilisk::BasiliskEnvironment(
    envname  = "cauldron_scvelo_6",
    pkgname  = "CAULDRON",
    packages = c("python==3.12"),
    pip      = c(
        "scvelo==0.3.3",
        "scanpy==1.11.1",
        "anndata==0.11.4",
        "numpy==2.2.5",
        "scipy==1.15.2",
        "matplotlib==3.10.1",
        "pandas==2.2.3",
        "scikit-learn==1.5.2",
        "pynndescent==0.6.0",     # pin: see NOTE above (csr_array/getnnz crash on 0.8.0)
        "legacy-api-wrap==1.4.1"   # required by scVelo 0.3.x for backward-compat shims
    )
)

# ── CellTypist ─────────────────────────────────────────────────────────────────
# Versions from a validated working environment (Python 3.11, celltypist 1.6.3).
# celltypist pulls leidenalg, scikit-learn, and other dependencies via pip;
# pinning the three main packages is sufficient for reproducibility.
#
# HISTORICAL NOTE on libexpat (pin removed 2026-12-03): this env used to pin
# libexpat==2.6.1 to match the system libexpat1 package (Ubuntu
# 2.6.1-2ubuntu0.4) -- without the pin, conda resolved the newest libexpat
# (2.8.1, which added XML_SetAllocTrackerActivationThreshold); basilisk ran
# Python code in a forked child process, and if the parent R session had
# already loaded the system's older libexpat.so.1 (e.g. via xml2/XML/libxml2)
# before the fork, the child inherited that already-mapped library under the
# same SONAME instead of the env's own RPATH-preferred copy -- pyexpat.so then
# failed with "undefined symbol: XML_SetAllocTrackerActivationThreshold".
# Pinning the env's libexpat to the same 2.6.1 version made both copies
# ABI-compatible. That whole mechanism is conda-specific (RPATH vs an
# already-mapped SONAME in a forked child of a conda env). basilisk 1.26.0's
# setupBasiliskEnv() no longer creates a conda environment -- it concatenates
# `packages` and `pip` into one list and installs everything via
# reticulate::virtualenv_create(), a plain pip venv. libexpat has never been a
# PyPI package, so pip cannot resolve it at all now and env creation fails
# outright. Pin removed; flag if this exact symbol error resurfaces under the
# new venv-based backend, since the fix would need to look different.
.cauldron_celltypist_env <- basilisk::BasiliskEnvironment(
    envname  = "cauldron_celltypist_3",
    pkgname  = "CAULDRON",
    packages = c("python==3.11"),
    pip      = c(
        "celltypist==1.6.3",
        "scanpy==1.11.1",
        "anndata==0.11.4"
    )
)

# ── scVI ───────────────────────────────────────────────────────────────────────
# scvi-tools requires PyTorch (~1 GB); first-time setup installs the full stack.
# Versions pinned against a validated working combination for Python 3.11 /
# torch 2.2. Increment the envname suffix when pins change.
# libexpat==2.6.1 pin removed 2026-12-03 -- see .cauldron_celltypist_env's
# comment above for the full history and why it no longer works (or applies)
# under basilisk 1.26.0's pip/venv-only backend.
.cauldron_scvi_env <- basilisk::BasiliskEnvironment(
    envname  = "cauldron_scvi_2",
    pkgname  = "CAULDRON",
    packages = c("python==3.11"),
    pip      = c(
        "setuptools==69.5.1",  # provides pkg_resources, not bundled in basilisk envs
        "scvi-tools==1.2.0",
        "torch==2.2.2",
        "anndata==0.10.8",
        "scanpy==1.10.1",
        "numpy==1.26.4",
        "scipy==1.13.1",
        "pandas==2.2.2",
        "lightning==2.2.5"
    )
)
