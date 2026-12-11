# Getting started with BSync

BSync is an R implementation of Bayesian synchronisation of proxy records. We use an input record (the record we want to date or synchronise) and a target record (a proxy with an existing chronology) to estimate a new chronology for the input.

In this guide we run a depth-to-age synchronisation with a single target, NGRIP. We assume the target ages are fixed, but estimate the uncertainty in the synchronised input ages. Synchronisation with uncertainty in the target chronology (UQ) uses a different target format. The final section of this guide explains how to prepare that target when its chronology was obtained using Bacon.

## 1. Download BSync and organise the files

Download [BSync](https://github.com/maquinolopez/BSync) using **Code > Download ZIP**, and extract it. Alternatively, clone the repository in a terminal:

```bash
git clone https://github.com/maquinolopez/BSync.git
```

Extract the accompanying `Test_BSync.zip` example outside the BSync source directory. For this guide, we assume the following directory structure:

```text
BSync-tutorial/
├── BSync/
│   ├── Bsync_v4.R
│   ├── Rcpp_twalk.cpp
│   ├── targetDensity.cpp
│   ├── Bacon2BSync.R
│   └── twalk.R
└── Test_BSync/
    ├── Single_synchronization/
    │   ├── input.csv
    │   └── NGrip.csv
    └── UQ_Sync/
        ├── input.txt
        └── NGrip.txt
```

If the repository was downloaded as a ZIP, its directory may be called `BSync-main`; rename it to `BSync` or use its actual name in the paths below.

Keep the R script and both C++ files together. The source directory and data directory need not be the same. If you want to prepare a target with UQ from a Bacon chronology, also place the accompanying `Bacon2BSync.R` file in the BSync source directory. This is a separate script in the current tutorial draft, not a dependency for regular synchronisation.

| File | Purpose |
| --- | --- |
| `Bsync_v4.R` | Main R function and supporting functions. |
| `Rcpp_twalk.cpp` | C++ implementation of the t-walk MCMC sampler. |
| `targetDensity.cpp` | C++ functions used to evaluate the synchronisation model. Required even for regular synchronisation. |
| `twalk.R` | R implementation of the t-walk; the current BSync code uses the C++ implementation instead. |
| `Bacon2BSync.R` | Optional helper to convert a Bacon chronology and measured proxy data into a target with chronological uncertainty. |

The repository also contains `targetDensity.o`. It is not necessary for this workflow; Rcpp compiles the C++ source files on your computer.

All results are written to the folder that contains the input and target. We recommend keeping each analysis in a separate folder.

## 2. Install the dependencies

Install R (version 4.2 or later). In the R console, run the following once:

```r
install.packages(c("Rcpp", "KernSmooth", "coda"))
```

BSync uses Rcpp to compile the C++ files, so a working C++ compiler is required.

- **Windows:** install the appropriate version of [Rtools](https://cran.r-project.org/bin/windows/Rtools/) for your R version.
- **macOS:** install the Xcode command-line tools by running `xcode-select --install` in a terminal.
- **Linux:** install the C++ compiler and build tools using your distribution's package manager (e.g. `build-essential` on Ubuntu/Debian).

## 3. Configure BSync to find the C++ files

The current version of `Bsync_v4.R` contains paths specific to the original installation. Before running BSync for the first time, open this file in a text editor or RStudio and make the following change.

Inside the function `BSync()`, search for the line:

```r
Rcpp::sourceCpp("~/Github/BSync/targetDensity.cpp")
```

Replace it with:

```r
Rcpp::sourceCpp(file.path(twalk_fol, "targetDensity.cpp"))
```

In the repository version used for this guide, this is around line 754, under the comment `# Loads the C++ functions`. Searching for the line is preferable to relying on the line number, which may change between versions.

The t-walk is loaded through a separate function called `source_twalk()`. Its default directory is also `~/Github/BSync/`, but we will pass our own directory through the `twalk_fol` argument of `BSync()`. Therefore, there is no need to edit that default.

The t-walk loader currently constructs its path using:

```r
twalk_path <- paste0(folder, "Rcpp_twalk.cpp")
```

For this reason, `twalk_fol` must end with a slash (`/`). You may optionally replace this line with `twalk_path <- file.path(folder, "Rcpp_twalk.cpp")` to remove this requirement for the t-walk loader. We keep the final slash in the example regardless.

Save the modified R script. These changes affect only file locations, not the statistical model. No changes to the C++ code are required.

## 4. Load BSync and locate the example

Open R or RStudio. Change the first line in the code below to the location of your extracted tutorial folder. The other paths will follow from it.

```r
project_dir <- normalizePath("~/Documents/BSync-tutorial", winslash = "/",
                             mustWork = TRUE)

code_dir <- paste0(file.path(project_dir, "BSync"), "/")
data_dir <- paste0(file.path(project_dir, "Test_BSync",
                            "Single_synchronization"), "/")

# Check that all the required files exist.
stopifnot(file.exists(file.path(code_dir, "Bsync_v4.R")),
          file.exists(file.path(code_dir, "Rcpp_twalk.cpp")),
          file.exists(file.path(code_dir, "targetDensity.cpp")),
          file.exists(file.path(data_dir, "input.csv")),
          file.exists(file.path(data_dir, "NGrip.csv")))

# Load the main R function.
source(file.path(code_dir, "Bsync_v4.R"))
```

On Windows, for example, the first line could use `"C:/Users/YourName/Documents/BSync-tutorial"`. On Linux and macOS, `~` refers to your home directory.

We use absolute paths, so changing the R working directory with `setwd()` is not necessary. Use the exact capitalisation shown (R function names and Linux filenames are case-sensitive): the function is `BSync()`, the script is `Bsync_v4.R`, and the target in this example is `NGrip.csv`.

Optionally, to test that the C++ compiler is working before starting an analysis:

```r
Rcpp::sourceCpp(file.path(code_dir, "Rcpp_twalk.cpp"))
Rcpp::sourceCpp(file.path(code_dir, "targetDensity.cpp"))
```

BSync compiles or loads both files itself when called, so this test is not required.

## 5. Prepare the data

For a regular synchronisation, the input and target must each have three columns, in this order:

| Column | Input record | Target record |
| --- | --- | --- |
| Depth | Depth of each input observation. Required for depth-to-age synchronisation. | Not used for a regular target; may contain NA values. |
| Age | Age according to an existing chronology, if available. May be NA for depth-to-age synchronisation. | Age of each target observation. Required. |
| ProxyValue | Observed input proxy. | Observed target proxy. |

The files can be CSV (comma-separated) or TXT (tab-separated), both with a header. BSync renames the columns according to their position, so the names in the header can differ but the order must be correct. Do not include a separate row-number column.

### The example files

The regular example in `Test_BSync/Single_synchronization/` contains:

**`input.csv`** (210 observations):

```csv
depths_cm,age,proxy
222,,74.1453495378647
225,,74.7007116186058
228,,74.5646032406852
```

The depths are given in cm. The age column is empty because we are estimating the chronology of this record. Keep the empty column in the file; BSync still expects three columns.

**`NGrip.csv`** (2,350 observations):

```csv
depths,GICC05_kaBP,d18ONGRIP2
1,7.01,-34.685
2,7.03,-34.92
3,7.05,-34.6
```

The target ages are in kyr BP (7.01 to 53.99 kyr BP). The first column is not used.

Before running the model, read the files and check them:

```r
input_data <- read.csv(file.path(data_dir, "input.csv"))
target_data <- read.csv(file.path(data_dir, "NGrip.csv"))

head(input_data)
head(target_data)

stopifnot(ncol(input_data) == 3, ncol(target_data) == 3,
          all(is.finite(input_data[[1]])),
          all(is.finite(input_data[[3]])),
          all(is.finite(target_data[[2]])),
          all(is.finite(target_data[[3]])),
          all(diff(input_data[[1]]) > 0),
          all(diff(target_data[[2]]) > 0))

# Inspect the records before synchronising them.
par(mfrow = c(2, 1))
plot(input_data[[1]], input_data[[3]], type = "l",
     xlab = "Depth (cm)", ylab = "Input proxy")
plot(target_data[[2]], target_data[[3]], type = "l",
     xlab = "Age (kyr BP)", ylab = "NGRIP proxy")
par(mfrow = c(1, 1))
```

For other records, make sure the relevant depths or ages are increasing, that proxy values are finite and that the chronologies use the same age convention (e.g. years BP). BSync converts units but does not convert between different age reference conventions. Missing proxy values are not automatically removed.

The repository itself also contains an older example in `Example/input NGRIP/`. Its data and filenames differ from those in `Test_BSync.zip`; the following code is for the ZIP example.

## 6. Run a regular synchronisation

We will synchronise the input depths (in cm) to the NGRIP ages. The input does not have an existing chronology, so we specify the prior for the accumulation parameters ourselves. The target chronology is treated as fixed.

Run the following after completing Steps 1–5:

```r
thin <- 100
burn <- 2.0e4
iters <- 2.0e4

# For an initial installation test, you may instead use:
# thin <- 2
# burn <- 100
# iters <- 500

output <- BSync(
    Input = "input",
    Target = "NGrip",
    folder = data_dir,
    twalk_fol = code_dir,

    # Model and priors
    n_sections = 50,
    depth_to_age = TRUE,
    shape_acc = 1.5,
    mean_acc = 100,
    prior_acc_mean = FALSE,
    strength_mem = 10,
    mean_mem = 0.5,

    # Units
    depth_cm = TRUE,
    age_kyr = FALSE,
    T_age_kyr = TRUE,

    # Proxy scaling and orientation
    range_f = 1,
    normalizar = TRUE,
    verify_orientation = FALSE,
    flip_orientation = FALSE,

    # MCMC
    thin = thin,
    burn = burn,
    iters = iters,
    continue_run = FALSE,
    run = TRUE,

    # Single target without target chronology uncertainty
    uq = FALSE,
    double_target = FALSE,
    savefig = TRUE
)
```

Notice that `Input` and `Target` are the filenames **without** their extensions, not objects loaded in R. BSync reads the files from `folder`. Both `folder` and `twalk_fol` should end in `/`.

First use the smaller MCMC settings if you only want to check that installation, file loading and model execution work. This short run is not intended for scientific inference. The longer settings above are those used in the supplied R example; their adequacy must still be assessed using the MCMC output.

### What do the arguments mean?

**Model and priors**

| Argument | Meaning in this example |
| --- | --- |
| `depth_to_age = TRUE` | Estimate a chronology from the input depths. Use FALSE to synchronise an existing input age scale. |
| `n_sections = 50` | Divide the input depth range into 50 equally spaced sections. The synchronisation function is linear within each section. |
| `shape_acc = 1.5`, `mean_acc = 100` | Shape and mean of the gamma prior for the accumulation innovations; the mean is in yr/cm for this depth-to-age model. |
| `strength_mem = 10`, `mean_mem = 0.5` | Set the beta prior for the memory parameter, i.e. dependence between neighbouring accumulation parameters. Here both beta shape parameters are 5. |
| `prior_acc_mean = FALSE` | Use the specified accumulation prior rather than deriving its parameters from a previous input chronology. |

When `prior_acc_mean = TRUE` (the default) and the input has complete depth and age columns, BSync derives section-specific prior means from the slopes of the existing chronology and recalculates the gamma shape and scale. In that case, the scalar values of `mean_acc` and `shape_acc` in the call do not determine the prior. In this example the input ages are missing, so specifying FALSE makes the intended behaviour explicit.

The prior for the age at the first input depth is set automatically unless we provide `tao_mean` and `tao_sd`. For this depth-to-age example the automatic prior starts from the youngest target age. If there is independent chronological information at the last input depth, `t_last_mean` and `t_last_sd` can be supplied in years. We leave the default `t_last_mean = TRUE`, which disables this last-age likelihood contribution.

**Units and proxy values**

| Argument | Meaning in this example |
| --- | --- |
| `depth_cm = TRUE` | Input depths are in cm (FALSE means metres). |
| `age_kyr = FALSE` | Input ages, if present, are in years. Here the age column is empty. |
| `T_age_kyr = TRUE` | Target ages are in kyr; BSync multiplies them by 1,000. |
| `normalizar = TRUE` | Rescale the input and target proxies before estimating the synchronisation. |
| `range_f = 1` | Use quantile-based rescaling (the default 2.5th and 97.5th percentiles map to -1 and 1). Values outside these percentiles may fall outside this range. |
| `verify_orientation = FALSE` | Do not ask interactively whether to reverse the input proxy. |
| `flip_orientation = FALSE` | Keep the original sign of the input proxy. |

When analysing a new pair of records, we can set `verify_orientation = TRUE` and `flip_orientation = FALSE` to compare the signals interactively. If we already know the input proxy should have the opposite sign, we can use `flip_orientation = TRUE` directly; this multiplies the input proxy by -1 and skips the interactive check. This choice should be based on the physical interpretation of the proxies.

**MCMC settings**

| Argument | Meaning |
| --- | --- |
| `iters` | Number of MCMC sampling iterations to save, not the total number of t-walk moves. |
| `burn` | Burn-in setting. BSync multiplies it by the dimension of the sampled parameter vector. |
| `thin` | Thinning setting. BSync multiplies it by that same dimension to obtain the number of moves between saved draws. |
| `continue_run = FALSE` | Start the sampler from new initial points. |
| `run = TRUE` | Run the MCMC. With FALSE, BSync reads the saved parameter and energy files for the current input, target and number of sections. |
| `savefig = TRUE` | Save the results figure as a PDF. |

For the regular example, 50 sections give 53 sampled parameters (initial age, memory, 50 slopes and residual standard deviation). Thus the full settings above request 1,060,000 burn-in moves and 5,300 moves between each of the 20,000 saved draws, for a total of 107,060,000 moves. This can take considerable time. The current R script discards the first saved draw when constructing the output files and age matrices.

To inspect all the available settings, use `args(BSync)`.

## 7. Inspect the results

After the run, look in `Test_BSync/Single_synchronization/`. The following files are generated:

| File | Contents |
| --- | --- |
| `input-NGrip_50.out` | Sampled model parameters. |
| `input-NGrip_50_energy.out` | Sampled values of the MCMC objective (energy). |
| `input-NGrip_tau_50.out` | Sampled synchronised ages for each input observation. |
| `twalkstate.csv` | The last two t-walk states, used to start a subsequent run. |
| `aligment_input-NGrip.pdf` | Alignment, age-depth model and diagnostic plots (the spelling of `aligment` follows the current source code). |

Despite the `.out` extension, the three output tables are comma-separated files with headers and can be read using `read.csv()`.

The R object returned by BSync also contains the results:

```r
names(output)
dim(output$tau_mat)
dim(output$tau_by_point)
```

- `output$tau_mat`: ages at the section boundaries (51 columns for 50 sections).
- `output$tau_by_point`: ages at the original input depths (210 columns in this example).
- `output$inp`: input record used by the model after any rescaling and unit conversion.
- `output$tar`: target record used by the model, with ages in years.
- `output$breaks`: section boundaries.

Each row of the age matrices corresponds to one retained sampled chronology. The ages are in years. To calculate the posterior median and a pointwise 95% credible interval at each input depth:

```r
age_summary <- t(apply(output$tau_by_point, 2, quantile,
                       probs = c(0.025, 0.5, 0.975)))

chronology <- data.frame(
    Depth_cm = output$inp$X,
    Age_lower = age_summary[, 1],
    Age_median = age_summary[, 2],
    Age_upper = age_summary[, 3]
)

head(chronology)

write.csv(chronology, file.path(data_dir, "chronology_summary.csv"),
          row.names = FALSE)

# Retain the complete R object for further analysis.
saveRDS(output, file.path(data_dir, "bsync_output.rds"))
```

Keep the sampled chronologies, not just their pointwise summaries, if you intend to propagate chronological uncertainty into other analyses.

Before using the results, inspect the energy trace, parameter mixing, effective sample sizes and whether the alignment and inferred accumulation behaviour are plausible. For example, the saved parameter samples can be read as an MCMC object:

```r
chain <- coda::mcmc(as.matrix(read.csv(
    file.path(data_dir, "input-NGrip_50.out"))))
coda::effectiveSize(chain)
```

A large number of saved draws alone does not establish convergence.

## 8. Rerun or continue a synchronisation

If you want a new analysis, use `continue_run = FALSE`. To start from the last sampler state of the same analysis, change it to TRUE and keep the same input, target, units, priors, model structure and number of sections.

The current code overwrites the output files on each new run, even when continuing from a saved state; it does not automatically append the new draws to the previous chain. If you want to retain both runs, save copies of the existing output files or the R object before running again.

The file `twalkstate.csv` is not named after the input or target. Do not reuse it for a different analysis. For new data or different model settings, use a new directory with copies of the input and target files.

If you only want to reconstruct the plots and age matrices without rerunning the sampler, use `run = FALSE` with the same model arguments and existing parameter and energy files, or load the saved R object with `readRDS()`. Note that the current reload branch does not reconstruct the same full sampler object and reports an effective sample size under the IAT label, so use the original samples for convergence diagnostics.

## 9. Common setup problems

| Problem | What to check |
| --- | --- |
| `could not find function "BSync"` | Source `Bsync_v4.R` and check the capitalisation. |
| C++ file not found | Check `twalk_fol`, its final slash and the change in Step 3. A message about missing `twalk.R` from the current loader actually refers to `Rcpp_twalk.cpp`. |
| C++ compilation error | Check that Rcpp and a C++ compiler are installed. |
| Data file not found | Check `folder`, filename capitalisation and that extensions were omitted in the function call. |
| Incorrect column count | Check that there are exactly three columns, including the unused or empty columns. |
| Unexpected ages or accumulation rates | Check `depth_cm`, `age_kyr`, `T_age_kyr` and `prior_acc_mean`. |
| Sampler cannot initialise | Check the input range, age units, target coverage and whether the prior and starting-age constraints are compatible. |
| Long run time | Remember that both burn-in and thinning are multiplied by the number of parameters. Use the smaller settings in Step 6 to test installation first. |

## 10. Preparing a target with chronological uncertainty (UQ)

In the regular synchronisation we assume that the ages of the target record are fixed. If the target has an age-depth model with uncertainty, we can instead use the posterior distribution of its chronology to obtain an ensemble of target proxy records on a common age grid. BSync uses these records to obtain a distribution of proxy values at each target age.

The function `Bacon2BSync()`, provided in `Bacon2BSync.R`, prepares this ensemble from a Bacon run. We use the measured proxy values and the sampled age-depth models, rather than the mean or median chronology alone. Each column of the resulting ensemble comes from a single MCMC iteration.

### 10.1. Organise the files

For this example, assume that the chronology of a target core called `TargetCore` has been obtained using the R package `rbacon`. The following is a suggested directory structure. The names are illustrative; keep the actual files and directories produced by your Bacon run.

```text
BSync-tutorial/
├── BSync/
│   ├── Bsync_v4.R
│   ├── Rcpp_twalk.cpp
│   ├── targetDensity.cpp
│   └── Bacon2BSync.R
├── Bacon_runs/
│   └── TargetCore/
│       ├── TargetCore.csv
│       ├── TargetCore_proxies.csv
│       └── ... (original Bacon model and output files)
└── Test_BSync/
    └── UQ_Bacon/
        └── input.txt
```

- `TargetCore.csv` is the dating information used by Bacon.
- `TargetCore_proxies.csv` contains the measurements of the target proxy against depth.
- Keep the complete Bacon run directory, including its MCMC output files. A file containing only the mean, median and credible intervals of the age-depth model is not sufficient for this operation.
- `UQ_Bacon/` is a new BSync analysis directory. Place the record to be synchronised there, in the same three-column format used for the regular input. We use a new directory to avoid overwriting the supplied UQ example.

Install Bacon if necessary, and load it in R:

```r
# Only needed if rbacon is not already installed
install.packages("rbacon")

library(rbacon)
```

Set the paths. As in Step 4, change the first line to the location of your tutorial directory.

```r
project_dir <- normalizePath("~/Documents/BSync-tutorial",
                             winslash = "/", mustWork = TRUE)

code_dir <- paste0(file.path(project_dir, "BSync"), "/")
bacon_dir <- paste0(file.path(project_dir, "Bacon_runs"), "/")
uq_dir <- paste0(file.path(project_dir, "Test_BSync", "UQ_Bacon"), "/")
core_name <- "TargetCore"

dir.create(uq_dir, recursive = TRUE, showWarnings = FALSE)
```

If your Bacon runs are stored elsewhere, change `bacon_dir` to that directory. It is the directory containing the core folder, not the core folder itself. Change `core_name` to the name used in the original Bacon run.

### 10.2. Load the Bacon age-depth model into R

Before using `Bacon2BSync()`, the chronology must have been modelled using Bacon and the MCMC output must be available in the current R session.

There are two cases:

**A. You have just run Bacon in the current R session.**

If the model is already in memory (normally as an object called `info`), there is no need to run Bacon again. If required, call `agedepth()`. First inspect the age-depth model and make sure the MCMC has mixed adequately and that it is appropriate for your record.

**B. You have previously run Bacon, but have restarted R or the model is no longer in memory.**

Reload the existing run using `run = FALSE` (equivalently, `run = F`):

```r
Bacon(core = core_name,
      coredir = bacon_dir,
      thick = 5,
      run = FALSE)

agedepth()
```

Here, `thick = 5` is an example. Use the section thickness and any other relevant settings from your original run, including `d.min`, `d.max` and `runname` if they were specified. Use Bacon's original core directory and keep all its output files. This command loads a completed run; it does not generate new posterior samples. If the model has never been run, first fit and assess it with `Bacon(..., run = TRUE)` using the settings appropriate for the target core.

In either case, check that the correct run is now in memory:

```r
stopifnot(exists("info", envir = .GlobalEnv, inherits = FALSE))

stopifnot(!is.null(info$output),
          NROW(info$output) >= 2,
          length(info$elbows) >= 2)

info$core               # Check the name of the target core
dim(info$output)        # Rows are retained MCMC iterations
range(info$elbows)      # Modelled depth range

target_bacon <- info
```

Check that `info$core` corresponds to the intended target, especially if you have analysed several cores in the same session. Bacon can replace `info` when another core is loaded, so we save a copy as `target_bacon` and pass it to the converter explicitly. The converter needs the whole run object, including the posterior samples and model section boundaries. It does not read the Bacon output files directly.

If the checks fail, verify that the correct core, run settings and MCMC output files were loaded, then call `agedepth()` again before proceeding. See the [Bacon documentation](https://search.r-project.org/CRAN/refmans/rbacon/html/Bacon.html) and [Bacon.Age.d documentation](https://search.r-project.org/CRAN/refmans/rbacon/html/Bacon.Age.d.html).

### 10.3. Read the measured target proxy

A proxy file may contain one or more proxies measured at different depths. For this example, we use a CSV with two columns, depth and the proxy we want to use for synchronisation:

```csv
Depth,Proxy
5,-34.21
10,-34.35
15,-34.27
20,-34.33
```

These values are illustrative. Use the actual proxy measurements from your target core. The depths must be in the same units as in the Bacon model (e.g. cm) and lie within its modelled depth range. The file should not contain only the proxy values against the mean Bacon ages.

```r
proxy_data <- read.csv(file.path(bacon_dir, core_name,
                                paste0(core_name, "_proxies.csv")))

head(proxy_data)

depth <- proxy_data[[1]]
proxy <- proxy_data[[2]]
```

If the file has several proxies, select the column of the proxy you want to use instead of the second column. Make sure the selected depth-proxy pairs are numeric and finite, and that depths are unique. Resolve missing values and duplicate depths before proceeding.

### 10.4. Convert the Bacon chronology into a BSync target

Source the conversion function and run it with the target proxy and the Bacon model from the previous steps.

```r
source(file.path(code_dir, "Bacon2BSync.R"))

target <- Bacon2BSync(
    depth = depth,
    proxy = proxy,
    set = target_bacon,
    age_step = 10,
    n_draws = 1000,
    file = file.path(uq_dir, "Target.txt")
)
```

The function uses `rbacon::Bacon.Age.d()` to obtain the ages of the measured depths under the sampled age-depth models. It then interpolates the proxy for each chronology, taking into account the section boundaries of the age-depth model, so that all sampled proxy series are evaluated on the same calendar age grid.

| Argument | Description |
| --- | --- |
| `depth` | Measured depths of the target proxy. |
| `proxy` | Measured proxy values at those depths. |
| `set` | The Bacon run in memory. By default the converter looks for `info`, but here we use the saved run object `target_bacon`. |
| `age_step` | Spacing between ages on the grid, in calendar years. |
| `n_draws` | Maximum number of retained Bacon chronologies to use. If fewer are available, the function uses all available draws. |
| `age_lim` | Optional age range, in calendar years BP (e.g. `c(1000, 10000)`). It must lie within the common age range of the selected chronologies. Omit it to use the common range automatically. |
| `file` | Location and name of the TXT file to create. If omitted, the function only returns the matrix to R. |
| `overwrite` | FALSE by default. Use TRUE only if you intend to replace an existing target file. |

The grid spacing of 10 years and 1,000 chronology draws are example settings, not defaults that are necessarily appropriate for every record. A very fine grid increases the size of the file without necessarily adding information. Confirm that the Bacon ages are expressed in calendar years BP, rather than kyr or another age convention.

The current converter is intended for continuous age-depth models without hiatuses or slumps. It will use only the age interval covered by every selected chronology, avoiding extrapolation. If the common interval is too short to synchronise your record, reassess the available age coverage and model rather than filling the missing values by extrapolation.

### 10.5. Check the resulting target

The function writes `Target.txt` to the BSync analysis folder. It also returns a matrix, which we have stored in `target`.

```r
dim(target)
head(target[, seq_len(min(4, ncol(target))), drop = FALSE], 3)
range(target[, 1])

stopifnot(all(is.finite(target)),
          all(diff(target[, 1]) > 0))
```

With 1,000 available draws, the file will have 1,001 columns. The first column is the age in years BP. The remaining columns contain the proxy values corresponding to each posterior chronology. For example (illustrative values):

| Age | draw_1 | draw_2 | draw_3 |
| ---: | ---: | ---: | ---: |
| 1000 | -34.21 | -34.35 | -34.27 |
| 1010 | -34.25 | -34.38 | -34.24 |
| 1020 | -34.29 | -34.41 | -34.22 |

The TXT file has a header, as required by BSync. It is important that each column corresponds to a single chronology throughout the record. Do not sample ages independently at each measured depth, as this would lose the dependence between ages in the Bacon posterior.

To visualise the target ensemble:

```r
ages <- target[, 1]
ensemble <- target[, -1, drop = FALSE]

matplot(ages, ensemble, type = "l",
        lty = 1, col = rgb(0, 0, 0, 0.03),
        xlab = "Age (cal yr BP)", ylab = "Target proxy")

lines(ages, apply(ensemble, 1, median),
      col = "red", lwd = 2)
```

The grey lines are individual proxy trajectories based on the sampled Bacon chronologies, and the red line is their pointwise median. Check that the resulting ensemble is reasonable before proceeding.

### 10.6. Use the target in BSync

Place the input file in the same analysis directory as the newly generated `Target.txt`. Load BSync (after configuring the C++ paths in Step 3):

```r
source(file.path(code_dir, "Bsync_v4.R"))
```

Use the regular function `BSync()` with the UQ option enabled. The main differences from Step 6 are the following arguments inside the BSync call:

```r
Input = "input",
Target = "Target",
folder = uq_dir,
twalk_fol = code_dir,
uq = TRUE,
double_target = FALSE,
T_age_kyr = FALSE,
continue_run = FALSE
```

These are arguments to incorporate into a complete `BSync()` call, not a separate block to execute. As in the regular example, set the other model, prior, MCMC and input-unit arguments for your own record. In particular, `age_kyr` and `depth_cm` refer to the **input**, whereas `T_age_kyr = FALSE` refers to the target generated by the converter (already in years).

BSync uses the target ensemble to estimate a kernel density at each age on the grid. We therefore do not need to provide the mean or median target proxy record as a separate file.

### The supplied UQ example

The accompanying ZIP also contains a separate example in `Test_BSync/UQ_Sync/` with a precomputed target ensemble. It is not necessary to run Bacon or the converter again to use an already prepared UQ target.

Before preparing a full tutorial with these particular files, the supplied data need to be checked:

- `input.txt` has 366 observations. Its header indicates depth in cm. The first three ages are 0.759, 1.518 and 2.277, followed by 3036, 3794 and subsequent values up to 53450. The first three appear to be in kyr and the rest in years, but this must be confirmed before converting them. A single `age_kyr` flag cannot correct mixed units.
- `NGrip.txt` has 5,386 rows and 1,001 columns: the age grid (apparently in years) and 1,000 proxy series. It has no header. The current UQ loader uses `read.table(..., header = TRUE)`, so a header must be added to a copy of the file before it is used, or the loader must be adapted to read a headerless file. Otherwise the first data row is interpreted as a header.
- The older UQ example code uses `BSynch()` and `Bsynchv4.R`. With the current repository these are `BSync()` and `Bsync_v4.R`. The input argument must also be changed to `Input = "input"` to match the supplied folder.

We have not changed the UQ data in this draft. The Bacon example above shows how to create a new compatible target independently of these supplied files.

---

Guide based on the [BSync source code](https://github.com/maquinolopez/BSync/blob/c643b97a108147ff45933123e67c05e49d2b1bd7/Bsync_v4.R), [C++ sampler](https://github.com/maquinolopez/BSync/blob/c643b97a108147ff45933123e67c05e49d2b1bd7/Rcpp_twalk.cpp) and the supplied `Test_BSync.zip`. The paths, data format and settings were checked against those files; a complete R analysis has not yet been executed as part of the documentation review. The Bacon conversion steps were also checked against the [rbacon reference manual](https://search.r-project.org/CRAN/refmans/rbacon/html/rbacon.html) and the accompanying conversion script; the converter has not yet been tested on an actual Bacon run.
