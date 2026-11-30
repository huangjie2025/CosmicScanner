# v2.0.0-rc2 HPC candidate scope

Code availability, historical qualification and current measurements are separate. RC2 is not a stable v2.0.0 release.

## Independent opt-in controls

Only string 1 enables the HPC options. Unset defaults to the original calculation.

| Variable | Calculation | Limits |
|---|---|---|
| COSMICSCANNER_MV_COMPAT_BLOCKED_KINSHIP | BED CFW-compatible blocked kinship | Global/LOCO retained-sample correctness fixes apply to both scalar and blocked modes; other readers keep their existing builder |
| COSMICSCANNER_REPEATABILITY_REML_CACHE | Exact identical-parameter REML evaluation cache | Exact Woodbury retained; no cross-parameter factor reuse |
| COSMICSCANNER_RRM_REUSE_GLOBAL_NULL | Record-level --rrm-loco-global-null | True LOCO retains separate chromosome fits |
| COSMICSCANNER_SSGWAS_COMPRESSED_MME_INDEX | Backsolve compressed sorted-column update lookup | Linear fallback; no matrix value, RHS or solver change |
| COSMICSCANNER_AD_SPECTRAL_SHIFT | Fixed-dominance residual-coordinate spectral reuse | Explicit opt-in; optional Linux LAPACKE; original likelihood fallback |
| COSMICSCANNER_AD_DOMINANCE_SPECTRAL_SHIFT | Fixed-residual generalized spectral reuse | Explicit opt-in; unchanged rho=1e-8, floor=1e-20 and near-tie reevaluation |

~~~bash
COSMICSCANNER_AD_SPECTRAL_SHIFT=1 COSMICSCANNER_AD_DOMINANCE_SPECTRAL_SHIFT=0 ./build/cosmicscanner --bfile data --pheno trait.txt --gwas --gwas-model additive_dominance --no-loco --threads 4 --out ad
~~~

Second-coordinate preparation can cost more than it saves when all candidates fall back. N=8192 historical evidence does not establish a universal dimension threshold. Leave the second flag off where benefit is unverified.

## Native FP64 dosage

--backsolve-dosage-csv FILE is an explicitly enabled Global Backsolve input. It preserves FP64 decimals, masks, sample/variant IDs and block order. GRM and effect backsolving use the same source. Metadata arguments and restrictions are listed in --help-all.

No dosage rounding, REF/ALT inference, or hard-call HWE filtering is silently applied to the supplied QC-passed dosage marker set. BED behavior and PGEN/BGEN restrictions are unchanged.

CSV + A22 blending is explicitly rejected: the centered preblend GRM can be singular and EBVs need not lie in its range. No pseudoinverse or ridge is introduced. The underlying preblend inversion issue can also affect existing hard-call BED A22-blending paths; retaining legacy code does not qualify that contract. Use the documented non-A22 path for this candidate. Full 6473-animal PIC Backsolve is not qualified.

## Evidence and supported scope

Historical P3.4 performance covers N=10000, Ng=5000, M=256, fixed Va=0.7/Ve=1.1, SNP pvalue=off, Linux x86_64 GCC 11.4/OpenBLAS 0.3.32, 1/4/8 threads. It does not establish AI-REML, PEV, PCG, arbitrary formats/coverage, or current RC2 speedups.

Current-sprint reports provide actual CLI results, confidence intervals, RSS, test counts and failures. Historical timings are never relabeled as new measurements. Kernel timing does not establish CLI speedup.

Linux x86_64 is the new HPC qualification platform. macOS native qualification remains uncompleted; Windows historical build support is not new native verification. No unverified binary is published.

## Build

C++17, CMake >=3.15, Eigen, OpenMP, zlib and zstd remain required. Existing BLAS/LAPACK is optional. The Linux LAPACKE full-spectrum DSYEVD helper is compiled only after a capability check. Dependencies are not upgraded.

~~~bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCOSMICSCANNER_BUILD_TESTS=OFF
cmake --build build --parallel 4
~~~

Core source is vendored in release packages; no private local submodule path is required. Use a fresh build directory when changing compiler, Eigen or BLAS.

## Exclusions

Existing G×E work is preserved. The sprint does not integrate P2.3 sparse A22, PCG substitution or Exact PEV reuse. Statistical models, convergence and tolerances remain unchanged. No GCTAg GPL code is copied.

## RC2.1 qualification scope

RC2.1 names the internal blocker-closure sprint. The proposed public prerelease remains v2.0.0-rc2 because the latest public 2.0 candidate is v2.0.0-rc1.

RRM iterative REML is unsupported in this candidate. Legacy RRM PCG environment labels do not select a PCG backend. The release claims no PCG performance qualification.

LOCO budget support is restored for the tested dominance, common-environment, G×E, maternal, single-step H-subset and SAIGE-style paths. Use 0 for unlimited caching or request a finite positive --loco-grm-cache-mib budget. The budget governs retained split matrices, and dense working matrices still need memory. Other analysis paths are outside this restoration.

The source-only archive uses the tested build profile with CTest disabled. The full validation tree and its fixture manifest support the separate CTest-enabled build. For that build, use COSMICSCANNER_BUILD_TESTS=ON and run CTest from the build directory.
