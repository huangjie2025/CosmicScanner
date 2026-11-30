# CosmicScanner

CosmicScanner is a C++17 command-line toolkit for mixed-model genome-wide association analysis.

**Candidate under qualification: v2.0.0-rc2.** This is not a stable release. RC1 remains available as an archived pre-release; its binaries are not relabeled as RC2.

[Official website](https://unique-trifle-156783.netlify.app/) · [HPC scope and independent switches](docs/HPC_RC2_SCOPE.md) · [Supported modes](docs/SUPPORTED_MODES.md) · [Changelog](CHANGELOG.md)

## Models and boundaries

| Model | Scope |
|---|---|
| Single-trait Gaussian LM/LMM | Documented additive Global/LOCO configurations |
| a+d+A+D | Separate marker additive/dominance effects and additive/dominance polygenic kernels; opt-in exact spectral coordinate reuse with original fallback |
| Multi-trait mvLMM | BED within documented scope; scalar/blocked CFW-compatible kinship share retained-sample correctness fixes |
| Repeatability | Exact record-level Woodbury calculations; optional identical-parameter REML cache |
| Random regression | Experimental longitudinal models; optional shared global null only for record-level global-null commands, never true LOCO |
| Single-step Backsolve | Existing model, tuning/blending and solver retained; optional compressed sorted-column MME index lookup |
| Native fractional dosage | Opt-in FP64 CSV Global fixed-variance LDLT Backsolve; CSV + A22 blending is rejected |
| G×E and other existing methods | Existing model-specific support boundaries remain in force |

An available command does not establish statistical calibration for every format or study design. Native fractional dosage is not a general PGEN/BGEN support expansion. No full 6473-animal PIC qualification is claimed.

## Build from source

RC2 uses source-first distribution. No new precompiled binary is offered without platform-specific qualification. Release source includes libCosmicCore without a private submodule dependency.

Requirements: CMake >=3.15, C++17 compiler, Eigen, OpenMP, zlib and zstd; optional BLAS/LAPACK. The Linux full-spectrum DSYEVD helper is enabled only after a LAPACKE capability check. No dependency upgrade is required.

~~~bash
git clone https://github.com/huangjie2025/CosmicScanner.git
cd CosmicScanner
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCOSMICSCANNER_BUILD_TESTS=OFF
cmake --build build --parallel 4
./build/cosmicscanner --version
~~~

The new HPC qualification environment is Linux x86_64 GCC 11.4/OpenBLAS pthread. macOS native qualification is incomplete. Existing Windows/macOS packages belong to RC1 and do not establish RC2 qualification.

## Explicit optimization switches

All new HPC switches default OFF. Only string 1 enables them. See [the scope matrix](docs/HPC_RC2_SCOPE.md) for six independent controls and fallback behavior.

~~~bash
COSMICSCANNER_AD_SPECTRAL_SHIFT=1 COSMICSCANNER_AD_DOMINANCE_SPECTRAL_SHIFT=0 ./build/cosmicscanner --bfile data --pheno trait.txt --gwas --gwas-model additive_dominance --no-loco --threads 4 --out ad
~~~

The second AD coordinate may add preparation cost when protection rejects every fast candidate. There is no automatic sample-size threshold. Neither numerical protection nor convergence standards are relaxed.

## Documentation and reproducibility

[English manual](docs/USER_MANUAL_EN.md) · [Chinese manual](docs/USER_MANUAL_CN.md) · [English CLI guide](docs/CLI_GUIDE_EN.md) · [Chinese CLI guide](docs/CLI_GUIDE_CN.md)

Use --help-all for the executable's options. Preserve the exact version, source/ELF checksum, command, settings and diagnostics with each analysis. Historical benchmark evidence is labeled by its original version and scope; it is not a current RC2 measurement.

## Archives and citation

[RC1 pre-release and platform packages](https://github.com/huangjie2025/CosmicScanner/releases/tag/v2.0.0-rc1) retain their own provenance and SHA256. RC2 source qualification does not retroactively rebuild those binaries.

Cite the software repository, version and checksum using [CITATION.cff](CITATION.cff). No new manuscript DOI is claimed.

## Support and license

Report issues using the [public tracker](https://github.com/huangjie2025/CosmicScanner/issues) with a small synthetic reproducer. CosmicScanner uses the [MIT license](LICENSE); third-party licenses remain unchanged. No GCTAg GPL source is imported.

The source-only archive uses the tested build profile with CTest disabled. The full validation tree and its fixture manifest support the separate CTest-enabled build. For that build, use COSMICSCANNER_BUILD_TESTS=ON and run CTest from the build directory.
