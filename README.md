# MLWEBootUp
This repository contains the proof-of-concept implementation of the following approaches for MLWE-CKKS:
1. Rank-adaptive encryption framework
2. Baseline bootstrapping (port from RLWE-CKKS to MLWE-CKKS domain)
3. Cross-rank optimization for the first bootstrapping after client upload

# Repository structure
Directory 1, Sage: SageMath proof of concept for rank adaptation, baseline MLWE-CKKS bootstrapping, and the cross-rank optimization for the first bootstrap after client upload.

Directory 2, OpenFHE: C++ experiments using the ModHE OpenFHE fork to compare direct rank-`r` encryption with rank-one client encryption followed by server-side RankUp.

# Requirements
SageMath
1. The implementation requires SageMath.
2. The code has been developed and tested using SageMath version 10.3 in a Conda environment under WSL.

OpenFHE
1. A C++17 compiler, such as a compatible GCC/G++ installation.
2. CMake and Make.
3. Bash and Python 3; the summary script uses only the Python standard library.
4. The third-party headers required by the included OpenFHE source, particularly cereal.

 
## How to build/run the files in SageMath
 The file names containing 'example' contain small examples for experimenting with the different constructions present in the POC. 
 
 For instance, to run a simple example for the baseline leveled ModHE scheme in a SageMath environment starting from the repo root and entering the Sage folder, run:

```text
 sage example.sage
```

Similarly, to test the rank-adaptive encryption, run:

```text
 sage boost_modhe_heaanboot_example.sage
```

File names containing 'test' have been used to report experimental measurements in the paper.

## How to configure and build/run files in OpenFHE

Starting from the repository root:

```bash
cd OpenFHE
```

The repository includes a previously generated `build-rankadapt/`
directory. CMake caches contain machine-specific paths, so preserve that
directory under another name before configuring your own build.

Run the following once when setting up a freshly downloaded copy:

```bash
if [ -d build-rankadapt ]; then
  mv build-rankadapt "build-rankadapt.saved-$(date -u +%Y%m%dT%H%M%SZ)-$$"
fi
```

Check that the benchmark sources and cereal header are present:

```bash
ls openfhe-development/src/pke/examples/rank-adapt.h
ls openfhe-development/src/pke/examples/rank-adapt-benchmark.cpp
ls openfhe-development/third-party/cereal/include/cereal/cereal.hpp
```

Configure and compile:

```bash
cmake -S openfhe-development -B build-rankadapt \
  -DCMAKE_BUILD_TYPE=Release \
  -DBUILD_UNITTESTS=OFF \
  -DBUILD_BENCHMARKS=OFF \
  -DBUILD_EXAMPLES=ON \
  -DWITH_OPENMP=OFF \
  -DWITH_TCM=OFF \
  -DGIT_SUBMOD_AUTO=OFF \
  -DCMAKE_POLICY_VERSION_MINIMUM=3.5

cmake --build build-rankadapt --target rank-adapt-benchmark -j 2
```

The policy option supports recent CMake versions when building this older
OpenFHE fork. Older CMake versions may report it as an unused variable;
that warning alone does not indicate a failed build.

If compilation runs out of memory, replace `-j 2` with `-j 1`.

## Run a small correctness check

From inside `OpenFHE/`:

```bash
mkdir -p RankAdapt/local-smoke

./build-rankadapt/bin/examples/pke/rank-adapt-benchmark \
  --n 8192 --rank 2 --depth 0 --digits 1 \
  --setups 1 --trials 3 --warmup 1 \
  --csv RankAdapt/local-smoke/smoke.csv
```

A successful run ends with:

```text
All correctness checks passed.
```

Timings and numerical errors vary between runs. This command writes to
`smoke.csv`; use another filename to preserve a previous smoke-test result.

## Run the benchmark suite

From inside `OpenFHE/`:

```bash
bash RankAdapt/run.sh
```

The script evaluates:

- Ring degree `n = 16384`.
- Target ranks `r = 2, 4, 8`.
- Ciphertext moduli containing either one or three RNS primes.
- Three independent key setups per configuration.
- Three warm-up trials and twenty measured trials per setup.

Results are saved in a new timestamped directory under:

```text
OpenFHE/RankAdapt/results-*
```
