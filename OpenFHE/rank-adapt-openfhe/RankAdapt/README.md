# Rank adaptation benchmark on the MODHE OpenFHE fork

This package adds a rank-one client -> rank-r evaluator key switch and an
operation-level benchmark. It does NOT implement MLWE bootstrapping, ModRaise,
cross-rank rotations, or the complete client-server application.

## What was inspected

Repository: https://github.com/anishamukh/MODHE

- main: e3ee9e6b49004b58f486d8c8271bac5b9678f405
- DPadHE (case-sensitive): 0655728a66e408f2996fca876deda36302d7ae95
- At these commits, `openfhe-development/` is identical between branches. DPadHE
  adds `DPadHE/` and does not change this core. No branch merge is necessary.
- `src/pke/lib/keyswitch/keyswitch-mod.cpp` already generates keys with an
  A matrix of shape source-rank x target-rank and supports rectangular switching.
- `DPadHE/openfhe-dpad/src/DPadHE.cpp` demonstrates direct scheme-level calls
  and handling of module metadata. Its DPad_RankUp acts on quadratic ciphertext
  terms; it is not the client RankUp required here.
- `src/pke/lib/scheme/ckksmod/ckksmod-scheme.cpp` does not enable FHE for
  CKKSMod. Native CKKS bootstrapping cannot simply be called on DCRTModule.
- The DPad standalone CMake file assumes a different directory layout. This
  package instead uses the existing OpenFHE example build, avoiding that issue.

## Added files

- `openfhe-development/src/pke/examples/rank-adapt.h`: RankUpKeyGen and RankUp.
- `openfhe-development/src/pke/examples/rank-adapt-benchmark.cpp`: benchmark.
- `RankAdapt/run.sh`: six benchmark configurations and environment capture.
- `RankAdapt/summarize.py`: medians, quartiles, errors, payload counts, LaTeX rows.

The library itself is unchanged. The example CMake glob discovers the new .cpp.

## How the operation works

Create separate rank-one and rank-r CKKSMod contexts with identical ring degree,
Q and P primes, decomposition, scaling convention and slot count. Generate their
keys independently. In a trusted setup possessing both secrets, generate:

    auto rk = rankadapt::RankUpKeyGen(clientKeys.secretKey, serverKeys.secretKey);

The server only needs the public switching key and the incoming ciphertext:

    auto out = rankadapt::RankUp(clientCiphertext, rk);

For one decomposition digit, the switching-key decryption relation is
`b + A*s_server = P*s_client + e (mod PQ)`. KeySwitchCore computes the products,
RNS extension and modulus-down. The wrapper adds the old scalar c0 and constructs
an output ciphertext with the SERVER context and key tag. CKKS scale, slots,
noise-scale degree and level are retained.

Why not just cc->KeySwitch? The context-level wrapper expects objects in the
same context. The two contexts here have different module ranks. Moreover, this
fork's DCRTModule::ApproxModDown leaves its outer basis metadata at QP while its
contained polynomials are at Q. The adapter rebuilds the two output modules with
Q metadata. Its cost is included in the RankUp timing.

This deliberately small API supports linear rank-one ciphertexts at level zero
with the full Q basis of their context. A depth-zero context has Q=q0, so that
case is supported without dropping ciphertext towers. Arbitrary already-rescaled
ciphertexts and arbitrary cross-context transfers are outside this adapter.

## Windows + WSL + VS Code: exact steps

### 1. Prepare WSL (skip if Ubuntu/WSL is already working)

In Windows PowerShell as Administrator:

```powershell
wsl --install -d Ubuntu
```

Restart if requested, launch Ubuntu and create your Linux account. Install VS
Code on Windows and Microsoft's **WSL** extension. In PowerShell, `wsl -l -v`
shows your installed distributions and WSL version; use WSL 2 for these steps.

### 2. Install tools INSIDE Ubuntu

```bash
sudo apt update
sudo apt install -y build-essential cmake git python3 unzip
mkdir -p ~/work
cd ~/work
```

Keep this checkout under the Linux home directory, rather than /mnt/c, for build
performance. All following shell commands run in Ubuntu/WSL, not PowerShell.

### 3. Use a separate checkout, pinned to the inspected branch

```bash
git clone --branch DPadHE https://github.com/anishamukh/MODHE.git MODHE-rankadapt
cd MODHE-rankadapt
git switch -c rank-adapt-exp 0655728a66e408f2996fca876deda36302d7ae95
git submodule update --init --recursive
code .
```

VS Code should show `WSL: Ubuntu` at the bottom left. Open Terminal -> New
Terminal there: it should be a Linux shell in this repository. A fresh checkout
keeps any existing work and builds untouched. This add-on also works on the
pinned main commit because the OpenFHE trees are identical.

### Using an existing GitHub ZIP download instead of cloning

Start in the extracted repository root: the folder containing
`openfhe-development/` and `DPadHE/`. Add this package there as in step 4.
A GitHub source ZIP normally omits submodule contents and .git metadata.
For this benchmark build, with tests/Google benchmarks/tcmalloc disabled,
only the cereal submodule is required. If its header is missing:

```bash
if [ ! -f openfhe-development/third-party/cereal/include/cereal/cereal.hpp ]; then
  git clone https://github.com/openfheorg/cereal.git \
    openfhe-development/third-party/cereal
  git -C openfhe-development/third-party/cereal checkout \
    984e3f194862b17916536b5fade40cba6e47a6fe
fi
```

Continue with steps 5-7; additionally pass `-DWITH_TCM=OFF` to CMake.
Do not run `git submodule update` in a ZIP download: it is not a Git checkout.
The runner supports such folders and records the absence of Git metadata.
Record the source branch/commit separately for reproducibility.

### 4. Add the provided files

Download `rank-adapt-openfhe.zip`. It contains paths relative to the repository
root. Extract it directly into `~/work/MODHE-rankadapt`, so that the two source
files end up in `openfhe-development/src/pke/examples/`.

For example, replace WINDOWS_USER with your actual Windows user directory:

```bash
cd ~/work/MODHE-rankadapt
unzip -n /mnt/c/Users/WINDOWS_USER/Downloads/rank-adapt-openfhe.zip -d .
ls openfhe-development/src/pke/examples/rank-adapt*
```

Alternatively, run `explorer.exe .` in WSL and copy the archive's `RankAdapt`
folder and its two example files into their matching paths. No existing source
file needs replacing. Do NOT install current stock OpenFHE in place of this
fork: stock OpenFHE does not provide these DCRTModule/CKKSMod APIs.

### 5. Configure and compile

From the repository root in the VS Code WSL terminal:

```bash
cmake -S openfhe-development -B build-rankadapt \
  -DCMAKE_BUILD_TYPE=Release \
  -DBUILD_UNITTESTS=OFF \
  -DBUILD_BENCHMARKS=OFF \
  -DBUILD_EXAMPLES=ON \
  -DWITH_OPENMP=OFF \
  -DGIT_SUBMOD_AUTO=OFF \
  -DCMAKE_POLICY_VERSION_MINIMUM=3.5

cmake --build build-rankadapt --target rank-adapt-benchmark -j 2
```

The policy option supports recent CMake versions with this older fork. With
older CMake it may produce a harmless unused-variable warning. Building only
this target avoids building every OpenFHE example. No `sudo make install` or
system-wide OpenFHE installation is required. Start with -j 2 on a laptop; use
-j 1 if compilation is killed for lack of RAM.

### 6. Run a small correctness check

```bash
mkdir -p RankAdapt/local-smoke
./build-rankadapt/bin/examples/pke/rank-adapt-benchmark \
  --n 8192 --rank 2 --depth 0 --digits 1 \
  --setups 1 --trials 3 --warmup 1 \
  --csv RankAdapt/local-smoke/smoke.csv
```

Expected final message: `All correctness checks passed.` Values are randomized;
exact timings and errors will differ. A failed check exits nonzero; do not use
partial CSVs from failed runs.

### 7. Collect the six comparison rows

```bash
bash RankAdapt/run.sh
```

This runs n=16384, r=2/4/8, Q with 1 or 3 primes, 3 independent key setups,
3 discarded warmups per setup, and 20 measured trials per setup (60 per row).
It creates a NEW timestamped `RankAdapt/results-*` directory with:

- Six raw CSVs and operation logs.
- `summary.csv`: medians, quartiles, errors and sizes.
- `summary.tex`: table rows, not a complete table environment.
- `environment.txt` and `CMakeCache.txt`: software/hardware/build record.

Use the laptop plugged in, with other CPU-heavy work closed. Runs are serial;
OpenMP is disabled in this build. Record that timings were measured under WSL2,
including CPU, RAM, Windows/Ubuntu versions and the compiler. If you rerun,
keep each timestamped directory separate. The script does not upload anything.

### 8. Optional individual experiments

Full three-prime Q, rank four:

```bash
./build-rankadapt/bin/examples/pke/rank-adapt-benchmark \
  --n 16384 --rank 4 --depth 2 --digits 1 \
  --setups 3 --trials 20 --warmup 3 --csv full-r4.csv
```

Two decomposition digits, same Q:

```bash
./build-rankadapt/bin/examples/pke/rank-adapt-benchmark \
  --n 16384 --rank 4 --depth 2 --digits 2 \
  --setups 3 --trials 20 --warmup 3 --csv full-r4-digits2.csv
python3 RankAdapt/summarize.py full-r4-digits2.csv --out digits2-summary.csv
```

Changing digits also changes auxiliary P and key storage; report both. `--depth`
sets the number of Q primes minus one under FIXEDMANUAL, not a measured circuit
execution. The depth-zero case does not benchmark any multiplicative depth.

## Measurement definitions and publication interpretation

For EVERY row, client and baseline use the SAME n, Q, scaling and slot count:

- Baseline: direct public-key encryption using the rank-r MODHE public key.
- Client: public-key encryption using an independent rank-one key.
- RankUp: switch the actual client ciphertext to the rank-r secret.
- Encode is timed separately, outside Encrypt. The CSV includes both encoding
  times; add encoding if making an end-to-end client-encoding-plus-encryption claim.
- Key/context generation, decoding, verification, printing and file writing are
  outside Encrypt/RankUp timing. RankUp key generation is timed separately.
- New encryption randomness is used for every trial. The order of the two
  encryption measurements alternates. Timings use std::chrono::steady_clock.
- Timing summaries are medians of individual trials, with inclusive 25th/75th
  percentiles. Trials share one of three key setups; these are not 60 independent
  key setups. Key-generation median counts each setup once.
- Errors are maxima over all n/2 decoded REAL slots. This fork explicitly clears
  imaginary encoder inputs, so these runs must not be described as general
  complex-input accuracy tests.
- `rankup_error` is max |decoded output - input|. `rankup_delta` is max |decoded
  output - decoded client input|. The decoder adds randomized noise, so delta is
  an observed decoded discrepancy, NOT an isolated measurement of key-switch
  noise. The summary reports worst observed errors, and -log2(max error).
- A post-RankUp EvalAdd correctness check confirms server context/key-tag use.
  Multiplication/relinearization and bootstrapping are NOT evaluated here.
- Payload byte counts sum n*ceil(prime_bits/8) for every polynomial/tower. These
  are uncompressed byte-aligned coefficient payload estimates, NOT serialized
  network sizes, heap usage or process peak RAM. Ciphertext residue counts are
  2*t client versus (r+1)*t baseline/output for t Q primes. Key payload counts
  include every A/B digit in QP. Setup keys are NOT included in online upload.
- For one-prime Q, output remains at q0. RankUp does not restore levels. Do not
  claim the q0 output is ready for the same circuit as a full-Q baseline without
  subsequently bootstrapping it. Reporting full-Q baseline encryption versus
  q0 client encryption is an upload-stage comparison, with the missing bootstrap
  explicitly outside the OpenFHE measurement.
- Both contexts use HEStd_128_classic by default, fixed n, uniform ternary secrets,
  60-bit first prime, 50-bit scaling and FIXEDMANUAL. The rank-one check is kept
  enabled even when the rank-r check would allow a smaller n. We do NOT infer
  client security from target rank r. These are checks in the existing fork,
  not a new independent security analysis or production certification. In
  particular, do not silently transfer security labels from different secret
  distributions or from the Sage parameter sets.
- `--toy` disables those checks explicitly. Use it only for clearly labelled
  numerical validation; never present such runs as validated 128-bit parameters.
- One-prime and three-prime runs are separate matching-context experiments.
  They do not execute a common bootstrap or claim equal downstream functionality.

Suggested reporting scope: "We complement the SageMath bootstrapping prototype
with an operation-level C++ evaluation of client encryption and rank adaptation
using the MODHE OpenFHE fork. We separately report server-side RankUp cost and
numerical error. These measurements do not include MLWE bootstrapping."

Use a table with n, rank, Q-prime count, baseline Encrypt (ms), client Encrypt
(ms), server RankUp (ms), client payload (KiB), and maximum output error. If space
is tight, put sizes/errors in a second table or the text. Do not label the ratio
baseline Encrypt / client Encrypt as total-system or bootstrapping speedup.

## Troubleshooting

- Missing cereal headers: run `git submodule update --init --recursive` from
  the MODHE repository root, not its embedded openfhe-development directory.
- Unknown target: ensure the .cpp is in src/pke/examples and rerun cmake configure.
- Missing DCRTModule: you are compiling against stock OpenFHE or a different tree.
- Security rejection: increase n, or reduce Q/P appropriately. Do not add --toy
  merely to obtain a publishable timing at a claimed security level.
- `cc1plus` killed: retry the build with -j 1 and close memory-heavy programs.
- Can't open CSV: create its parent directory first.
- Timing noise: use the same release build and threading configuration for all
  rows, repeat the run, and inspect quartiles. No guaranteed speedup is assumed.

## Validation performed on 2026-12-01

Built on Linux using GCC 14.2.0, CMake 4.5.1, the pinned DPadHE commit above,
Release, native 64-bit arithmetic, MATHBACKEND=4, OpenMP OFF.

Passed:
- n=8192, r=2, one-prime Q, two independent key setups and three measured trials.
- n=16384, r=2, three-prime Q, two setups and three measured trials.
- n=16384, r=4, three-prime Q, TWO decomposition digits, two setups/three trials.
- Full six-row runner: n=16384, r=2/4/8, Q-prime counts 1/3, three independent
  key setups and twenty measured trials per setup in each row (360 measured
  trials total). All encryption, RankUp, metadata and post-switch addition
  checks passed.
- An undersized n=1024, full-Q configuration was rejected by the security check.

Host CPU reported AMD EPYC 9V45; these are container validation runs, NOT your
WSL/laptop measurements. Included CSVs are evidence that the implementation ran;
collect the paper's final timings on your own named machine with the commands
above. These checks do not constitute a complete cryptographic audit.
