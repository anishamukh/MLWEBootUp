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
 
 For instance, to run a simple example for the baseline leveled ModHE scheme in a SageMath environment, run:

```text
 sage example.sage
```

Similarly, to test the rank-adaptive encryption, run:

```text
 sage boost_modhe_heaanboot_example.sage
```

File names containing 'test' have been used to report experimental measurements in the paper.
