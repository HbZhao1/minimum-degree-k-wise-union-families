# Computational Supplement

## The minimum degree of k-wise union families

This repository contains **computational supporting materials only**. The manuscript PDF and LaTeX source are intentionally not included. The repository accompanies the paper *The minimum degree of k-wise union families*.

## Contents

- `supplementary_data/`: the 31 rational certificate files, two manifests, finite configuration data, binary data, and the Python/C++ verification sources.
- `verify_complete.py`: the top-level driver for the complete computational verification.
- `verify_gap_robustness.py`: the exact perturbation-margin verifier.
- `verification_logs/`: the recorded output and machine-readable summary for the supplied verification run.

## Requirements

- Python 3.10 or newer
- GCC or Clang with C++17 support (`g++` or `c++`)
- Python standard library only

No numerical optimizer, SDP solver, third-party Python package, or network connection is required. Keep Python assertions enabled; do not run Python with `-O`.

## Run the complete verification

From the repository root, run:

```bash
python3 -I -S verify_complete.py --jobs 4
```

A successful run ends with:

```text
ALL 31 CERTIFICATES AND ALL 31 STABILITY CHECKS PASSED.
```

The driver reconstructs the finite configuration data, checks all 31 rational certificate inequalities and parameter coverage, and then verifies the perturbation margins at epsilon = 2^-40.

To run only the original certificate checks:

```bash
cd supplementary_data
python3 -I -S verify_all.py --jobs 4
```

A successful run ends with:

```text
ALL 31 CERTIFICATES VERIFIED.
```

## Scope of verification

The supplied programs verify the finite certificate calculations, exact rational inequalities, configuration enumeration, parameter coverage, and stability-margin estimates. They do **not** constitute a proof-assistant formalization of the entire mathematical argument. The analytic reductions and the interpretation of the certificates are given in the accompanying manuscript, which is not hosted in this repository.

## Integrity

`SHA256SUMS.txt` lists checksums for the files in this repository (excluding the checksum file itself). `supplementary_data/HASHES.sha256` checks the files in `supplementary_data/` (excluding itself).
