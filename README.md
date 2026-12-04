# The minimum degree of k-wise union families

Computational supplement for the separately distributed manuscript, PDF SHA-256
`117b5757a5fa91fc4b0ea105d81197f44fbb09640ccff0d072133a5659af9e73`.
Section 3.3 develops the finite models. Section 3.4 gives the rational certificate chain and the uniform three-wise gap used in Section 4. Appendix A describes the computational verification.

## Verify the archive and reproduce the calculation

From the root of a fresh extraction, check the distributed files against both SHA-256 lists.

```sh
sha256sum -c SHA256SUMS.txt
(cd supplementary_data && sha256sum -c HASHES.sha256)
```

Keep that extraction as the archived record. From the root of a second, writable extraction, run the driver with Python 3.10 or newer, assertions enabled, and a C++17 compiler (GCC or Clang, available as `g++` or `c++`). The calculation uses the Python standard library and can run offline.

```sh
python3 -I -S verify_complete.py --jobs 4
```

A successful run exits with status zero and prints the following final line.

```text
ALL 31 CERTIFICATES AND ALL 31 STABILITY CHECKS PASSED.
```

The driver reconstructs the finite models, tests the 31 rational certificates and their parameter coverage, and verifies the 31 stability margins at ε = 2⁻⁴⁰. In the working copy it rewrites `core_certificates.log`, `gap_robustness.log`, `gap_robustness_40.json` and `verification_summary.json` in `verification_logs/`. To capture a fresh `complete_run.log`, redirect the driver's standard output when launching the same run.

```sh
python3 -I -S verify_complete.py --jobs 4 > verification_logs/complete_run.log
```

To run only the certificate checks, use this command from the working-copy root. Its output includes the success marker `ALL 31 CERTIFICATES VERIFIED.` followed by the scope of the conclusion and elapsed time. This stage also writes `supplementary_data/verification.txt`.

```sh
(cd supplementary_data && python3 -I -S verify_all.py --jobs 4)
```

## Certificates and verification record

- In `supplementary_data/`, the ordered `certificates` list in `daykin_lit_twocolor_manifest_507_8000.json` identifies P01–P10. The `research_status` field describes the intermediate bound established by this preliminary chain. The ordered `intervals` list in `daykin_complete_coverage_manifest.json` identifies C01–C21, which finish the remaining interval cover.
- The final manifest retains the historical log name `full_verification_run.log` in `verified_log`. The corresponding certificate output in this distribution is `verification_logs/core_certificates.log`.
- `verification_logs/` contains the archived run of 4 December 2026. The driver output and both component logs accompany `verification_summary.json` (exit codes, elapsed times and log digests) and `gap_robustness_40.json` (exact rational margins).

## Source archive

The computational inputs and verifier sources match the source ZIP identified by commit `5de2884014f03fa0cd1e1c9120e5c32018b656a6` in its ZIP comment (archive SHA-256 `90ae7a7e93773f0e390e3560ae1330d502d668f62cf35730bc3cbdf97adcdab6`).
