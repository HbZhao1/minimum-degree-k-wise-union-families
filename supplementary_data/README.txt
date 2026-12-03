EXACT COMPUTATIONAL SUPPLEMENT
The minimum degree of k-wise union families

This repository contains computational supporting materials only. The manuscript PDF and LaTeX source are intentionally not included. The mathematical paper is distributed separately.

RUN THE COMPLETE VERIFICATION

Requirements: Python >= 3.10 and a GCC or Clang C++17 compiler available
as g++ or c++. From the repository root run:

    python3 -I -S verify_complete.py --jobs 4

This runs the complete reconstruction and verification of the 31 rational
certificates, followed by the exact perturbation check for all 31
certificates at epsilon = 2^-40. Successful completion exits with status
zero and ends with:

    ALL 31 CERTIFICATES AND ALL 31 STABILITY CHECKS PASSED.

To run only the 31 original certificate checks, use:

    cd supplementary_data
    python3 -I -S verify_all.py --jobs 4

Its success marker is:

    ALL 31 CERTIFICATES VERIFIED.

CONTENTS AND LABELS

P01--P10 are the ten preliminary certificates, recorded in
    daykin_lit_twocolor_manifest_507_8000.json
C01--C21 are the 21 final interval certificates, recorded in
    daykin_complete_coverage_manifest.json
Their labels and order agree with the certificate chain described in the
accompanying manuscript. The historical 507_8000 filename denotes an
intermediate bound. The sharp result uses both manifests and all 31
certificates.

This directory contains the 31 certificate JSON files, two JSON manifests,
seven Python files, two C++ files and two binary data files, together with
documentation and checksums. The programs reconstruct finite
configurations, flag counts, moment expressions and rational coefficients.
They check the parameter dependency chain, complete closed-interval
coverage and all required rational signs. The seven mixed sixth counts
obtained by subspace inversion are also checked against a separate direct
enumeration of six-circuits on every representative.

CURRENT VERIFICATION RECORD

The supplied verification record is dated 1 December 2026. Its
machine-readable summary and component logs are in the repository's
verification_logs/ directory. The recorded run checked all 31 rational
certificates and all 31 stability margins. All mathematical acceptance
checks use integers or exact rational numbers.

The analytic reductions and exact averaging identities are part of the
separately distributed manuscript. The software here verifies the finite
certificate and stability-margin assertions, not a formalization of the
entire mathematical proof.
