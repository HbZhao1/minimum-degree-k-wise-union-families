COMPUTATIONAL INPUTS AND VERIFIERS
The minimum degree of k-wise union families

This directory contains 31 rational certificate files, two JSON manifests,
seven Python files, two C++ sources and two binary data files. In the
order used in Section 3.4 of the manuscript:

  P01--P10   certificates list in daykin_lit_twocolor_manifest_507_8000.json
  C01--C21   intervals list in daykin_complete_coverage_manifest.json

The verifier reconstructs configurations, flag counts, moment expressions
and rational coefficients. It checks the parameter dependencies, complete
closed-interval coverage and the required rational signs. A separate
six-circuit enumeration checks the seven mixed sixth counts on every
representative.

To reproduce the complete calculation, follow ../README.md. From the root
of a writable extraction, the complete driver runs both stages and prints
this final line on success:

    ALL 31 CERTIFICATES AND ALL 31 STABILITY CHECKS PASSED.

To verify the P01--P10 and C01--C21 inequalities on their own, run the
following from this directory:

    python3 -I -S verify_all.py --jobs 4

A successful run prints the marker below, followed by its mathematical
conclusion and elapsed time, and writes verification.txt here.

    ALL 31 CERTIFICATES VERIFIED.

HASHES.sha256 covers the other 46 files distributed in this directory.
VERIFIED_ENVIRONMENT.txt describes the archived run. The component logs
and exact stability report are in ../verification_logs/.
