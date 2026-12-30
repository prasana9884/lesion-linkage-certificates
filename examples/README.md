# Finite tests of the four proposal methods

This directory contains data-independent tests. See ../RIGHTS.md for licensing information. Keep third-party notices. The CaDiCaL 2.2.1 source distribution is accompanied by its MIT notice. GMP 6.3.0 is a separate dynamic system dependency under LGPL v3 or later or GPL v2 or later. No GMP library or compiled research binary is bundled.

Build in an empty private directory on Linux x86-64 with GNU C++ 14.2.0, GNU make, Bash, GNU coreutils, sed, tar, the GMP C++ headers and Python 3.12.16 with assertions enabled. The binary comparisons concern the pre-existing finite mathematical examples only.

    sha256sum --quiet -c SHA256SUMS
    bash build.sh
    bash test.sh

The native solvers, Python geometry and certificate checks are identical to their locked sources. The MRI loader in data.py is removed and raises on invocation. The graph construction routine remains byte-identical. This subset has no timing driver and cannot replay the MRI campaign. The two counterexamples are mathematical constructions from the audit. They are not medical data. Compare recomputed files in results with the five supplied items in expected. Passing those checks demonstrates finite agreement only.
