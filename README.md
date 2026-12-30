# Exact certificates for historical lesion linkage

This software checks when uncertainty about an earlier link can persist under bounded translation and partial matching quotas. The input to a proof check is three ordered lists of points, a marked detection in the middle list and a proposed certificate.

**Start with the two mathematical examples.** They require no medical data, network service or search solver. The same independent checker used for the saved profiles verifies the two examples from their proposed intervals and rejects copies with a missing answer.

## Quick check

Use a fresh checkout on Linux x86-64 with Python 3.12, GNU C++17 and GNU coreutils. Run these commands from the repository root.

~~~sh
sha256sum --quiet -c SHA256SUMS
sh checker/build.sh
python3 -B checker/check_examples.py
~~~

Expected final line

~~~text
PASS. Eight partial certificates verified. Eight damaged covers rejected.
~~~

The two examples have four proposed certificates each. A valid partial certificate leaves unsupported intervals unresolved. Passing this check does not imply that a search can find every transition.

| Example | Geometric question | What the first pass certifies in squared tolerance units |
| --- | --- | --- |
| 3.4 | Can merging all named predecessors hide a change of class? | Potential resolution on [16, 18) and permanent ambiguity on [18, 49]. The initial unique interval is missing from the proposed proof. |
| 3.5 | Can permanent ambiguity disappear and return? | Permanent ambiguity on [25, 49]. The earlier changes require additional reasoning. |

## Reproduce the finite solver checks

The [examples](examples) directory includes the four proposal methods, independent finite enumeration, the original mathematical test inputs and the expected outputs. In addition to the quick-check dependencies, install Bash, make, sed, tar and the GMP C++ development files. The CaDiCaL 2.2.1 sources are bundled with the MIT notice.

~~~sh
cd examples
sha256sum --quiet -c SHA256SUMS
bash build.sh
bash test.sh
~~~

The script compares five generated files byte for byte. It checks 55 fixed-pose label tasks across four methods, verifies rejected corruptions, and tests the binary label rule on all 65,536 families of subsets of four labels. These checks use synthetic mathematical inputs only. They do not measure performance on clinical data.

## Verify locally held certificates

Return to the repository root. Use this section only with the corresponding separately authorized record bundles. The source code contains no patient images, masks, observed point lists, case certificates, correspondence keys or timing logs.

* [checker](checker) implements independent graph construction, quota checks, rational exclusions, exact algebraic checks and closed-cell coverage. The implementation uses the three-visit specialization with a 2 mm translation half-width, radii from 3 to 7 mm and a quota equal to half the smaller visit count rounded up.
* [FORMAT.md](FORMAT.md) describes the verification input and interval conventions. The worked-case command expects the separately supplied sample directory. The full-study command expects the complete reduced study bundle, which is outside this repository.
* [extraction](extraction) contains local-only scripts for already authorized source data. The image pipeline has separate dependencies. A complete reconstruction of the original selected inputs from scans alone has not been demonstrated.

Use a private working directory outside the checkout for data and outputs. Build the checker as above, install its additional Python packages and select the appropriate command. Run only on trusted inputs. A file manifest can detect changes but cannot authenticate its publisher.

~~~sh
python3 -m pip install -r requirements.txt
python3 -B checker/verify.py /path/to/sample --worked
python3 -B checker/verify.py /path/to/inputs --output /new/path/verified_intervals.csv
~~~

The verifier recomputes the reported intervals and checks them against the supplied record. It leaves gaps open. The worked-case arithmetic derives the isolating bounds from the input and checks the support equation and resultant exactly. The public version omits private reporting constants and cross-checks that depend on already knowing the numerical answer. It checks the geometric conditions themselves. An independent review of the illustrated case requires its point lists and proof record.

## Scope and notices

The [source inventory](Sources.csv) and [attribution file](Attribution.txt) identify the original data releases. Read [RIGHTS.md](RIGHTS.md) for the terms applicable to the third-party code and the status of the project software. No project-wide open-source licence is specified.

The file [ESM_2.zip](ESM_2.zip) contains this source tree and its checksums, excluding the ZIP itself and its separate checksum. From a checkout, verify the ZIP with `sha256sum -c ESM_2.zip.sha256`. Keep individual observations and proofs out of public issues and pull requests.
