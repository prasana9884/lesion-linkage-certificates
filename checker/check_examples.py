"""Exercise the archive checker on the two analytic examples, without MRI data."""
from copy import deepcopy
from fractions import Fraction
from pathlib import Path
import json
from audit import certify, demand, graph

SCALE = 10**6
EXPECTED = Path(__file__).resolve().parents[1] / "examples" / "expected"
CASES = {
    "names": ([[0, 6, 20], [0, 20, 40], [0, 20, 40]], (16, 18, 18)),
    "nonmonotonicity": ([[1, 2, 31], [0, 30, 60], [-8, 6, 22, 36]], (9, 9, 25)),
}


def root_supports(item):
    """Convert root-only conflicts in the synthetic tests to the archive format."""
    parsed = deepcopy(item)
    for window in parsed["private"]:
        for rival in window[5]:
            kind, groups = rival[1]
            demand(kind == "local" and all(k == 1 for k, _ in groups), "root supports required")
            rival[1] = ["g", 0, [s for _, supports in groups for s in supports]]
    return parsed


def main():
    records = json.loads((EXPECTED / "Analytic_proofs.json").read_text())
    checked = rejected = 0
    for name, (visits, cuts) in CASES.items():
        points = [
            [(i, (x * SCALE, 0, 0)) for i, x in enumerate(visit, 1)]
            for visit in visits
        ]
        edges, quotas = graph(points)
        demand(quotas == [2, 2], "quota")
        for method in "ABCD":
            proof = root_supports(records[name + "_" + method])
            result = certify(proof, edges, quotas, 1)
            endpoints = tuple(Fraction(proof[k]) / SCALE**2 for k in ("start", "end", "upper"))
            demand(endpoints == cuts and result["P"] and not result["full"], "partial profile")
            checked += 1
            # A valid cover must supply two distinct labels at every terminal cell.
            invalid = deepcopy(proof)
            leaf = invalid["cover"]
            while leaf[0] == "s":
                leaf = leaf[1][0]
            demand(leaf[0] == "v", "unexpected test record")
            leaf[1].pop()
            try:
                certify(invalid, edges, quotas, 1)
            except ValueError as err:
                demand(str(err) == "missing second answer", "different rejection")
                rejected += 1
            else:
                raise AssertionError("an incomplete vertex record passed")
        print(name, "squared start, end and cover bounds", cuts)
    demand(checked == rejected == 8, "test count")
    print("PASS. Eight partial certificates verified. Eight damaged covers rejected.")


if __name__ == "__main__":
    main()
