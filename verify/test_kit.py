"""Tests of the verification kit: rows broken on purpose must fail the check they break, and only that one.

    python3 verify/test_kit.py [FRAMES_BINARY [EXTREMAL_BINARY]]

Builds the broken rows from the first rows of data/sample/lattices.jsonl in a temporary directory and runs kit.py on
each file. With FRAMES_BINARY (frames.c compiled) it also checks that frames rejects a lattice with roots and one
with a wrong a, and that identify.py gives the same fingerprint in very skew bases. With EXTREMAL_BINARY (extremal.c compiled) every case runs again with --fast. Use "-" as FRAMES_BINARY to skip frames. Needs the Python standard library only; takes about a minute."""
import copy
import json
import random
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
SAMPLE = HERE.parent / "data/sample/lattices.jsonl"
sys.path.insert(0, str(HERE.parent / "data"))
import check_rows  # noqa: E402
import kit  # noqa: E402

E8 = [[2, -1, 0, 0, 0, 0, 0, 0], [-1, 2, -1, 0, 0, 0, 0, 0], [0, -1, 2, -1, 0, 0, 0, -1], [0, 0, -1, 2, -1, 0, 0, 0],
      [0, 0, 0, -1, 2, -1, 0, 0], [0, 0, 0, 0, -1, 2, -1, 0], [0, 0, 0, 0, 0, -1, 2, 0], [0, 0, -1, 0, 0, 0, 0, 2]]


def lower(G):
    return [G[i][j] for i in range(32) for j in range(i + 1)]


def hidden_roots(steps=80, seed=29):
    """E8^4 in a scrambled basis: no basis vector is a root, but the lattice has 960 roots"""
    G = [[E8[i % 8][j % 8] if i // 8 == j // 8 else 0 for j in range(32)] for i in range(32)]
    rng = random.Random(seed)
    for _ in range(steps):            # G -> U^T G U for elementary U: column i += c column j, row i += c row j
        i, j = rng.sample(range(32), 2)
        c = rng.choice((-1, 1))
        for r in G:
            r[i] += c * r[j]
        G[i] = [a + c * b for a, b in zip(G[i], G[j])]
    if min(G[i][i] for i in range(32)) < 4 or check_rows.bareiss(G)[1][-1] != 1:
        raise RuntimeError("scrambling failed to hide the roots; change the seed")
    return G


def run(rows, *options):
    with tempfile.TemporaryDirectory() as d:
        f = Path(d) / "rows.jsonl"
        f.write_text("".join(json.dumps(r, separators=(",", ":")) + "\n" for r in rows))
        out = subprocess.run([sys.executable, str(HERE / "kit.py"), "--provisional", "--jobs", "2", *options, str(f)],
                             capture_output=True, text=True)
    # Do not mistake a crash or silent truncation for the expected rejection.
    if ("Traceback" in out.stderr or
            f"INFO 0 input: {len(rows)} rows in 1 file(s)" not in out.stdout.splitlines() or
            not any(line.startswith("INFO verdict: ") for line in out.stdout.splitlines())):
        print(f"unexpected report (exit {out.returncode}):\n{out.stdout}\n{out.stderr}", flush=True)
        return -1, set()
    return out.returncode, {line.split()[1] for line in out.stdout.splitlines() if line.startswith("FAIL ")}


def main(args):
    rows = [json.loads(line) for line in SAMPLE.read_text().splitlines()]
    trivial = rows[0]
    special = next(r for r in rows if r["aut_order"] == 8)
    base = [trivial, special]
    cases = []

    def case(name, broken, expect, *options):
        cases.append((name, broken, expect, options))

    case("unchanged", base, set(), "--partial")
    r = copy.deepcopy(trivial)
    r["gram_lower"] = lower(hidden_roots())
    case("E8^4 in a scrambled basis (roots not in the basis)", [r, special], {"1"}, "--partial")
    r = copy.deepcopy(trivial)
    r["gram_lower"][0] = 6
    case("G[1,1] = 6 (det != 1)", [r, special], {"1"}, "--partial")
    r = copy.deepcopy(trivial)
    r["gram_lower"][0] = -4
    case("G[1,1] = -4 (not positive definite)", [r, special], {"1"}, "--partial")
    r = copy.deepcopy(trivial)
    r["gram_lower"][2] = 3
    case("G[2,2] = 3 (not even)", [r, special], {"1"}, "--partial")
    r = copy.deepcopy(trivial)
    r["a"][1] += 2
    r["a"][0] -= 4
    case("a changed, sum k a_k kept (fingerprint wrong)", [r, special], {"2"}, "--partial")
    case("a row twice", [trivial, trivial, special], {"2", "0"}, "--partial")
    r = copy.deepcopy(special)
    r.update(aut_order=2, label=r["label"].replace("32.8.", "32.2.", 1))
    for field in ("generators", "label_v2", "small_group_id", "group_name"):
        r.pop(field, None)
    r.update(two_rank=1, element_types=[])
    s2 = copy.deepcopy(special)
    s2["label"] = s2["label"].rsplit(".", 1)[0] + ".999999"   # another label, so that only the fingerprint repeats
    case("aut_order 2 with the fingerprint of a row with aut_order 8", [r, s2], {"2", "3"}, "--partial")
    r = copy.deepcopy(special)
    r.update(aut_order=16, label=r["label"].replace("32.8.", "32.16.", 1))
    # Keep metadata consistent with the false order so that the orbit test, not group_problems, fails.
    r["label_v2"] = r["label_v2"].replace("32.8.", "32.16.", 1)
    r.pop("small_group_id", None)
    r.pop("group_name", None)
    assert not check_rows.group_problems(r)
    case("aut_order 16 for a group of order 8", [trivial, r], {"3"}, "--partial")
    r = copy.deepcopy(special)
    r["generators"][0][0][0] += 1
    case("a generator that is not an isometry", [trivial, r], {"3"}, "--partial")
    case("unchanged, the orbit after the main pass (--later 4)", base, set(), "--partial", "--later", "4")
    r = copy.deepcopy(special)
    r.update(aut_order=16, label=r["label"].replace("32.8.", "32.16.", 1))
    r["label_v2"] = r["label_v2"].replace("32.8.", "32.16.", 1)
    r.pop("small_group_id", None)
    r.pop("group_name", None)
    case("aut_order 16 for a group of order 8, the orbit after the main pass", [trivial, r], {"3"}, "--partial",
         "--later", "4")
    case("not the full list, without --partial", base, {"0", "4"})
    case("rows in the wrong order, without --partial", [dict(special, number=1), dict(trivial, number=2)], {"0", "4"})

    def mutation(name, row, field, value, expect={"3"}):
        r = copy.deepcopy(row)
        if value is ...:
            del r[field]
        else:
            r[field] = value
        # Include a good row on either side to detect silent truncation.
        good = [x for x in rows if x["label"] != row["label"]][:2]
        case(name, [good[0], r, good[1]], expect, "--partial")

    mutation("missing number", trivial, "number", ..., {"0"})
    mutation("number zero", trivial, "number", 0, {"0"})
    mutation("number not an integer", special, "number", "1", {"0"})
    mutation("missing two_rank (trivial)", trivial, "two_rank", ...)
    mutation("wrong two_rank (trivial)", trivial, "two_rank", 2)
    mutation("two_rank wrong type", trivial, "two_rank", "1")
    mutation("two_rank null (nontrivial)", special, "two_rank", None)
    mutation("missing element_types", trivial, "element_types", ..., {"0"})
    mutation("unknown element_types", trivial, "element_types", ["unknown"])
    mutation("duplicate element_types", special, "element_types", ["square-minus-1"] * 2)
    mutation("element_types not list", special, "element_types", "square-minus-1")
    mutation("element_types nested list", special, "element_types", [[]])
    mutation("odd prime for order 2", trivial, "element_types", ["odd-prime"])
    mutation("square-minus-1 for order 2", trivial, "element_types", ["square-minus-1"])
    mutation("small_group_id order mismatch", special, "small_group_id", [4, 1])
    mutation("small_group_id empty", special, "small_group_id", [])
    mutation("small_group_id null", special, "small_group_id", None)
    mutation("small_group_id number zero", special, "small_group_id", [8, 0])
    mutation("small_group_id forbidden for order 2", trivial, "small_group_id", [2, 1])
    mutation("group_name wrong type", special, "group_name", 17)
    mutation("group_name forbidden for order 2", trivial, "group_name", "C2")
    mutation("aut_order zero", trivial, "aut_order", 0)
    mutation("aut_order odd", trivial, "aut_order", 3)
    mutation("aut_order boolean", trivial, "aut_order", True)
    r = copy.deepcopy(special)
    del r["two_rank"]
    case("missing two_rank (nontrivial)", [trivial, r], {"3"}, "--partial")
    bw = next(r for r in rows if "BW32" in r["names"])
    case("BW32", [bw], set(), "--partial")
    mutation("BW32 without generators in the list", bw, "generators", [])
    minus = [[-int(i == j) for j in range(32)] for i in range(32)]
    mutation("BW32 with -1 as the only generator", bw, "generators", [minus])
    # the reflection in the first basis vector b: x -> x - 2 (x, b)/(b, b) b with (b, b) = 4 keeps the form, but has
    # entries +-1/2 and does not map the lattice to itself
    G = check_rows.gram(bw)
    assert G[0][0] == 4 and any(x % 2 for x in G[0])
    half = [[int(i == j) - (G[0][j] / 2 if i == 0 else 0) for j in range(32)] for i in range(32)]
    assert check_rows.is_isometry(half, G)
    mutation("BW32 with a half-integral isometry as generator", bw, "generators", [half])
    r = copy.deepcopy(special["generators"])
    r[0][0][0] = float(r[0][0][0])
    mutation("a generator with an entry that is not an integer in JSON", special, "generators", r)
    r = copy.deepcopy(special["generators"])
    r[0].pop()
    mutation("a generator with 31 rows", special, "generators", r)
    mutation("a generator that is not a list", special, "generators", special["generators"] + [1])
    mutation("generators null (nontrivial)", special, "generators", None)
    mutation("label_v2 with another order", bw, "label_v2", "32.4.1")
    mutation("label_v2 without a number", special, "label_v2", "32.8")
    mutation("label_v2 not a string", special, "label_v2", 8)
    other = copy.deepcopy(next(r for r in rows if r["aut_order"] == 4))
    twin = copy.deepcopy(next(r for r in rows if r["aut_order"] == 4 and r["label"] != other["label"]))
    twin["label_v2"] = other["label_v2"]
    case("label_v2 in two rows", [other, trivial, twin], {"3"}, "--partial")
    r = copy.deepcopy(special)
    del r["two_rank"]
    r["element_types"] = []
    case("nontrivial element_types cannot be empty", [r], {"3"}, "--partial")
    r = copy.deepcopy(trivial)
    del r["two_rank"]
    case("first row invalid, second row valid", [r, special], {"3"}, "--partial")
    case("empty input", [], {"0"}, "--partial")
    r = copy.deepcopy(next(r for r in rows if r["aut_order"] == 4 and r["two_rank"] == 2))
    r["element_types"].append("square-minus-1")
    case("Sylow 2 elementary abelian cannot have order 4 element", [r], {"3"}, "--partial")
    r = copy.deepcopy(next(r for r in rows if r["aut_order"] == 24))
    r["element_types"] = ["odd-prime"]
    case("unique involution and 4 divides order forces square-minus-1", [r], {"3"}, "--partial")
    # Unknown checker message must never raise StopIteration.
    assert kit.check_of("diagnostic from a future checker") == 0

    failed = 0
    for fast in ([()] + ([("--fast", args[1])] if len(args) > 1 else [])):
        for name, broken, expect, options in cases:
            code, got = run(broken, *options, *fast)
            ok = got == expect and code == int(bool(expect))
            failed += not ok
            print(f"{'ok  ' if ok else 'FAIL'} {name}{' (--fast)' if fast else ''}: failing checks "
                  f"{sorted(got) or 'none'}, expected {sorted(expect) or 'none'}, exit {code}", flush=True)
    if len(args) > 1:
        e8 = [[E8[i % 8][j % 8] if i // 8 == j // 8 else 0 for j in range(32)] for i in range(32)]
        rows = [json.loads(line) for line in SAMPLE.read_text().splitlines()]
        mats = [check_rows.gram(r) for r in rows] + [e8, hidden_roots()]
        text = "".join(" ".join(map(str, r)) + "\n" for G in mats for r in G)
        got = subprocess.run([args[1]], input=text, capture_output=True, text=True).stdout.splitlines()
        want = ["ok"] * len(rows) + ["norm 2"]
        ok = got[:-1] == want and got[-1] in ("norm 2", "overflow")
        failed += not ok
        print(f"{'ok  ' if ok else 'FAIL'} extremal: ok for the {len(rows)} sample rows, norm 2 for E8^4, "
              f"{got[-1]} for E8^4 in a scrambled basis", flush=True)

    if args and args[0] != "-":
        frames = args[0]
        e8 = [[E8[i % 8][j % 8] if i // 8 == j // 8 else 0 for j in range(32)] for i in range(32)]
        for name, G, want in (("frames rejects E8^4", e8, "error"),
                              ("frames recomputes a of the first sample row", check_rows.gram(trivial), trivial["a"])):
            text = "\n".join(" ".join(map(str, r)) for r in G) + "\n"
            got = json.loads(subprocess.run([frames, "4"], input=text, capture_output=True, text=True).stdout)
            ok = ("error" in got) if want == "error" else got.get("a") == want
            failed += not ok
            print(f"{'ok  ' if ok else 'FAIL'} {name}: {got}", flush=True)
        # identify.py must not depend on the basis: b_1 -> b_1 + 10000 b_2, and a dense change of basis.
        G = check_rows.gram(trivial)
        skew = [[int(i == j) for j in range(32)] for i in range(32)]
        skew[0][1] = 10000
        dense = [[int(i == j) + 3 * (j > i) * ((i * j) % 5 - 2) for j in range(32)] for i in range(32)]
        bases = [[[sum(U[i][k] * G[k][m] * U[j][m] for k in range(32) for m in range(32) if U[i][k] and U[j][m])
                   for j in range(32)] for i in range(32)] for U in (skew, dense)]
        for name, M, want in (("b_1 + 10000 b_2 for b_1", bases[0], trivial["fingerprint"]),
                              ("a dense unitriangular change of basis", bases[1], trivial["fingerprint"]),
                              ("E8^4", e8, "error"),
                              ("-G", [[-x for x in r] for r in G], "not positive definite")):
            got = subprocess.run([sys.executable, str(HERE / "identify.py"), frames, "4"], input=json.dumps(M),
                                 capture_output=True, text=True)
            first = got.stdout.strip() + got.stderr.strip()
            ok = want in first and got.returncode == int(want != trivial["fingerprint"])
            failed += not ok
            print(f"{'ok  ' if ok else 'FAIL'} identify.py, {name}: {first[:60]}", flush=True)
        try:
            import numpy  # noqa: F401
        except ImportError:
            print("skip identify.py without FRAMES: NumPy is not installed", flush=True)
        else:                                    # frames.py (NumPy) instead of the compiled frames.c
            got = subprocess.run([sys.executable, str(HERE / "identify.py")], input=json.dumps(bases[0]),
                                 capture_output=True, text=True)
            first = got.stdout.strip() + got.stderr.strip()
            ok = trivial["fingerprint"] in first and got.returncode == 0
            failed += not ok
            print(f"{'ok  ' if ok else 'FAIL'} identify.py with frames.py, b_1 + 10000 b_2 for b_1: {first[:60]}",
                  flush=True)
        code, got = run([trivial], "--partial", "--frames", frames, "--recompute", "1", "--threads", "4")
        r = copy.deepcopy(trivial)
        r["a"][1] += 2
        r["a"][0] -= 4
        r["fingerprint"] = check_rows.fingerprint(r["a"])
        code2, got2 = run([r], "--partial", "--frames", frames, "--recompute", "1", "--threads", "4")
        ok = (code, got, code2, got2) == (0, set(), 1, {"2"})
        failed += not ok
        print(f"{'ok  ' if ok else 'FAIL'} --recompute: a consistent row passes, a row with a wrong a (fingerprint "
              f"recomputed from the wrong a) fails check 2: {sorted(got)} {sorted(got2)}", flush=True)
    print(f"{failed} failed")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
