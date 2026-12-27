"""Reproduce the finite checks in round 011. Full tables require Python 3.10+ and Node.js."""

from argparse import ArgumentParser
from hashlib import sha256
from math import isqrt
from pathlib import Path
import re
import subprocess
import sys

# Each pair of integers encloses a real interval in units of 1/S.
S = 10**9
A = isqrt(3*S*S//4)


def mul(x, y):
    p = [a*b for a in x for b in y]
    return min(p)//S, -(-max(p)//S)


def plus(x, y):
    return x[0]+y[0], x[1]+y[1]


def neg(x):
    return -x[1], -x[0]


def sub(x, y):
    return plus(x, neg(y))


def half(x):
    return x[0]//2, -(-x[1]//2)


def cosine(s):
    return isqrt(S*S-s[1]**2), isqrt(S*S-s[0]**2)+1


def ceiling(x, y, f, loss=0):
    # Upper row at x in f + Z. Bound distance to the nearest integer from above.
    lo, hi = sub(x, f)
    n = (lo+hi+S)//(2*S)
    d = min(S//2, max(abs(lo-n*S), abs(hi-n*S)))
    return y[0] + isqrt(S*S-d*d) < 3*(A+1)-loss


def exterior(h, y, f, loss):
    # The pivot has local outward coordinate -h.
    if h[0] >= S//2 or h[1] <= -S//2 or y[0] > 2*(A+1) or y[1] < A:
        return False
    ss = plus(mul(h, h), mul(y, y))
    lo, hi = max(S, ss[0]), min(3*S, ss[1])
    if lo > hi:
        return False
    v = isqrt(S**3//hi-S*S//4), isqrt(S**3//lo-S*S//4)+1
    ca = plus(mul(y, v), half(h))
    sa = sub(half(y), mul(h, v))
    if sa[0] > A+1 or sa[1] < 0 or ca[1] < S//2:
        return False
    sb = sub(mul((A, A+1), ca), half(sa))
    cb = plus(half(ca), mul((A, A+1), sa))
    return ceiling(sub(cb, h), plus(y, sb), f, loss)


def possible(t, l, r, f, loss=0):
    # First three variables are sin(theta), sin(phi), sin(psi).
    if t[0]+l[0]+r[0] >= 2*(A+1):
        return False
    ct, cl, cr = map(cosine, (t, l, r))
    if mul(ct, cl)[0]-mul(t, l)[1] > S//2 or mul(cl, cr)[0]-mul(l, r)[1] > S//2:
        return False
    h = sub(ct, cl)
    k = sub((2*S, 2*S), plus(ct, cr))
    return (ceiling(plus(h, cr), plus(plus(t, l), r), f, loss)
            and exterior(h, plus(t, l), neg(f), loss)
            and exterior(k, plus(t, r), f, loss))


def excludes_shift(h, y, f, u):
    # Prove that all outward shifts in [-1/2, u] violate separation.
    ss = plus(mul(h, h), mul(y, y))
    lo, hi = max(S, ss[0]), min(3*S, ss[1])
    v = isqrt(S**3//hi-S*S//4), isqrt(S**3//lo-S*S//4)+1
    tmax = min(A+1, sub(half(y), mul(h, v))[1])
    left, right = 0, tmax
    for _ in range(10):
        t = (left+right)//2
        si = (t, t)
        co = cosine(si)
        sb = sub(mul((A, A+1), co), half(si))
        cb = plus(half(co), mul((A, A+1), si))
        if ceiling(sub(cb, h), plus(y, sb), f):
            right = t
        else:
            left = t
    for t in (left, tmax):
        xq = sub(cosine((t, t)), h)
        yq = sub(y, (t, t))
        for shift in (-S//2, u):
            xz = 3*S//2+shift
            yz = isqrt(S*S-shift*shift)-A
            dx = max(abs(xz-x) for x in xq)
            dy = max(abs(yz-z) for z in yq)+1
            if dx*dx+dy*dy >= S*S:
                return False
    return True


def pair_failure(t, l, r, f):
    if r[0] > t[1] or not possible(t, l, r, f):
        return False
    ct, cl, cr = map(cosine, (t, l, r))
    h = sub(ct, cl)
    if h[0] <= (40 if f[0] > 0 else -40)*S//1000:
        return True
    k = sub((2*S, 2*S), plus(ct, cr))
    return not (excludes_shift(h, plus(t, l), neg(f), 7*S//100)
                and excludes_shift(k, plus(t, r), f, -6*S//100))


def certify(f, keep):
    search = [((0, A+1),)*3 + (f,)]
    count = 0
    while search:
        box = search.pop()
        count += 1
        if not keep(*box):
            continue
        width, j = max((u-l, i) for i, (l, u) in enumerate(box))
        if width <= 1:
            raise ArithmeticError(box)
        l, u = box[j]
        mid = (l+u)//2
        for part in [(l, mid), (mid, u)]:
            search.append(box[:j] + (part,) + box[j+1:])
    return count


def check_rhombi():
    f = S//5, 3*S//8
    return certify(f, possible), certify(neg(f), possible)


def check_pairs():
    f = S//8, S//5
    return certify(f, pair_failure), certify(neg(f), pair_failure)


def check_short():
    f = 3*S//8, S//2

    def short(t, l, r, phase):
        return possible(t, l, r, phase, 35*S//1000)

    return certify(f, short), certify(neg(f), short)


def check_paths():
    """Compare disjoint directed paths with bipartite matching (08, § 6)."""
    total = 0
    for n in range(1, 5):
        bits = [1 << i for i in range(n)]
        arcs = [(i, b) for i in range(n) for b in bits if b != bits[i]]
        masks = range(1 << n)
        full = masks[-1]
        for graph in range(1 << len(arcs)):
            adj = bits.copy()
            for j, (i, b) in enumerate(arcs):
                if graph & (1 << j):
                    adj[i] |= b
            neighbors = [0]
            for a in range(1, full + 1):
                b = a & -a
                neighbors.append(neighbors[a ^ b] | adj[b.bit_length()-1])
            for x in masks:
                # For each possible start, list the vertex sets of simple
                # paths ending at the first hit of X. A singleton is allowed.
                def visit(i, used):
                    if bits[i] & x:
                        yield used
                    else:
                        rest = adj[i] & ~used
                        while rest:
                            b = rest & -rest
                            yield from visit(b.bit_length()-1, used | b)
                            rest ^= b
                paths = [set(visit(i, b)) for i, b in enumerate(bits)]
                unions = [{0: 0}]
                for y in masks:
                    if y:
                        b = y & -y
                        prev = unions[y ^ b]
                        best = prev.copy()
                        for used, count in prev.items():
                            for add in paths[b.bit_length()-1]:
                                if not add & used:
                                    z = add | used
                                    best[z] = max(best.get(z, 0), count+1)
                        unions.append(best)
                    # Max independent set by choosing its left side and then
                    # every still available right vertex. No path formula here.
                    left = full ^ x
                    independent = 0
                    while True:
                        count = left.bit_count() + (full & ~(y | neighbors[left])).bit_count()
                        independent = max(independent, count)
                        if left == 0:
                            break
                        left = (left-1) & ~x
                    assert independent + max(unions[y].values()) == n
                    total += 1
    assert total == 1052740
    print("08 paths:", total)


def table(number, digest, expected):
    folder = Path(__file__).resolve().parent
    note, = (folder.parent / "rounds" / "011").glob(number + "-*.md")
    pattern = r"^(~~~|```)(python|js)\n(.*?)^\1$"
    _, lang, code = re.search(pattern, note.read_text(), re.M | re.S).groups()
    if sha256(code.encode()).hexdigest() != digest:
        raise ValueError(f"review code in {note} before updating its digest")
    command = ["node", "-"] if lang == "js" else [sys.executable, "-B", "-"]
    result = subprocess.run(command, cwd=folder, input=code, text=True,
                            check=True, stdout=subprocess.PIPE)
    assert result.stdout.split() == expected.split(), result.stdout
    print(number, result.stdout.strip().replace("\n", " / "))


def check_tables():
    table("04", "482c6c451c17ddbb4746ac5892e260badeddae14bcc76a2eb7bf18812d20d53a", """
        148/24875 26/31 17306778129/124000000000
        148/24875 5/6 572907359/4000000000
        148/24875 16/19 103084821821/760000000000""")
    table("12", "1baf6f8a6757c77da77cc8d23a3728b6eec50258e84aefbd1c7d02d8c40da8ac", """
        0 4 9141    0 8 0
        1 4 13817   1 8 14350   1 16 12474   1 32 13470
        1 64 7118   1 128 94    1 256 0
        2 4 45987   2 8 6059    2 16 132     2 32 0""")
    table("15", "08f7cd67c0c62228a3514837be613b123d11320d29f8301c1066ae208800880f",
          "2181 2147 709 14375 26723")
    table("16", "2fea754311485021e57205399a474b166a5edecf684402142eca237f3b253ed6",
          "(12439, 98133, 771099)")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--tables", action="store_true", help="also run 04, 08, 12, 15 and 16")
    args = parser.parse_args()
    for test, expected in [(check_rhombi, (35665, 426767)),
                           (check_pairs, (43039, 23397)),
                           (check_short, (8607, 12661))]:
        found = test()
        assert found == expected, found
        print(test.__name__, found)
    table("11", "1b5a12a8d779762e31661dfd44f0616727286729b64e13775c11a90acac2607f",
          "3219 7801")
    if args.tables:
        check_paths()
        check_tables()
