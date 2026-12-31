"""Partial identification from RT4 published summary moments only (Python 3.10+).

Reads only Supplementary Table 2. Synthetic positive real-valued observations
are feasibility certificates, never inferred patient records. The article
pp. 8-9 supplies the counts and the example's SUV summaries. No digitization,
clinical limits, image counts, histogram shape, unreported precision, or
patient facts are imposed. Only aggregate summaries are printed.
"""
from pathlib import Path
from zipfile import ZipFile
from xml.etree import ElementTree as ET
from math import sqrt, ceil
from statistics import mean, stdev, pstdev, correlation
from random import Random

SUPP = Path(__file__).resolve().parent / "inputs" / "rt4_supp.docx"
HALF = .005
NAMES = ("nodes", "bone", "pooled")


def read_table(path=SUPP):
    ns = {"w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
    with ZipFile(path) as z:
        root = ET.fromstring(z.read("word/document.xml"))
    tab = root.findall(".//w:tbl", ns)[1]
    result = {"FDG": [], "RT4": []}
    for row in tab.findall("./w:tr", ns)[1:]:
        tracer, site, n, x, y = ["".join(t.text or "" for t in cell.findall(".//w:t", ns))
                                  for cell in row.findall("./w:tc", ns)]
        vals = [float(i) for z in (x, y) for i in z.split("\u00b1")]
        key = "FDG" if "FDG" in tracer else "RT4"
        assert key in tracer
        if key == "FDG":
            previous_site = site  # vertically merged with the next row
        else:
            site = site or previous_site
        assert site.startswith(("Lymph", "Bone", "All")[len(result[key])])
        result[key].append((int(n), *vals))
    assert [row[0] for row in result["RT4"]] == [109, 249, 358]
    assert [row[0] for row in result["FDG"]] == [41, 77, 118]
    return result


def values(n, total, squares, k):
    """Positive two-point realization: k smaller values, n-k larger."""
    assert 0 < k < n
    m = total / n
    a = sqrt((squares / n - m*m) / (k*(n-k)))
    out = [m - a*(n-k)]*k + [m + a*k]*(n-k)
    assert min(out) > 0
    return out


def site_groups(row, rt, j, d, two):
    # d is the degrees-of-freedom subtraction (1 for a sample SD).
    # Use latent subgroup means and SDs strictly inside the reporting bins.
    n, x, a, y, b = row
    if d == 0:
        x += (-.0045, .0045)[j]
        y += (-.0045, .0045)[j]
        a -= .0045
        b -= .0045
    elif rt:  # the unadjusted pooled RT4 TBR SD rounds to 10.67
        y += (.004, -.004)[j]
        b += .004
    # Class A represents the published 25/15 example. Its site allocation
    # and within-site moments are an arbitrary feasible split, not observations.
    # Other slots are B (high RT4 ratio), C (high FDG ratio), D-J (low both).
    if rt:
        N, A, B, na, ka = 25, 7.87, 3.16, (3, 22)[j], (2, 13)[j]
        if two:
            c, low, high, nh, kl, kh = .70, .77, 1.90, (4, 2)[j], (35, 62)[j], (2, 1)[j]
        else:
            c, low, high, nh, kl, kh = .70, .70, 1.30, (16, 17)[j], (36, 63)[j], (3, 1)[j]
    else:
        N, A, B, na, ka = 15, 4.32, 1.51, (2, 13)[j], (1, 6)[j]
        c, low, high, nh = .50, .50, 1.30, (12, 6)[j]
        kl, kh = (n-na-nh)//2, nh//2
    # Subtract A. For the two residual ratios l,h solve
    # S_l+S_h=S, l*S_l+h*S_h=T and Q_l+Q_h=Q, l^2*Q_l+h^2*Q_h=U.
    sa = na*A
    qa = na*(A*A + B*B*(N-d)/N)
    S, Q = n*x-sa, n*x*x+(n-d)*a*a-qa
    T, U = n*y-sa*c, n*y*y+(n-d)*b*b-qa*c*c
    sl, ql = (high*S-T)/(high-low), (high*high*Q-U)/(high*high-low*low)
    return ((c, values(na, sa, qa, ka)),
            (low, values(n-na-nh, sl, ql, kl)),
            (high, values(nh, S-sl, Q-ql, kh)))


def construct(groups, n_added_slots, large, rng):
    # Joint rows (slot, site, RT4 SUV, ratio, FDG SUV or None, FDG ratio or None).
    # Same slot => same denominator on each modality across both sites.
    rows = []
    for j, (gr, gf) in enumerate(groups):
        (ra, ar), (rl, lr), (rh, hr) = gr
        (fa, af), (fl, lf), (fh, hf) = gf
        af, lf, hf = af[:], lf[:], hf[:]
        for vec in (af, lf, hf):
            rng.shuffle(vec)
        # The same multisets are used in both comparisons. Only membership
        # and within-site matching may change. Slot A always has 15 in common.
        ar, lr, hr = [sorted(v, reverse=large) for v in (ar, lr, hr)]
        n_a = len(af)
        n_b = len(hr) if n_added_slots == 2 else (3, 1)[j]
        n_c = len(hf)
        n_l = len(lf) + n_c - n_b
        rows += [(0, j, x, ra, y, fa) for x, y in zip(ar, af)]
        rows += [(0, j, x, ra, None, None) for x in ar[n_a:]]
        rows += [(1, j, x, rh, y, fl) for x, y in zip(hr[:n_b], lf[:n_b])]
        rows += [(1, j, x, rh, None, None) for x in hr[n_b:]]
        rows += [(2, j, x, rl, y, fh) for x, y in zip(lr[:n_c], hf)]
        rows += [(3+i%7, j, x, rl, y, fl)
                 for i, (x, y) in enumerate(zip(lr[n_c:n_l], lf[n_b:]))]
        n_low = max(1, n_added_slots - 2)
        rows += [(2+i%n_low, j, x, rl, None, None) for i, x in enumerate(lr[n_l:])]
    return rows


def verify(rows, table, d, n_added_slots):
    sd = stdev if d else pstdev
    errors = []
    for i in (2, 4):
        tracer = "RT4" if i == 2 else "FDG"
        valid = [r for r in rows if r[i] is not None]
        for slot in range(10):
            assert len({r[i+1] for r in valid if r[0] == slot}) == 1
        for j, target in enumerate(table[tracer]):
            group = [r for r in valid if j == 2 or r[1] == j]
            x = [r[i] for r in group]
            y = [r[i]*r[i+1] for r in group]
            assert len(x) == target[0]
            errors.extend(abs(a-b) for a, b in zip((mean(x), sd(x), mean(y), sd(y)), target[1:]))
        ex = [r[i] for r in valid if r[0] == 0]
        n, m, s = (25, 7.87, 3.16) if i == 2 else (15, 4.32, 1.51)
        assert len(ex) == n and abs(mean(ex)-m) < 1e-10 and abs(sd(ex)-s) < 1e-10
    added = [r for r in rows if r[4] is None]
    assert [sum(r[1] == j for r in added) for j in range(2)] == [68, 172]
    assert len({r[0] for r in added}) == n_added_slots
    assert max(errors) < HALF-1e-9
    return max(errors)


def witnesses(table):
    # An optional check: the shared SUV pairing can even have a near-zero
    # Pearson correlation. This does not reproduce a scatterplot or its fit.
    rng = Random(10101)
    scenarios = []
    for d in (1, 0):
        for k in range(2, 11):
            groups = [(site_groups(table["RT4"][j], True, j, d, k == 2),
                       site_groups(table["FDG"][j], False, j, d, k == 2)) for j in range(2)]
            for large in (False, True):
                for _ in range(1000):
                    rows = construct(groups, k, large, rng)
                    common = [r for r in rows if r[4] is not None]
                    rho = correlation([r[2] for r in common], [r[4] for r in common])
                    if abs(rho) < .15:
                        break
                assert abs(rho) < .15
                err = verify(rows, table, d, k)
                sx, sy, fx, fy = (mean(r[i]*r[i+1] if t else r[i] for r in common)
                                  for i in (2, 4) for t in (False, True))
                assert (sx > fx) == large
                if k > 2:
                    assert (sy > fy) == large
                scenarios.append(dict(ddof=d,people=k,large=large,common_suv=[sx,fx],
                                      common_tbr=[sy,fy],pearson=rho,max_error=err))
    assert len(scenarios)==36
    return scenarios


def bounds(table):
    # For any m-subset of n measurements, between-group sum of squares
    # gives subset mean >= mu - SD_pop*sqrt((n-m)/m). Allow either SD
    # convention and conservative half-unit rounding. Cantelli also bounds
    # the count strictly above the reported comparator's upper endpoint.
    for i, name in ((1, "SUV"), (3, "TBR")):
        totals = []
        for j in range(2):
            rt, fdg = table["RT4"][j], table["FDG"][j]
            n, f = rt[0], fdg[0]
            mu, sd = rt[i]-HALF, rt[i+1]+HALF
            cutoff = fdg[i]+HALF
            floor = mu - sd*sqrt(f/(n-f))
            assert floor > cutoff
            above = max(0, ceil(n*(mu-cutoff)**2/((mu-cutoff)**2+sd**2))-f)
            print(f"{name} {NAMES[j]} RT4-only mean lower bound {floor:.6f} "
                  f"vs FDG-site ceiling {cutoff:.3f}, >= {above} RT4-only above ceiling")
            totals.append(floor*(n-f))
        print(f"{name} pooled RT4-only mean lower bound {sum(totals)/240:.6f}")


if __name__ == "__main__":
    import sys
    table = read_table(Path(sys.argv[1]) if len(sys.argv)>1 else SUPP)
    bounds(table)
    for item in witnesses(table):
        print(item)
