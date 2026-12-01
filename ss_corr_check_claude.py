import numpy as np

# Quick s-s correlator exponent check from the saved Chunk 4 configs.
# CFT expectation: <s(x) s(y)> ~ chordal(x,y)^(-2 Delta_sigma), 2 Delta_sigma = 1/4.

L = 4
N = 10*L*L + 2
arms = [("uniform","exact"), ("uniform","affine"), ("optimized","exact"), ("optimized","affine")]

print("arm                     2*Delta (full)   2*Delta (chordal<1)   expect 0.25")
for (g, c) in arms:
    r = np.loadtxt("vertices_{}_L{}.dat".format(g, L))
    txt = open("configs_{}_{}_L{}.dat".format(g, c, L)).read().split()
    M = len(txt)
    raw = np.frombuffer("".join(txt).encode(), dtype=np.uint8).reshape(M, N).astype(np.float64)
    S = 2.0*(raw - 48.0) - 1.0
    corr = (S.T @ S) / M

    diff = r[:, None, :] - r[None, :, :]
    D = np.sqrt((diff*diff).sum(-1))
    iu = np.triu_indices(N, k=1)
    dd = D[iu]
    cc = corr[iu]

    ok = (cc > 0.0) & (dd > 0.0)
    x = np.log(dd[ok])
    y = np.log(cc[ok])
    slope_full, _ = np.polyfit(x, y, 1)

    near = ok & (dd < 1.0)
    xn = np.log(dd[near])
    yn = np.log(cc[near])
    slope_near, _ = np.polyfit(xn, yn, 1)

    print("{:20s}   {:8.4f}         {:8.4f}".format(g + "/" + c, -slope_full, -slope_near))
