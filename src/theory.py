"""Theory of the age (T) and length of true runs of homozygosity under the simulation model: monogamous couples,
a fraction C of couples formed between full first cousins, and a population size that may change every generation.

Distributions of T (generations back to the common ancestor of the two genomes of an individual):

- `P_T_drift`: discrete coalescent with rate 1/(2 N1) from generation 1 and 1/(2 N0) beyond the change of size. It
  allows T = 1, which is impossible without selfing, and has no systematic consanguinity (drift-only baseline).

- `P_T_chain`: backward Markov chain on the pedigree of the SLiM model (slim/escenario.slim, slim/escenario_genoma.slim):
  * generation x has N_x individuals and N_x / 2 monogamous couples; each child comes from a couple of the previous
    generation chosen at random, so two individuals of generation x are full sibs with probability 2 / N_{x-1};
  * a fraction c_x of the couples formed among the individuals of generation x are full first cousins
    (C from generation `FIRST_COUSIN_GEN` onwards, i.e. SLiM tick 3, unless given generation by generation);
  * the sampled generation g = 0 are the children of the founders (SLiM tick 1); the founders are g + 1 generations
    back from an individual of generation g, and their genomes come from the msprime recapitation (coalescent with N0).
  States of the pair of lineages at each generation t backwards:
    I    both lineages in the same individual, in different genomes (t = 0: the individual itself);
    S    in the two members of a couple (spouses);
    R    in two individuals with no known relationship (different couples);
    B    in two full sibs;
    K    in two full first cousins who are not a couple. K arises through the parents who are sibs and also through
         the spouses of sibs ("in-law" route: the spouse of a sib is, with probability c, a first cousin of the other
         sib). `inlaws=False` drops this route.

- `n_class` and `T_given_L`: expected number of ROH per length class and quantiles of T given the length, for the
  genome as one block or piece by piece (chromosome ends and masked regions cut the segments; `pieces` in cM).

- `fraction_by_age`: expected fraction of the genome identical by descent per age class.
"""
import numpy as np

FIRST_COUSIN_GEN = 1   # first generation (sample g) whose couples can be first cousins: SLiM tick 3 = generation 1


def P_T_drift(g, N1, N0, kmax=60000):
    """Drift-only baseline: constant coalescence rate 1/(2 N1) from k = 1 to g, 1/(2 N0) beyond."""
    k = np.arange(1, kmax + 1); lam = np.where(k <= g, 1 / (2 * N1), 1 / (2 * N0))
    s = np.concatenate([[1], np.cumprod(1 - lam)[:-1]]); return k, s * lam


def P_T_chain(g, N1, N0, C=0.0, kmax=60000, c_by_gen=None, N_by_gen=None, states=False, inlaws=True):
    """Distribution of T for an individual of generation g (0 = children of the founders).
    C, c_by_gen: fraction of first-cousin couples; c_by_gen = {generation of the couple: fraction} uses the fraction
        realised in each generation instead of C.
    N1, N_by_gen: population size; N_by_gen = {generation: size}, with key -1 for the founders, gives a size per
        generation (realistic scenario); otherwise every generation, founders included, has N1 individuals.
    inlaws: if False, first cousins arise only through parents who are sibs (no route through the spouses of sibs).
    Returns k = 1..kmax and P(T = k); with states=True also the mass of each state on reaching the founders."""
    def cg(x):
        if c_by_gen is not None:
            return c_by_gen.get(x, 0.0)
        return C if x >= FIRST_COUSIN_GEN else 0.0

    def ng(x):
        return N1 if N_by_gen is None else N_by_gen[x]

    p = np.zeros(kmax + 1)
    I, S, R, B, K = 1.0, 0.0, 0.0, 0.0, 0.0
    for t in range(0, g + 1):              # from t to t + 1; parents exist while t + 1 <= g + 1
        x = g - t                          # generation of the individuals at t (that of the couple if in S)
        c, c1 = cg(x), cg(x - 1)           # cousins among the spouses at t and among the couples at t + 1
        q = 2 / ng(x - 1)                  # two individuals of generation x are full sibs
        Rl = R + S * (1 - c)               # pairs with no known relationship (includes random spouses)
        cous = S * c + K                   # pairs of first cousins (spouses or not)
        sibs = Rl * q + B                  # pairs that are full sibs (share the couple at t + 1)
        p[t + 1] = sibs / 4
        nI = sibs / 4
        nS = I + sibs / 2
        nB = cous / 4                      # both go up through the parents who are sibs
        if inlaws:
            # one goes up through a sib and the other through the other sib's spouse (1/2): cousins if that spouse is one (c1);
            # both go up through the sibs' spouses (1/4): cousins if both married a cousin on the same side (c1^2 / 2)
            nK = cous * (c1 / 2 + c1 ** 2 / 8)
        else:
            nK = 0.0
        nR = cous * 3 / 4 - nK + Rl * (1 - q)
        I, S, R, B, K = nI, nS, nR, nB, nK
    rest = I + S + R + B + K
    lam0 = 1 / (2 * N0)
    kk = np.arange(g + 2, kmax + 1)
    p[g + 2:] = rest * lam0 * (1 - lam0) ** (kk - g - 2)
    k = np.arange(1, kmax + 1)
    if states:
        return k, p[1:], dict(I=I, S=S, R=R, B=B, K=K)
    return k, p[1:]


def _per_k(k, a, b, G=None, pieces=None):
    """Expected number of segments with observed length in [a, b) cM per unit of P(T = k), for each k.
    Without `pieces`: the genome as one continuous block of G Morgans (G 2k (e^{-2ka} - e^{-2kb})).
    With `pieces` (usable pieces in cM): each piece cuts the segments at its ends. In a piece of length g a segment is
    either the one already running at its left end (observed length min(L, g)) or starts inside it at rate 2k per
    Morgan and is cut at the right end (observed length min(L, g - x)); L ~ Exp(2k)."""
    r = 2 * k; a = a / 100; b = min(b, 1e4) / 100
    ea, eb = np.exp(-r * a), np.exp(-r * b)
    if pieces is None:
        return G * r * (ea - eb)
    tot = np.zeros_like(r, dtype=float)
    for g in np.asarray(pieces, dtype=float) / 100:
        left = 0.0 if g < a else (ea if g < b else ea - eb)
        integ = ea * max(min(g, b) - a, 0) + (ea - eb) * max(g - b, 0)
        tot += left + r * integ
    return tot


def n_class(k, p, G, a, b, pieces=None):
    """Expected number of segments with length in [a, b) cM in G Morgans (or in the usable pieces, in cM)."""
    return np.sum(p * _per_k(k, a, b, G, pieces))


def T_given_L(k, p, a, b=None, q=(.05, .5, .95), pieces=None):
    """Quantiles of T for segments with length in [a, b) cM (or of length exactly a if b is None).
    Weight of each k: P(T = k) times the expected number (or density) of segments of that length. With `pieces`,
    counted piece by piece; the density at length L in a piece g > L is e^{-2kL} (2 2k + (2k)^2 (g - L))."""
    if b is None:
        r = 2 * k; L = a / 100
        if pieces is None:
            w = p * r ** 2 * np.exp(-r * L)
        else:
            w = p * np.exp(-r * L) * sum(2 * r + r ** 2 * (g - L) for g in np.asarray(pieces) / 100 if g > L)
    else:
        w = p * _per_k(k, a, b, 1.0, pieces)
    w = w / w.sum(); c = np.cumsum(w)
    return [int(k[np.searchsorted(c, x)]) for x in q]


def fraction_by_age(k, p, cuts=(3, 10, 30)):
    """Expected fraction of the genome IBD per age class (<= 3, 4-10, 11-30, > 30)."""
    lim = [0, *cuts, k.max()]
    return [p[(k > lim[i]) & (k <= lim[i + 1])].sum() for i in range(len(lim) - 1)]


if __name__ == '__main__':
    for N1, C in [(10000, 0), (10000, .2), (100, 0), (100, .2)]:
        k, p = P_T_chain(30, N1, 10000, C); k0, p0 = P_T_drift(30, N1, 10000)
        print(f'N1={N1:>6} C={C:.2f}  sum={p.sum():.6f}  P(T=1)={p[0]:.2e}  P(T=2)={p[1]:.2e}  P(T=3)={p[2]:.4f}  '
              f'P(T<=30) chain={p[:30].sum():.4f} drift={p0[:30].sum():.4f}')
    # isolated child of cousins, infinite N: P(T = 3) = 1/16
    k, p = P_T_chain(5, 1e12, 1e12, c_by_gen={4: 1.0})
    print('child of cousins (infinite N):', round(p[2], 5), '(1/16 =', 1 / 16, ')')
    # large population with constant C: excess of pedigree coalescence over C/16, with and without the in-law route
    for C in (0.1, 0.2, 0.4):
        full = P_T_chain(200, 1e12, 1e12, C, kmax=400)[1][:200].sum()
        noin = P_T_chain(200, 1e12, 1e12, C, kmax=400, inlaws=False)[1][:200].sum()
        print(f'C={C}: excess {100 * (full / (C / 16) - 1):.1f}% (closed form C/(16-11C-2C^2)), '
              f'without in-laws {100 * (noin / (C / 16) - 1):.1f}% (C/(16-3C))')
