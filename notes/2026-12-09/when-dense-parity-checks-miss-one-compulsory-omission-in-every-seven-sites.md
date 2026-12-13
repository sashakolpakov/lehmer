# When dense parity checks miss one compulsory omission in every seven sites

Let \(P(T)=T^4+T^3-T+1\) and let \(\alpha\) be any root. In a length-\(n\) word over \(\{-1,0,1\}\) returning to zero at \(\alpha\), count each zero digit as an omission. Write \(u_n\) for the minimum count and \(v_n\) for the Hamming distance from the all-ones vector to the binary span of the supports of all these words.

1. **Every seven consecutive sites contain an omission** in every signed return. For \(n\ge42\), \(u_n\) equals the least integer \(h\ge n/7\) with \(h\equiv n\bmod 2\).
2. For \(n\ge6\), \(v_n\) has the following values indexed by \(n\bmod12\):

   \[
                0,1,2,3,2,1,2,1,2,3,2,1 .
   \]

   Every nonzero dual parity check meets every four consecutive sites. At \(n\equiv0\bmod12\) all checks have even weight. At \(n\equiv1\bmod12\) odd checks exist and all contain site \(n-1\), with sites numbered from zero.

The field \(\mathbb Q(\alpha)\) is unchanged under every positive power. Both conclusions hold at every reducing root in every sufficiently large prime field, at \(n=\lceil\log_2p\rceil\). A positive proportion of every sufficiently large prime dyad admits such a root of order greater than \(\sqrt p\). The example has fixed positive exponential growth.

Drungilas, Jankauskas and Šiurys identified \(P\) as the least-degree Borwein polynomial having no Littlewood multiple. Their result excludes a completely filled return. The seven-site bound applies to interior intervals of arbitrarily long returns and gives the exact linear cost. [Proposition 3 of *On Littlewood and Newman multiples of Borwein polynomials*](https://arxiv.org/pdf/1609.07295#page=6)

## A finite integer certificate for the interior bound

The polynomial is irreducible modulo three, since \(\gcd(P,T^9-T)=1\) there. Writing \(w=T-T^{-1}\) gives \(P(T)/T^2=w^2+w+2\). This excludes both real and unit-circle roots. The outer roots are \(z,\bar z\), and the inner roots are \(-1/z,-1/\bar z\). Put \(B=|z|^2\), \(A=z+\bar z\). Comparing cubic and quadratic coefficients gives \(A(B^{-1}-1)=1\) and \(A^2=B^2+1\). Hence \(B+B^{-1}=1+\sqrt2\), \(4/3<|z|<\sqrt2\), and \(M(P)=B<2\).

Read digits from highest to lowest, starting at the zero carry in \(\mathbb Z[\alpha]\) and applying \(v\mapsto\alpha v+e\). Every carry on a return satisfies \(|\sigma v|<4\) at all embeddings. At an inner embedding the prefix read so far gives the bound \(1/(1-1/|z|)<4\). At an outer embedding use the remaining suffix backwards from zero, giving \(1/(|z|-1)<3\). Consequently

\[
   |\operatorname{Tr}(\alpha^i v)|\le b_i,\qquad
   (b_0,b_1,b_2,b_3)=(16,24,36,54).
\]

These four traces determine the carry by nondegeneracy of the trace form. The test therefore leaves finitely many states. Starting at zero, retain every transition satisfying the test, then restrict to reachable states that can return to zero. The following Python certificate uses exact integers. Newton's identities give its seven initial power traces.

~~~python
p = (4, -1, 1, 2, -7, 9, -8)
bounds = (16, 24, 36, 54)
zero = (0, 0, 0, 0)
queue = [zero]
seen = {zero}
outgoing = {}
incoming = {}
for v in queue:
    a, b, c, h = v
    outgoing[v] = []
    for digit in (-1, 0, 1):
        w = (digit - h, a + h, b, c - h)
        traces = [sum(w[j] * p[i+j] for j in range(4)) for i in range(4)]
        if any(abs(t) > limit for t, limit in zip(traces, bounds)):
            continue
        outgoing[v].append((digit, w))
        incoming.setdefault(w, []).append(v)
        if w not in seen:
            seen.add(w)
            queue.append(w)

core = {zero}
queue = [zero]
for w in queue:
    for v in incoming.get(w, []):
        if v not in core:
            core.add(v)
            queue.append(v)
assert (len(seen), len(core)) == (811, 13)

live = core
for count in (13, 11, 9, 7, 6, 4, 2, 0):
    assert len(live) == count
    live = {w for v in live for digit, w in outgoing[v]
            if digit != 0 and w in core}
~~~

No interval of seven nonzero digits survives. Repeat any return cyclically and count omissions in every seven-site window to get \(n\le7h\). Also \(P(1)=2\), so every integral return has even weight. Conversely \(P\) and \((1+T^2)P\) are one-hole returns of lengths 5 and 7. For the least \(h\ge n/7\) of the required parity, \(7h-n\) is even and at most 12. If \(n\ge42\), replace \((7h-n)/2\) of \(h\) seven-site blocks by five-site blocks. This attains \(h\).

## The full parity code and its reductions

Every integral return is divisible by \(P\). Conversely, the translates of \(P\) are actual signed returns and span the full binary remainder kernel in each width \(n\ge4\), by polynomial division. Encode a remainder of degree less than four by its binary coefficient digits, lowest degree first. The columns \(T^j\bmod\bar P\) repeat every six sites with encodings \(1,2,4,8,11,13\). Once all six have appeared, the cost of representing a syndrome is its least number of distinct columns from this list. Repeated copies of one column cancel in pairs. Checking the 64 subsets against the successive partial XORs gives assertion 2. Every four consecutive columns form a basis, since \(T\) is a unit, so every nonzero check has weight at least \(\lfloor n/4\rfloor\). At \(n\equiv1\bmod12\), the total syndrome equals the last column, forcing every odd check to contain that site.

For power stability, direct elimination gives

\[
\operatorname{Res}_T(P(T),P(YT))=(Y-1)^4
\bigl(Y^4+Y^3+4Y^2+Y+1\bigr)\bigl(Y^4+2Y^3+Y^2+2Y+1\bigr)^2 .
\]

Dividing each quartic by \(Y^2\) gives respectively \(w^2+w+2\) and \(w^2+2w-1\) for \(w=Y+Y^{-1}\). The first has no real root. Each root of the second has a Galois conjugate \(-1-\sqrt2<-2\), allowing the identity embedding. Neither can be a trace of a root of unity. Thus the conjugates stay distinct under every positive power.

Write \(H=\ln B<\ln2\). For every signed word \(W\) of width \(n\) with \(W(\alpha)\ne0\), its integer norm has absolute value at most \(n^4e^{(n-1)H}<p\) at all sufficiently large natural widths. Every reducing root therefore preserves all true zero words and their span simultaneously. The prime ideal theorem gives \((1+o(1))X/\ln X\) degree-one root pairs in \((X,2X]\). Each pair of order \(\le\sqrt p\) consumes at least \(\ln X\) in the product of the norms of \(\alpha^j-1\), \(j\le\sqrt{2X}\). Their logarithms sum to at most \(HX+O(\sqrt X)\). Removing the fixed discriminant primes and dividing by four gives a lower dyadic prime proportion \((1-H-o(1))/4\) with the asserted order. Taking \(X=2^{n-1}\) permits either specified width class modulo 12.

This example has fixed \(H\approx0.633\) and is nonreciprocal. It shows how all odd parity checks can disappear, or have one common correcting site, while true returns require a positive density of omissions at a power-stable source. The estimate at arbitrarily small fixed growth thresholds remains open. [Finite-field omission criterion and prime-order count](how-many-sites-a-pair-of-equal-sums-must-omit.md)
