# When three sums of powers force exponential growth at the original prime

Let $p$ be prime, let $n=\lceil\log_2p\rceil$, and let $x$ have order at least $n$ in $\mathbb F_p^\times$. Take independent fair bits $\xi_i$ and write

~~~math
 S_n=\sum_{j=0}^{n-1}\xi_jx^j,\qquad
 g=-\frac1n\log\max_{y\in\mathbb F_p}\Pr(S_n=y),\qquad
 c=1/110000000000 .
~~~

Choose any interval of integer exponents of span $m$. Form the sums of three powers in that interval, allowing repeated exponents and disregarding order. If two different triples with the same sum are not reflections of each other, or if one sum has at least three different representations, then

~~~math
                        g>\min\left(c,\frac{\log p}{m+2\log p}\right).   \tag{1}
~~~

Reflection sends the entire multiset $I$ to $b-I$ for one integer $b$. At $m=n-1$ the right side is $c$. Thus either test on the measured powers implies more than $e^{cn}$ distinct binary sums. In fact, if $g\le c$, all intervals of span up to $(1/g-2)\log p$ have only nonzero triple sums, each represented at most twice; any two representations there are disjoint reflected triples. The latter assertions concern the same original multiplier, including in windows much longer than $n$.

## A lift using the observed largest atom

Suppose $g\le c$. The first fair bit ensures $ng\ge\log2$, by conditioning on the other bits. In particular $n>256$ and $\log p>2n/3$. Put

~~~math
         w=\lfloor1/(10g)\rfloor,\qquad k=\lfloor(\log p)/w\rfloor,
            \qquad t_1=n+k+1 .
~~~

Here $w\ge1/(11g)>50$, $k\le 11g\log p\le 8gn$, and $t_1\le2n$. We claim that a monic irreducible nontorsion unit polynomial $P$ vanishes at $x$ modulo $p$, with

~~~math
         d=\deg P\le\frac{2n(g+g^3)}{\log(1/(9g))},\qquad H=\log M(P)\le g+3g^2/2.          \tag{2}
~~~

For clarity we give the estimates in the lattice construction at the variable scale $w$. In each dimension $t$ between $n$ and $t_1$, take the kernel lattice $L_t$ of evaluation at $x$ modulo $p$ on the first $t$ coefficients. Minimize $`\log\det M-w\,\mathop{\mathrm{rank}}M`$ over primitive sublattices of $L_t$, taking a minimizer of largest rank. Write $V_t$ for its span. The codimension is at most $k$ since $\det L_t=p$, $\det M\ge1$, and every nonzero rank-$`j`$ sublattice of the orthogonal projection of $L_t$ off $V_t$ has determinant greater than $e^{wj}$. The primitive quotients of $M$ have determinant at most $e^{wj}$. The two coordinate paddings preserve the spans inclusively between consecutive widths. [Sublattice comparisons and shift inclusions](a-short-relation-test-for-exponential-subset-growth-at-every-prime.md#the-relation-lattice-at-a-fixed-scale)

Full dimension at any such $t$ would give representatives for all $p$ residues of one-norm at most $2e^w t$ by the stable-dual covering theorem. For independent digits uniform from zero to $Q-1$, $Q=2^{2w}$, write $E_t(Q)$ for minus the logarithm of the largest atom. Translate a largest fiber by the representatives and thicken its integer points to unit cubes. Distinct translates lie in distinct residue classes, and the enlarged digit box has volume at most $Q^t\exp(4t\sqrt{e^w/Q})$, by summing the volumes of its coordinate simplices. Consequently

~~~math
               E_t(Q)\ge\log p-4t\sqrt{e^w/Q}>\log p-t/12.
~~~

The strict bound uses $w\ge50$, $\log2>0.69$, and $4e^{-0.19\cdot50}<1/12$. Decomposing the wider digits into $2w$ binary planes gives $E_t(Q)\le2wE_t(2)$, by choosing a largest atom in each independent plane. Split the $t\le2n$ binary sites into two consecutive blocks of widths at most $n$. Each has largest-atom exponent at most $ng$, since a shorter word can be padded by convolution with independent digits. Therefore $E_t(Q)\le4wng\le2n/5$. This contradicts $\log p-t/12>n/2$. [Covering bound of Letwin, Reis and Rothvoss](https://arxiv.org/abs/2610.29238) · [Volume of the enlarged box](a-short-relation-test-for-exponential-subset-growth-at-every-prime.md#the-relation-lattice-at-a-fixed-scale)

All codimensions are therefore between one and $k$. They cannot increase since $V_t+TV_t$ gains at least one dimension and lies in $V_{t+1}$. The span $V_t$ is nonzero since $t>k$. At a pair of consecutive widths with equal codimension, the earlier span has basis $D,TD,\ldots,T^{v-1}D$ for a primitive integer polynomial $D$, with $v=\dim V_t$ and $\deg D\le k$. Its integer points vanish at $x$ since the minimizing lattice has determinant strictly below $p$; in particular $D(x)=0$. [Plateau and integer-vector proof](a-short-relation-test-for-exponential-subset-growth-at-every-prime.md#a-common-integer-factor-for-short-modular-relations)

In a single width-$`n`$ binary fiber pad each word to this plateau width. The number $N$ of distinct projections off $V_t$ satisfies

~~~math
      \frac{\log N}{n}\le\frac{\pi}{4e^w}
        -\frac{k}{n}\log(1-\exp[-e^w/(2e)])\le g^3 .
~~~

This is the Gaussian fiber bound at squared scale $e^w$. Indeed $k<n$, $e^w/(2e)>2w$, and $-\log(1-u)\le2u$ for $u\le1/2$. These give an upper bound $2e^{-w}\le g^3$, since $1/(11g)\ge\log(2/g^3)$ throughout the indicated range. [Projected-lattice estimate](a-short-relation-test-for-exponential-subset-growth-at-every-prime.md#a-common-integer-factor-for-short-modular-relations) · [Gaussian bound, Corollary 4.4](https://arxiv.org/pdf/2610.29238v2#page=20)

The largest width-$`n`$ modular fiber contains at least $2^{n} e^{-ng}>N$ words. Two words with equal projections give a nonzero signed polynomial divisible by $D$. The extreme nonzero coefficients of that polynomial are signs, so any irreducible factor of $D$ marked at $x\ne0$ is a monic unit polynomial after normalization. Choose such a factor $P$ and a complex root $\alpha$. Equal projections imply equal sums at $\alpha$. Partitioning this modular fiber into at most $N$ projections shows that the native largest-atom exponent divided by $n$ is at most $z=g+g^3$.

A cyclotomic $\alpha$ would have order at least $n$, since its reduction has order at least $n$. Among the $n$ distinct roots of unity one can retain at least $n/32$ positions with all binary sums different. Indeed the native support has size at least $\exp(n/5)$. Its lexicographically first representatives shatter that many positions by the Sauer–Shelah bound, since the binary entropy at $1/32$ is at most $(1+\log32)/32<1/5$. A shattered set has all sums distinct by lexicographic minimality. Conditioning on its complementary digits would give the normalized largest-atom exponent at least $(\log2)/32>z$. Hence $P$ is nontorsion. The native finite-width atom estimate now yields $(1-e^{-2H})/2\le z$. The logarithmic series gives $H\le z+z^2/(1-2z)\le g+3g^2/2$. [Entropy and proportional dissociation of distinct roots of unity](../2026-12-11/an-exponential-lower-bound-for-subset-sums-of-distinct-roots-of-unity.md) · [Native finite-width bound](../2026-12-14/how-the-finite-determinant-ratios-bound-every-binary-sum-fiber.md)

For the degree bound put $b=\lfloor n/d\rfloor$. Since $d\le k\le8gn$, one has $b\ge1/(9g)$. Each of $b$ consecutive blocks of length $d$ is an integral basis of $\mathbb Z[\alpha]$ because $\alpha$ is a unit. Fourier inversion on its character torus, followed by Hölder on these $b$ blocks, bounds the native atom by

~~~math
    \left(\int_{-1/2}^{1/2}|\cos(\pi t)|^b\,dt\right)^d\le b^{-d/2}.
~~~

Indeed the $d$ characters in each basis are independent uniform circle coordinates. The integral bound follows from $\log\cos v\le-v^2/2$ for $|v|<\pi/2$ and the Gaussian integral. Comparing with $e^{-nz}$ proves the degree part of (2). [Power-basis Fourier bound](../../research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom)

## Reflected pairs on the longer interval

Translate the index interval to start at zero, multiplying all sums by the same nonzero scalar. Suppose $m\le(1/g-2)\log p$. Every nonzero integer polynomial $W$ of degree at most $m$ and coefficient one-norm at most six that vanishes at $x$ must vanish at $\alpha$. Otherwise its nonzero norm from $\mathbb Q(\alpha)$ is divisible by $p$, whereas

~~~math
 \frac{\log|\mathop{\mathrm{Norm}}W(\alpha)|}{\log p}
     \le \frac{d\log6 +mH}{\log p}
     \lt g/3+(1-2g)(1+3g/2)<1.
~~~

For the strict bound use $n/\log p<3/2$, $\log6<2$ and $\log(1/(9g))>20$ in (2). In particular $m<\mathop{\mathrm{ord}}_p(x)$ by using $T^{\mathop{\mathrm{ord}}_p(x)}-1$ if necessary. The cost-six factor bound applies because

~~~math
          c+3c^2/2<\frac{u}{1+u}\le\log(1+u),
                   \qquad u=\frac{31}{100\cdot70\cdot12!}.
~~~

It rules out every nonzero relation of cost at most five, so a triple sum is nonzero and two unequal triples with the same sum have disjoint exponent multisets. At cost six the only possible hosts, after removing a sign and monomial, are the following:

- $`A(T)+\epsilon T^h A^*(T)`$ for a signed trinomial $A$ with disjoint translated reciprocal support,
- $1+\epsilon T^{a+b}+2sT^a(1+\epsilon T^{b-a})$ for signs $s,\epsilon$ and $0<a<b$.

Here $`A^*(T)=T^{\deg A}A(1/T)`$. Only the displayed forms of the exceptions are needed. Equal positive triple sums give $W(1)=0$. Since $A(1)$ is odd in the first case, and $1+2s\ne0$ in the second, this forces $\epsilon=-1$ in both. Their coefficients are then opposite under exponent reflection. This proves the stated reflection property, also with repetitions. [Six-term classification and uniform factor bound](../../research/lehmer-mahler-measure/which-relations-of-cost-six-can-occur-at-a-slow-multiplier.md#factors-of-the-integer-relation)

Finally, if three representations $I,J,K$ had the same value, write $J=b-I$ and $K=b'-I$. Then $K=(b'-b)+J$. The common sum is nonzero, so $x^{b'-b}=1$. The shift has magnitude $|b'-b|\le m$ because both multisets lie in the same interval. The order exceeds $m$, hence $J=K$. This contradiction proves (1).

As a consequence the sixth Fourier moment for any subset $A$ of these powers satisfies $p^{-1}\sum_{t\bmod p}|\sum_{a\in A}\exp(2\pi i t a/p)|^6\le12|A|^3$ under the small-$`g`$ and span hypotheses. Each of the at most two multiset representations of any triple sum gives at most six ordered triples. Orthogonality counts ordered pairs of equal triple sums and gives the stated bound. The remaining case for the original growth problem includes power sets whose triple sums satisfy this multiplicity bound.

## An example beyond coefficient cost five

At the prime $p=4093$, the primitive root $x=197$ has a collision on six distinct sites,

~~~math
             1+x^3+x^{11}=x^4+x^6+x^8=923\pmod p .
~~~

The two sorted triples have different reflected gaps. The first twelve powers have no integer relation of coefficient cost at most five. Their binary sums occupy 2872 endpoints, and the largest fiber contains four of the 4096 words. The following integer calculation checks both the relation costs and the full cube.

~~~python
from math import isqrt

p, x = 4093, 197
assert all(p % j for j in range(2, isqrt(p) + 1))
assert all(pow(x, (p - 1) // q, p) != 1 for q in (2, 3, 11, 31))
powers = [pow(x, j, p) for j in range(12)]
assert [(sum(powers[i] for i in triple) % p)
        for triple in [(0, 3, 11), (4, 6, 8)]] == [923, 923]

def zero_relation(start, remaining, value):
    if remaining == 0:
        return value % p == 0
    for i in range(start, len(powers)):
        for amount in range(1, remaining + 1):
            for sign in (-1, 1):
                if zero_relation(i + 1, remaining - amount,
                                 value + sign * amount * powers[i]):
                    return True
    return False

assert not any(zero_relation(0, k, 0) for k in range(1, 6))
counts = [1] + [0] * (p - 1)
for step in powers:
    counts = [v + w for v, w in zip(counts, counts[-step:] + counts[:-step])]
assert (sum(v > 0 for v in counts), max(counts)) == (2872, 4)
~~~
