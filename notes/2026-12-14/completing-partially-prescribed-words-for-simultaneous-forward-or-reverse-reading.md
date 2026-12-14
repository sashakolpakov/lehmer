# Completing partially prescribed words for simultaneous forward or reverse reading

At width $n$ a partial word fixes some bits and leaves the rest free. Receive partial words one at a time and complete each before receiving the next. Require that for every nonzero complex $z$ of infinite multiplicative order, one of $z,z^{-1}$ distinguishes the **whole** list of completed words by ordinary binary subset sums. At a reciprocal nontorsion unit the forward reading then distinguishes the whole list.

Let $K(n,m)$ be the largest number of rounds that can be guaranteed when each partial word has at least $m$ free sites. Their locations and prescribed bits can depend on every previous completion. Put $L(n)=\min_{2\le\deg z\le n}\ln M(z)$ over nontorsion algebraic units. Fix $0<\delta\le1$ and set $m=\lceil\delta n\rceil$. If $L(n)\to0$, then
```math
 \ln K(n,m)\ge (1-o(1))m L(n),\qquad
 \liminf_{n\to\infty}\frac{\ln K(n,m)}{m L(n)}=1.                       \tag{1}
```
Unconditionally, for every fixed $0<A<9/4$, one can complete at least $\exp[(A-o(1))m(\ln\ln n/\ln n)^3]$ partial words. A fixed positive exponential rate in $n$, at any one fixed free-site density, is equivalent to the uniform measure gap. That rate remains open. At the stated lower bounds the construction can continue **any** already valid list up to the guaranteed total size. In particular one fixed set of message positions can carry arbitrary prescribed patterns. The next completion can be found by finite search on its own free bits.

The unrestricted directional code and its sharp low-measure rate were known. Here the prescribed bits can differ on every round, even after an adversarial choice of free sites or earlier completions. The leading exponent in (1) counts just the free bits. [Unrestricted directional code and calibrated degree scales](../2026-12-12/one-list-of-binary-words-and-its-reversal-at-all-large-order-multipliers.md)

## A random completion against two fixed readings

Let $D$ be the free sites and $W$ the random completion with independent fair bits there. For two fixed binary words $U,V$ and $h>0$, the probability that
```math
                     W(z)=U(z),\qquad W(z^{-1})=V(z^{-1})
```
at some nontorsion unit with $H(z)=\ln M(z)\ge h$ is at most $Cn\exp[-c\delta^4 n\min(1,h)]$ for absolute $c,C$ and all sufficiently large $n$ at fixed $\delta$. The estimate includes $U=V$.

Choose $t>0$ for which $`S=\{i:i,i+t\in D\}`$ has size at least $m(m-1)/(2(n-1))$, by counting free pairs. Choose $k$ so $|S\cap(k-S)|\ge |S|^2/(2n-1)$, by counting ordered sums. Put $a=k+t$. Every start in this intersection gives four free sites
```math
                       i,\quad i+t,\quad k-i,\quad k-i+t .
```
At most three starts give repetitions. A quartet intersects those of at most sixteen starts including itself, since its four positions are injective affine functions of the start. Greedy selection gives $q\ge c_0\delta^4 n$ disjoint quartets. Each consists of two pairs under $j\mapsto a-j$.

Reveal all bits outside the quartets and the sum of each reflected pair inside. This determines the Laurent polynomial $B(T)=(W-U)(T)+T^a(W-V)(T^{-1})$. The chance that $B$ is identically zero is at most $2^{-q}$ since the first pair sum in each quartet must have a prescribed value, of probability at most $1/2$. Both sums equal one in a quartet with probability $1/4$, independently between quartets. Except with probability $e^{-c_1q}$ this holds on at least $q/8$ quartets. Every common reading in the display gives a root of $B$. When nonzero it has at most $3n$ nonzero roots by its exponent span.

After this revelation fix any candidate $z$ of the required measure. The good starts have a subset $J$ of size at least $c_2q\min(1,H(z))$ on which the native $z^i$ have distinct binary sums, by the arbitrary-mask selection estimate. Put $w_j=z^j-z^{a-j}$. The identity
```math
                  w_{i+t}-z^{-t}w_i=(z^t-z^{-t})z^i
```
implies that the two readings with weights $w_i,w_{i+t}$ jointly distinguish all binary subsets of $J$ using the same input bits. For any fiber of each of the two readings their Cartesian product injects by coordinatewise addition into $`\{0,1,2\}^J`$. Equal sums would give a binary difference in both kernels. Their two maximum atom probabilities therefore have product at most $(3/4)^{|J|}$. Given all other bits, the first reading of $W$ on these quartets is a translate of a sum of the two readings with **independent** fair inputs, since each reflected pair has sum one. Its maximum atom is at most the smaller of the separate maxima, hence at most $(\sqrt{3}/2)^{|J|}$. Summing over the candidate roots proves the bound. [Arbitrary-mask selection, equation (2)](../../research/lehmer-mahler-measure/an-outer-factor-bound-for-signed-relations-and-dissociated-powers.md) · [Two-fiber inequality](../../research/lehmer-mahler-measure/when-a-random-polynomial-shares-a-root-with-its-reversal.md#two-binary-fibers)

## Keeping every previous choice

A list of different words is valid exactly when every forward difference and every reversed difference have only monomial or cyclotomic common factors, allowing both differences to come from the same pair. Suppose there are $s$ old words. A repetition costs at most $s2^{-m}$. At a new violation at least one of the two colliding pairs uses $W$.

If both use $W$, there are at most $s^2$ choices for $U,V$ above. If only one uses $W$, the fixed other difference supplies fewer than $n$ possible roots for each of at most $2s^3$ choices of pairs and directions. At a candidate with $H\ge h$ the largest atom of the new word is at most $e^{-c_3 m\min(1,h)}$ by conditioning outside an independent subset of its free sites. The same holds in the reverse direction. All conflicts at $H\ge h$ thus cost at most
```math
                    Cn(s+1)^3 e^{-c\delta^4 n\min(1,h)}.                 \tag{2}
```
A uniform gap would already give $e^{c_\delta n}$ rounds. Conversely consider rounds fixing zeros outside the first $m$ positions. At a fixed unit of degree $d$ the two directional endpoint sets have identical sizes by reversal, bounded by $(6m)^d e^{mH}$. Positive rate even along unbounded widths forces a uniform gap. [Endpoint lattice bound](two-binary-polynomial-divisibility-tests-at-each-original-width.md#what-one-width-proves-about-every-degree-up-to-a-cutoff)

For the sharp bound choose any positive $\lambda_n\to0$ with $\lambda_n\le L(n)$ and $n\lambda_n/\ln n\to\infty$. Put $h=B\lambda_n$ with $B$ a sufficiently large constant depending only on $\delta$. Then (2) tends to zero even for $s\le e^{m\lambda_n}$. For $H\le h$, require the new word to avoid each old value at every candidate, in both directions. A violation from a nonzero difference has degree $d<n$. For an irreducible candidate and one old target the probability of equality is at most
```math
          \min\{\exp[-m I(H)],\ 2^{-\delta d/2}\},
                 \qquad I(H)=H+O(H^2)\quad(H\to0).
```
The first bound is the maximum-atom estimate on arbitrary free sites. For the second, partition the $n$ sites into $\lceil n/d\rceil$ consecutive intervals of length at most $d$. One contains at least $\delta d/2$ free sites whose powers are linearly independent over the rationals. Condition on the other digits. For a fixed old target word the equality depends only on its difference polynomial being divisible by the irreducible candidate, so there is no extra factor for the number of conjugates. [Native maximum-atom bound on arbitrary sites](../../research/lehmer-mahler-measure/independent-alphabets-in-consecutive-binary-blocks.md#a-uniform-factor-in-every-block-at-high-degree)

In degree $d$ the number of polynomials of logarithmic measure at most $h$ is at most $\exp[O(dh+\sqrt d+1)]$. Up to degree $Tn\lambda_n$, for fixed $T$, their total count has logarithm $o(n\lambda_n)$. At larger degrees it is $e^{o(d)}$ in each degree uniformly. Summing the second atom bound there costs at most $\exp[-(T\delta\ln2/2-o(1))n\lambda_n]$. Choose $T$ large. Below the cutoff use $I(H)\ge (1-o(1))\lambda_n$ uniformly. The entire cost per old word, including both directions, is at most $\exp[-(1-o(1))m\lambda_n]$. Thus one can extend any valid list up to size $\exp[(1-o(1))m\lambda_n]$, choosing a slightly larger vanishing loss in this size bound than in the exponent of the probability estimate. [Dubickas and Konyagin, equation (5)](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=4)

When $L(n)\to0$, take $\lambda_n=L(n)$, which meets the growth assumption by the degree lower bound. The calibrated degree scales for the unrestricted code give $n$ and units of degree $d$ with $H=(1+o(1))L(n)$ and $d\ln(6n)=o(nL(n))$. The first-$`m`$-sites upper bound on these widths proves the lower-limit identity. For the unconditional lower bound, every fixed $0<A<9/4$ permits $\lambda_n=A(\ln\ln n/\ln n)^3$ for sufficiently large $n$ by Louboutin's degree estimate. [Degree constant and calibration](../2026-12-12/one-list-of-binary-words-and-its-reversal-at-all-large-order-multipliers.md#a-finite-test-and-its-optimal-asymptotic-rate)

## When almost every bit is prescribed

The same leading lower bound per free bit persists for a vanishing density. Let $\lambda_n\to0$ satisfy $\lambda_n\le L(n)$ and $\lambda_n\gg(\ln\ln n/\ln n)^3$. If $\delta=\delta_n\le1$ with $\lambda_n=o(\delta^4)$, then $m=\lceil\delta n\rceil$ guarantees
```math
                          \ln K(n,m)\ge(1-o(1))m\lambda_n .
```
Indeed take $h=B\lambda_n/\delta^3$ with a large **absolute** $B$. Now $h=o(\delta)$ and the high-measure exponent in (2) is at least $c B\delta n\lambda_n$. The proof of (2) has absolute constants as soon as $\delta^4n$ exceeds a sufficiently large absolute constant, by the explicit quartet count. In degrees $d\le Tn\lambda_n$, the log count is $O(n\lambda_n h+\sqrt{n\lambda_n}+\ln n)=o(\delta n\lambda_n)$ for each fixed $T$. Above that cutoff it is $o(\delta d)$ per degree. Thus the same split and one-old-word estimate work unchanged. In particular taking $\delta=(\ln\ln n/\ln n)^{1/2}$ guarantees at least $\exp[(A-o(1))n(\ln\ln n/\ln n)^{7/2}]$ rounds for each $0<A<9/4$, with a fraction tending to one of the positions prescribed separately on every round.

## An original prime input and a small extension

On the schedule $n=\lfloor\log_2\lceil\log_2p\rceil\rfloor$ and $`\mathop{\mathrm{ord}}_p(x)\ge\lceil\log_2 p\rceil`$, every valid completed list has one direction injective at $x$ for all sufficiently large primes. Collisions in both directions would give a forward difference and a full-width reversed difference vanishing at $x$. The complete collision partition lifts to one nontorsion complex mark, contradicting the finite gcd test. Thus $K(n,m)$ lower-bounds the number of ordinary endpoints at this input. [Complete partition lifting](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

Number three-bit words by binary integers with low bit first. The list $4,3,1$ is valid. For the next word prescribe both high bits to be one. Completing by $6$ fails, while $7$ works. Indeed the difference between $4$ and $3$ is $T^2-T-1$, and the difference between $1$ and $6$ has that reversal. Every individual difference of $4,3,1,6$ passes against its own reversal. The cross-pair test detects the failure.
```gp
w(u)=sum(i=0,2,bittest(u,i)*x^i);
rev(F)=sum(i=0,2,polcoef(F,i)*x^(2-i));
bad(F,G)=my(L=factor(gcd(F,rev(G)))[,1]);for(j=1,#L,if(L[j]!=x&&!poliscyclo(L[j]),return(1)));0;
diffs(C)=concat(vector(#C-1,i,vector(#C-i,j,w(C[i])-w(C[i+j]))));
valid(C)=my(D=diffs(C));for(i=1,#D,for(j=1,#D,if(bad(D[i],D[j]),return(0))));1;
D=diffs([4,3,1,6]);
if(!valid([4,3,1])||valid([4,3,1,6])||!valid([4,3,1,7])||sum(i=1,#D,bad(D[i],D[i])),error("prescribed completion"));
```
