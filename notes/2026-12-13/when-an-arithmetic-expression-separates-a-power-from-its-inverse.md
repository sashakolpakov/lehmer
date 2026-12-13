# When an arithmetic expression separates a power from its inverse

Put $n=\lceil\log_2p\rceil$. Write $Y_n(x)$ for the number of distinct sums of subsets of $1,x,\ldots,x^{n-1}$ in the prime field. A test starts with $1,T$ and uses addition, subtraction and multiplication, with earlier results available for reuse. Its length is its number of operations. It distinguishes $y$ from $y^{-1}$ if the output vanishes at exactly one of them.

Let $s_{\rm nr}$ be the infimum of $\log_2Y_j(\alpha)/j$ over all $j\ge1$ and all nonreciprocal algebraic units $\alpha$, with sums now taken in characteristic zero. Here nonreciprocal means that the inverse is not a conjugate. Then

```math
             0.40361289\le s_{\rm nr}\le\log_2\theta=0.40568523\ldots,
             \qquad \theta^3=\theta+1,\quad \theta>1.                     \tag{1}
```

The lower bound is the native fair-collision estimate and Cauchy–Schwarz. For the upper bound, the other two conjugates of $\theta$ have modulus less than one. Its native binary sums lie in a box of side $O(\theta^j)$ in the real embedding and bounded size in the complex embedding. The fixed lattice of algebraic integers from $\mathbb Z[\theta]$ has $O(\theta^j)$ points there. [Nonreciprocal binary collision estimate](../2026-12-12/optimizing-the-gaussian-bound-for-a-failure-of-digit-reversal.md#applying-the-isolated-mahler-measure)

Fix $c,\kappa\ge0$ with $c+2\kappa<1$. On a relative-density-one set of primes, every $x\ne0$ that admits such a test of length at most $c\ln p/\ln\ln p$ at **any** power $y=x^m$ with $1\le m\le p^\kappa$ satisfies

```math
                              Y_n(x)\ge 2^{n s_{\rm nr}}.                \tag{2}
```

Thus a test at a different power gives a bound on the first $n$ consecutive positions at the original multiplier. There is no upper or lower multiplicative-order restriction. The exponent is sharp on density-one sets for every fixed $c>0$, already at $m=1$. There is also a uniform quantitative small-support version. For a sufficiently small absolute $\delta_0>0$, the total number of pairs $(p,x)$ up to $X$ admitting a test in this range and having $Y_n(x)\le p^{\delta_0}$ is at most $X^{c+2\kappa+o(1)}$.

## How many primes can change a test at a reciprocal unit?

Work on $X<p<2X$ with $X=2^{n-1}$ and $L=\ln X$. The number of distinct output polynomials of programs of length at most $s$ is at most $\exp(s\ln s+O(s+1))$, interpreting $0\ln0=0$. To see this, discard unused gates and traverse the output gate and its two ordered inputs depth first, expanding each gate just once. For $k$ expanded gates the resulting binary tree has $k+1$ terminal slots. Each slot is an input or a reference to a previously visited gate. There are at most $4^k$ tree shapes, $3^k$ gate labelings, and $(k+2)^{k+1}$ slot lists. Sum over $k\le s$. This is the connected-program counting argument for arithmetic complexity, with two permitted inputs. [Moreira, Theorems 1 and 2](https://doi.org/10.1090/S0002-9939-97-03583-1)

Take a monic irreducible reciprocal unit polynomial $P$ from a list of size $\exp(O(L/\ln L))$, with degrees $d=O(L)$ and measures bounded by an absolute constant. Let $\alpha$ be one of its roots and $H=\ln M(P)$. At a root $x$ modulo $p$ a test $F$ distinguishing $x^m$ from $x^{-m}$ gives a nonzero integer norm divisible by $p$. Indeed $\alpha^{-1}$ is a conjugate, so vanishing at either of $\alpha^m,\alpha^{-m}$ would imply vanishing at both. Both would then vanish after reduction. In the orientation that vanishes modulo $p$, use the norm of the corresponding nonzero $F(\alpha^{\pm m})$. The absolute norm is the same for the two orientations. Its logarithm is at most

```math
                         2^s(d\ln2+mH).                               \tag{3}
```

At one embedding start with the bound $2\max(1,|\alpha|^m)$ for the inputs. Each operation at most squares the current bound. Sum its logarithm over embeddings. For each prime dividing the norm there are at most $d$ marked roots, a polynomial factor in $L$. Thus for strides in any prescribed list $\mathcal J$ and all $s$-operation tests, the exceptional **pair** count on the dyad is at most

```math
  \exp\big(O(L/\ln L)+s\ln s+O(s+1)\big)
                     \sum_{m\in\mathcal J}(1+m).                        \tag{4}
```

Powers of $L$ are absorbed in the first term. Through $m\le (2X)^\kappa$ the stride sum costs $X^{2\kappa+o(1)}$. For powers of two up to the same bound it costs only $X^{\kappa+o(1)}$. These bounds count even if the test and its stride are chosen after seeing the prime and the multiplier.

## Applying the count to the ordinary binary word

Set $a=s_{\rm nr}$, so $0<a<1/2$. Outside $X^{2a+o(1)}$ exceptional primes per dyad, every mark with $Y_n(x)\le 2p^a$ has the complete binary equality partition of a root of a monic irreducible unit polynomial $P$ with $P(x)=0\bmod p$, degree $O(L)$ and measure $O(1)$. The argument at exponent $9/20$ works at this cutoff as follows. The averaged resultant bound assigns a factor with native fair-collision probability at least a fixed multiple of $X^{-a}$ outside $X^{2a+o(1)}$ pairs. Since $a<1$, the native Gaussian atom bound puts its measure below a fixed constant. For such a label, test two uniformly selected native representative words. If the native support exceeds $4(2X)^a$ and the modular support is at most $2p^a$, their excess collision probability is at least a constant times $X^{-a}$. Each distinct native pair has a nonzero difference norm of logarithm $O(L\ln L)$ and therefore costs polynomially many pairs on the dyad. Averaging over representatives and summing the subexponential label list costs $X^{a+o(1)}$ exceptional primes. At each remaining label below the native cutoff, testing all pairs of representatives costs $X^{2a+o(1)}$ primes over the entire list. This gives the exact binary partition. The argument also applies to cyclotomic labels. One simply keeps these labels in the list in place of the order-based exclusion. The bounded-measure census gives the list size used in (4). [Exact partition transfer at this cutoff](../2026-12-11/the-plastic-lower-bound-at-every-signed-two-site-multiplicative-relation.md#the-sharp-ordinary-support-bound-on-a-density-one-set-of-primes) · [Bounded-measure census](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md)

Apply (4) at the reciprocal labels. Outside $X^{\max(2s_{\rm nr},c+2\kappa)+o(1)}$ exceptional primes, a distinguishing test at any eligible power now forces the label to be nonreciprocal. Exact transfer gives (2) by the definition of $s_{\rm nr}$. The singleton roots $1,-1$ also have the inverse-conjugacy property. If $Y_n(x)>2p^a$, then $Y_n(x)>2^{na}$ since $2^n<2p$ and $a<1$. This proves (2).

For the sharper pair count at $\delta_0$, let $b$ be the greatest number of binary sites with every subset sum distinct. Then $b\le\log_2Y_n(x)\le\delta_0 n$. At order greater than $K b$ the every-prime measured-rank lift gives $d\le3b$ and $H\le C_0 b/n$ for absolute constants. Choose $\delta_0$ small enough for the lift and for $C_0\delta_0<\ln\theta$. Smyth's theorem makes the source reciprocal. At orders $q\le K b$ use the cyclotomic polynomial $\Phi_q$, also of degree $O(L)$ and measure one. The same census and (4) now apply on every dyad without an initial exceptional set. Summing dyads proves the stated pair bound, including the subpower interpretation when $c=\kappa=0$. [Every-prime rank lift](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md#the-order-cutoff-in-terms-of-the-rank) · [Smyth's nonreciprocal measure theorem](https://doi.org/10.1112/blms/3.2.169)

To prove sharpness in (2), choose any fixed nonreciprocal unit $\alpha$ and write $P$ for its minimal polynomial. On the positive-density set of primes splitting completely in its normal closure, its roots have reductions $x$ in the prime field. Outside the finitely many prime divisors of the nonzero resultant of $P$ and its reciprocal, $P$ itself distinguishes $x$ from $x^{-1}$ in a constant number of operations depending only on $P$. We may require order greater than $(\log_2p)^2$ throughout after a density-zero deletion, since the nonzero norms of $\alpha^j-1$ through that range discard only polynomially many primes in $L$ per dyad. Reduction gives $Y_n(x)\le Y_n(\alpha)$. The limit of $j^{-1}\log_2Y_j(\alpha)$ equals its infimum by submultiplicativity. Choosing $\alpha$ near the defining infimum shows that any fixed increase in $s_{\rm nr}$ fails on a positive proportion of primes. [Finite-field reductions of fixed units and native word growth](https://arxiv.org/pdf/1810.13363)

## The length of a distinguishing expression

Let $D_p(x)$ denote the minimum length at $m=1$ for $x^2\ne1$. Uniformly on one density-one set of primes, every $x$ with $Y_n(x)<2^{n s_{\rm nr}}$ and $x^2\ne1$ satisfies, for $L_p=\ln p$,

```math
           \frac{L_p}{\ln L_p-\ln\ln L_p+C}
                    \ \le\ D_p(x)\ \le\ (1+o(1))\frac{L_p}{\ln L_p}.       \tag{5}
```

For the lower bound take $s=\lfloor L/(\ln L-\ln\ln L+C')\rfloor$ in (4). Then $s\ln s+O(s)+O(L/\ln L)\le L-L/\ln L$ for an absolute sufficiently large $C'$. The deleted proportion tends to zero. A slight enlargement of the constant converts from $L$ to $L_p$. For the upper bound use the least positive integer $r$ representing $x$. Moreira's universal upper bound constructs every $r<p$ from $1$ in at most $(1+o(1))L_p/\ln L_p$ operations uniformly. One more subtraction gives $T-r$, which distinguishes the two readings. Thus the remaining slow multipliers require asymptotically the full cost of specifying a residue by arithmetic operations. For a concrete instance of (5), the degree-ten Lehmer unit has growth exponent at most $\log_2(1.176281)<0.235$. Its completely split primes have positive density, and the same order sieve gives roots of order above $(\log_2p)^2$ there after a density-zero deletion. Thus these high-order roots really require the stated number of operations even though their polynomial has degree ten. Evaluating that polynomial gives zero in both orientations. [Lehmer polynomial, conjugate box and high-order reductions](../2026-12-11/a-square-root-bound-for-ordinary-binary-subset-sums-below-square-root-order.md#why-the-same-exponent-cannot-hold-at-unrestricted-orders) [Moreira's integer complexity bound](https://doi.org/10.1090/S0002-9939-97-03583-1)
