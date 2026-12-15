# The critical prime count for cyclic Fibonacci subset sums

Let $I_n(y)$ be the endpoints $\sum_{j<n}e_j y^j$ of binary words with no consecutive ones. At a nontorsion algebraic unit $\alpha$ put $f_n(\alpha)=|I_n(\alpha)|$, $f_0=1$, and define

```math
 q(\alpha)=\lim_{n\to\infty} f_n(\alpha)^{1/n},
 \qquad q_*=\inf_\alpha q(\alpha),\qquad \delta_*=\log_2 q_* .
```

At a prime $p$, take $b=\lfloor\log_2p\rfloor+1$, $N=2\lfloor b/2\rfloor$, $m=N-3$. Call the prime exceptional at $\delta$ if some $x\in\mathbb F_p^\times$ of order at least $(\log_2p)\log_2\log_2\log_2p$ has $|I_m(-x)|\le p^\delta$. These are the endpoints counted by the cyclic Fibonacci recurrence at the truncated width of the height-three path formula. [Path recurrence, width and support comparison](cyclic-subset-sums-with-forbidden-pairs-of-positions.md#a-path-recurrence-at-the-logarithmic-prime-width) · [Published prime order cutoff](https://arxiv.org/pdf/1810.13363#page=3)

* For $`0<\delta\le\delta_*`$, the number of exceptional primes in $X<p\le2X$ is at most $X^{2\delta+o(1)}$. For all sufficiently small fixed $\delta$ in this range the bound improves to $X^{\delta+o(1)}$.
* For every $`\delta>\delta_*`$, a positive proportion of the primes in every sufficiently large dyad are exceptional.

In particular the sparse-prime conclusion includes the critical exponent itself. An absolute positive lower bound for $`\delta_*`$ remains open.

## The finite-width excess

Fix $\alpha$, abbreviate $f_n=f_n(\alpha)$, and put $q=q(\alpha)$. Splitting a path gives $f_{a+b}\le f_af_b$, so the limit exists and $f_n\ge q^n$. A conjugate of modulus greater than one gives $q>1$ by retaining every $`t`$th site for a fixed $t\ge2$ with $|\sigma\alpha|^t\ge2$. The Fibonacci word count gives $q\le(1+\sqrt5)/2$.

For $a,b\ge2$ one has

```math
 f_{a+b}\le f_af_b-f_{a-2}(f_b+f_{b-1}-f_{b+1}),\qquad
 f_a\ge q^a+(1+q^{-1}-q)f_{a-2}.                                    \tag{1}
```

In $I_a\times I_b$, the displacement $(\alpha^{a-1},-\alpha^{-1})$ preserves $u+\alpha^a v$. Its graph consists of paths, since the displacement has infinite additive order. All length-$`a+b`$ endpoints occur among these sums. The number of components is the number of vertices minus the number of edges. In the first coordinate at least $f_{a-2}$ edges are possible: use either final bit after a frozen zero. In the second coordinate set $V=I_b$. Its union with $\alpha^{-1}+V$ has at most $f_{b+1}+f_b-f_{b-1}$ points. Indeed $V\subseteq\alpha^{-1}I_{b+1}$, and prepending one to an element of $\alpha I_{b-1}$ is permitted because it has a representation starting with zero. At most $f_b-f_{b-1}$ other elements of $V$ can create points outside $\alpha^{-1}I_{b+1}$. Inclusion-exclusion bounds the intersection below by $f_b+f_{b-1}-f_{b+1}$. This proves the first inequality. The quantity subtracted is nonnegative by the Fibonacci recurrence for supports.

Multiply by $z^b$, sum over $b\ge2$, and divide by $\sum_{b\ge2}f_bz^b$. This denominator diverges as $z\uparrow1/q$ since $f_b\ge q^b$. For each fixed shift $j$ occurring in (1), the shifted series divided by the denominator tends to $q^j$ by reindexing. This proves the second inequality. [Shared-digit argument for ordinary binary words](../../research/lehmer-mahler-measure/one-shared-digit-in-binary-subset-sums.md#counting-along-the-cut)

Set $r(q)=(1+q^{-1}-q)/q^2$. Iteration gives $f_a\ge q^a\sum_{j=0}^{\lfloor a/2\rfloor}r(q)^j$. For $1<q<(1+\sqrt5)/2$ the limiting prefactor is $1/(1-r(q))=q^3/(q^3+q^2-q-1)$. The function $r$ decreases on this interval: its numerator decreases and is positive, while its denominator increases. Let $Q=11763/10000$. At $Q$ one has the rational inequality $\sum_{j=0}^6r(Q)^j>(101/100)Q^4$. Also $`q_*\le\lambda<Q`$ for Lehmer's Salem number $\lambda$, since its ordinary binary endpoint count is at most $\lambda^n\exp(O_\lambda(\log n))$. Thus uniformly in $\alpha$, for all sufficiently large $m$,

```math
                           f_m(\alpha)\ge\tfrac{101}{100}q_*^{m+4}.     \tag{2}
```

For $q\le Q$ the first seven terms suffice when $m\ge12$. For $q>Q$ use $f_m\ge Q^m$ and $`q_*\le\lambda<Q`$. The four positions matter because $b-m$ is three or four. [Ordinary embedding bound](testing-binary-growth-on-one-growing-prime-stride.md#the-full-test-and-its-endpoint)

## Transferring an entire logarithmic width

For each fixed $0<\delta<1/2$, outside $X^{2\delta+o(1)}$ primes in a dyad the following holds simultaneously for every exceptional witness. At $y=-x$ there is a marked nontorsion algebraic unit $\alpha$, meaning its minimal polynomial $P$ vanishes at $y$ modulo $p$, such that

```math
              |I_m(y)|\le f_m(\alpha)\le(1+o(1))|I_m(y)|.             \tag{3}
```

There are at most two widths on the dyad. Work at one width and put $T=(2X)^\delta$. Choose independently two uniform admissible path words and take their difference polynomial $W$, conditioned to be nonzero. The excluded diagonal probability is $1/F_{m+2}=o(1/T)$, with $F_1=F_2=1$. At a mark with at most $T$ endpoints the conditional collision probability $c_{p,y}$ is at least $1/(2T)$ by Cauchy–Schwarz. For each possible monic irreducible factor let $a_P=\Pr(P\mid W)$. The averaged resultant bound gives

```math
 \sum_{X\lt p\le 2X}\ \sum_{y\ne0}
 c_{p,y}\left(c_{p,y}-\max_{P(y)=0\bmod p}a_P\right)=O(\log m),
```

using zero if there is no marked factor. Its proof applies to this word law: two independent draws with different assigned factors at the same mark charge the nonzero discriminant of the squarefree part of their product. Its logarithm is $O(m\log m)$ by the discriminant inequality, since these are signed polynomials of degree below $m$. Each marked common root charges a factor of $p$ to the resultant of its two labels. Thus outside $O(T^2\log m)$ pairs a slow mark has a factor with $a_P\ge1/(4T)$. There are at most $4mT$ such factors since $\sum_P a_P\le m$. At a nonzero mark each is a unit polynomial, by the extreme coefficients of a signed word after removing its initial monomial. [Averaged resultant inequality and its factor assignment](../../research/lehmer-mahler-measure/an-averaged-resultant-bound-for-full-length-prime-field-collisions.md#a-discriminant-budget-for-disagreement)

For one candidate $P$ draw two independent uniform elements of its $Y=f_m(\alpha)$ **distinct native endpoints**. If $Y>(1+\eta)K$ at a root with $K=|I_m(y)|\le T$, their chance to be distinct and equal after reduction is at least $1/K-1/Y>\eta/((1+\eta)T)$. Each distinct native pair can merge over only $O(\log m)$ dyadic primes, even when any marked root may be used. Its nonzero difference norm has logarithm at most $\deg P\log m+(m-1)\log M(P)=O(m\log m)$ since $P$ divides a signed word. Averaging and summing over the candidate list costs $O(mT^2\log m/\eta)$ primes for $0<\eta\le1$. Taking $\eta=1/\log m$ gives (3), subject to excluding torsion.

If a cyclotomic label of degree $d$ marks $y$, then $`d\ge\varphi(\mathop{\mathrm{ord}}_p y)=\varphi(\mathop{\mathrm{ord}}_p x)`$. Changing sign either preserves the order or exchanges an odd order with its double, preserving its totient. At the stated order cutoff the totient is at least $(e^{-\gamma}/\log2-o(1))b$, where $\gamma$ is Euler's constant. The first $\min(m,d)$ powers are linearly independent over the rationals. The corresponding native path support is at least $F_{\min(m,d)+2}>2^{(0.55-o(1))b}$, which contradicts (3) for $\delta<1/2$. [Totient bound at this order cutoff](../2026-12-12/reading-a-small-degree-unit-from-the-number-of-large-binary-frequencies.md#a-direct-estimate-from-the-fourier-amplitudes)

For all sufficiently small fixed $\delta>0$, the same comparison costs only $X^{\delta+o(1)}$ primes. Indeed the ordinary width-$`b`$ support at $y$ equals that at $x$ up to translation, and the path comparison bounds it by $8p^{2\delta}$. The every-prime lift from its largest ordinary atom already supplies a marked unit polynomial of degree $O(b)$ and bounded Mahler measure. There are $\exp(o(b))$ such labels. Apply the distinct-endpoint norm argument directly to this list, without paying for two returning words. [Lift from an observed atom, equation (3)](../../research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom) · [Bounded-measure catalogue](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md)

Since $`\delta_*\le\log_2\lambda<1/2`$, (2) and (3) exclude each surviving mark even at $`\delta=\delta_*`$: $`p^\delta\le q_*^b\le q_*^{m+4}`$, and the factor $101/100$ absorbs the $o(1)$. For $`\delta>\delta_*`$ take a fixed unit with $q(\alpha)<2^\delta$. Its native support, and every reduction, eventually satisfy the cutoff. A positive proportion of the dyadic primes split completely in its normal closure. Discard primes where a reduction of $-\alpha$ has order below the required bound. Each such prime divides one of the nonzero norms of $(-\alpha)^j-1$ for $j\le O(b\log\log b)$. The sum of their logarithms is polynomial in $b$ for this fixed unit, preserving the positive proportion. This proves the claimed alternatives. [Degree-one reduction and order argument](https://arxiv.org/pdf/1810.13363#page=4)

```gp
{
Q=11763/10000; r=(1+1/Q-Q)/Q^2;
if(sum(j=0,6,r^j)<=101/100*Q^4,error("prefactor"));
L=x^10+x^9-x^7-x^6-x^5-x^4-x^3+x+1;
if(polsturm(L,[1,Q])!=1 || polsturm(L,[Q,+oo])!=0 || subst(L,x,Q)==0,error("Salem upper bound"));
}
```
