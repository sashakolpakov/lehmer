# Testing binary growth when every small set of steps has an injective integer box

For a prime $p$, let $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$ and take a multiplier $x$ of order at least $\lceil\log_2p\rceil$. For $I\subseteq[0,a)$ let $Y_I(x)$ be the number of distinct sums of subsets of the powers $x^i$ at the listed positions. Write $Y_a(x)$ for the full row.

Fix any integer $s\ge2$. There is an explicit integer $K=K(s)$ such that the following restricted problem is equivalent to uniform exponential growth of $Y_a(x)$. Choose the positions in advance by

~~~math
 \ell=\lfloor\log_2 a\rfloor,\quad \tau_a=K+\ell/a,\quad
 I_a=\{\lfloor j\tau_a\rfloor:j\ge0,\ j\in\mathbb Z,\ j\tau_a\lt a\}.
~~~

Prove that $Y_{I_a}(x)\ge\exp(c_s|I_a|)$ for some $c_s>0$ at every sufficiently large prime and every eligible $x$ passing the following test. For **every** $2\le t\le s$ and **every** choice of distinct indices $i_1,\ldots,i_t$ in $I_a$, the map

~~~math
 (b_1,\ldots,b_t)\longmapsto \sum_{j=1}^t b_j x^{i_j}\pmod p,
 \qquad 0\le b_j\le H_t(p)=
 \left\lfloor\frac{(p/\log p)^{1/t}}{\log\log p}\right\rfloor
~~~

is injective on the indicated integer box. Its image has $p^{1-o(1)}$ elements for every fixed $t$. The exponent $1/t$ in the side length is maximal by cardinality. In graph terms, in the additive Cayley graph with these $t$ labeled generators and their negatives, the labeled ball of radius $\lfloor(H_t(p)-1)/2\rfloor$ agrees with that of the standard grid $\mathbb Z^t$. Indeed distinct vertices or a spurious edge would give a nonzero relation with each coordinate at most $H_t(p)$ in magnitude.

The binary exponent on these restricted inputs remains open. The implication from full uniform growth holds for every choice of $s$. Conversely it suffices to establish the positive exponent for any one fixed choice. The sample has $a/K+o(a)$ sites and at most $(\log_2 a)/K$ gaps of length $K+1$, with the other gaps of length $K$. [Original three-site test and sampling rule](a-prescribed-almost-arithmetic-list-for-the-three-site-interval-test.md)

## Choosing a width with no native linear relation on these samples

Write $C_t$ for the bound on the number of minimal linear dependence patterns on $t$ powers in the linked theorem, with exponents normalized by translation. Take $K>64\sum_{t=2}^s C_t$. If the full exponential estimate fails, take a sequence of nontorsion algebraic units $\alpha$ with $H=\log M(\alpha)\to0$, all distinct conjugates having nontorsion quotient, and $d=\deg\alpha\to\infty$. Their conjugates have multiplicative rank at least $s$ eventually, since degree at rank $q$ is at most $3^{q^2}$ under this quotient hypothesis. Each actual minimal dependence on at most $s$ sites is a translate of one of at most $\sum_{t=2}^s C_t$ patterns. Its span $S$ satisfies $S\gg_s d/H$ by the sparse-factor bound. Every linear dependence contains a minimal one. [Existence of the sources](a-prescribed-almost-arithmetic-list-for-the-three-site-interval-test.md#choosing-the-width-before-reduction) · [Uniform circuit count and span bound](how-many-minimal-linear-dependencies-among-powers-have-a-fixed-number-of-terms.md)

Let $A$ be the least power of two at least $d\log(2d)/\sqrt H$. For real $u\in[A,2A)$ put $f(u)=(K+(\log_2 A)/u)^{-1}$. The image has length $J\asymp_K(\log A)/A$. For every listed span $S<2A$ we have $SJ\gg_{s,K}1/\sqrt H$. The fraction of this image where the distance from $Sf(u)$ to an integer is at most $2/K$ is at most $4/K+2/(SJ)$, measured in the image coordinate. After excluding these parts for all listed spans, some $u$ remains. Rounding down to $a$ changes each $Sf(u)$ by $O_K((\log A)/A)$. The distance at $a$ is thus greater than $1/K$, whereas a difference $v$ between sampled indices always has $v/\tau_a$ within $1/K$ of an integer. Spans at least $2A$ also cannot occur. **Every set of at most $s$ sampled native powers is linearly independent over $\mathbb Q$.** At this same width the embedding box gives $\log Y_a(\alpha)\le aH+d\log(Ca)$, and hence $\log Y_{I_a}(\alpha)/|I_a|=O_{s,K}(\sqrt H)$. Here $\log A\asymp\log d$ by Voutier's lower bound on $H$. [Width selection and its estimates](a-prescribed-almost-arithmetic-list-for-the-three-site-interval-test.md#choosing-the-width-before-reduction)

## Keeping the integer boxes after reduction

In the dyad $(X,2X]$ with $X=2^{2^a}$, every prime has natural width $a$. For $F=\mathbb Q(\alpha)$ the prime ideal estimate gives $\gg X/\log X$ degree-one prime ideals in that dyad, uniformly along the chosen sequence. The field discriminant satisfies $\log|D_F|\le d\log d+2(d-1)H$ and $a/(d\log d)\to\infty$, which suffice for the unconditional estimate including its exceptional-zero term. Removing the ideals at which the order is too small costs $O(d+\log X)$. [Uniform prime ideal estimate and order sieve](a-prescribed-almost-arithmetic-list-for-the-three-site-interval-test.md#primes-whose-natural-width-is-the-selected-width)

For each $2\le t\le s$ let $h$ be the maximum of $H_t(p)$ over the dyad. If one of the boxes fails, after dividing out the least power the prime ideal divides a nonzero algebraic integer

~~~math
 c_1+c_2\alpha^{j_2}+\cdots+c_t\alpha^{j_t},
 \qquad 0\lt j_2<\cdots\lt j_t\lt a,\qquad |c_i|\le h .
~~~

Only patterns coming from chosen tuples need be counted, so native independence ensures nonvanishing. There are $O_t(a^{t-1}h^t)$ such choices, including choices with zero coefficients. Each absolute norm has logarithm at most $d\log(th)+aH$. Hence it excludes $O_t(d)$ degree-one prime ideals of norm greater than $X$, counting distinct ideals above a rational prime separately. Since $a\asymp\log\log X$ and $h^t\ll_t X/((\log X)(\log\log X)^t)$, the total is $O_t((d/a)X/\log X)=o(X/\log X)$. Summing over $t\le s$ leaves eligible scalar reductions with all the claimed boxes simultaneously injective. Their binary supports can only shrink under reduction. As $H\to0$ this contradicts any uniform positive exponent on the restricted inputs.

For the forward implication, lexicographically first words representing full sums and Shearer's inequality on the translates of any mask $I\subseteq[0,a)$ give $\log Y_I(x)\ge |I|\log Y_a(x)/(2a-1)$. The full exponent $c$ therefore supplies $c_s=c/2$ on the prescribed list. [Translate-cover proof](a-prescribed-almost-arithmetic-list-for-the-three-site-interval-test.md#choosing-the-width-before-reduction)

In particular, failure yields a single sequence of sampled lists of increasing lengths for which the normalized binary support logarithm tends to zero, while the box test eventually holds at every fixed arity. At stage $s$, use the rule with $K(s)$ and choose a witness with at least $s$ sampled positions and rate below $1/s$. The stride can grow along this diagonal sequence. The theorem above for one prescribed sampling rule holds with $s$ and its stride both fixed.

For each fixed $3\le t\le s$ and $\theta<(t-2)/t$, the box test alone ensures that a translated and dilated interval of length $p^\theta$ contains at most $t-1$ sampled powers at all sufficiently large primes. Indeed, $t$ sites in an interval of length $L$ give a relation on their $t-1$ integer differences with coefficients of size $O_t(L^{1/(t-2)})$: their integer combinations with coefficients in $[0,h]$ occupy an interval of length $O_t(hL)$, so two combinations coincide once $(h+1)^{t-1}>O_t(hL)$. Expanding the relation into the original $t$ sites preserves this bound up to a fixed factor.

On the witness primes the interval length can simultaneously be increased to

~~~math
 L_t(p)=\left\lfloor
 \left(\frac{p}{(\log p)(\log\log p)^t}\right)^{(t-2)/(t-1)}
 \right\rfloor \qquad (3\le t\le s).
~~~

Indeed the native differences are independent. After normalization there are $O_t(a^{t-1})$ exponent lists and $O_t(L_t^{(t-1)/(t-2)})$ possible tuples of coefficients on the differences. The norm argument thus removes $O_t(d a^{t-1}L_t^{(t-1)/(t-2)})$ prime ideals, taking the maximum length on the dyad. This is $O_t((d/a)X/\log X)=o(X/\log X)$. The restricted problem can therefore additionally require at most $t-1$ sites in every interval at this single explicit scale for each $t$.
