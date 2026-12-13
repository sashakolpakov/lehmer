# Which powers can vanish on the same balanced prime return

Let $n=\lceil\log_2 p\rceil$, let $x\in\mathbb F_p^\times$ have order greater than $\sqrt p$, and let $E$ be minus the logarithm of the collision probability of ordinary fair binary sums on $1,x,\ldots,x^{n-1}$. Write $h=E/n$. For disjoint $j$-subsets $A,B\subset\{0,\ldots,n-1\}$, selected uniformly as an ordered pair, put
$$
 W(T)=\sum_{i\in A}T^i-\sum_{i\in B}T^i .
$$
Fix $0<\eta<1/2$ and $0<\xi<1/12$, and assume $1/6\le j/n\le1/4-\xi$. All the following asymptotics are for $p\to\infty$ and $h\to0$. There is a set of primes of density one, depending only on $\eta$, on which the estimates hold for every such $x,j$. Probabilities denoted by $\Pr_x$ condition on the single actual event $W(x)=0$.

Choose a marked nontorsion algebraic unit $\alpha$, of degree $d$ and log Mahler measure $H$, from the original small-rank catalogue. For $a\ge1$ put $e_a=[\mathbb Q(\alpha):\mathbb Q(\alpha^a)]$, and let $P_a$ be the minimal polynomial of $\alpha^a$. In particular $e_1=1$ and $\ln M(P_a)=aH/e_a\ge H$. The $P_a$ for distinct positive $a$ differ, since their absolute logarithmic Weil heights are $aH/d$.

For every fixed $\epsilon>0$, the random set $J=\{1\le a\le p^\eta:W(x^a)=0\}$ satisfies
$$
 \Pr_x\!\left[\sum_{a\in J}\frac{a}{e_a}>(1+\epsilon)\frac{E}{nH}\right]
 \le \exp[-(\epsilon-o(1))E].
 \tag{1}
$$
For any fixed $C>0$ and any prescribed set $S\subset[1,p^\eta]$ containing $1$, if $q_S=\Pr_x(S\subset J)\ge e^{-CE}$, then
$$
 nH\sum_{a\in S}\frac{a}{e_a}\le E-\ln q_S+O_C(nh^3+\ln n).
 \tag{2}
$$
In particular if $nH/E\to1$, the probability that **any** $2\le a\le p^\eta$ passes on that same tape is at most $\exp[-(1-o(1))E]$. The case of a degree drop is included. These estimates constrain simultaneous tests at different multipliers while $E/n$ itself may be arbitrarily small.

## Simultaneous transfer of the entire tape

A dissociated subset of length $b$ contributes $b\ln2\le E$, by conditioning off those sites and the convolution contraction of collision probability. The [catalogue, (6)–(7)](dissociated-original-sites-from-several-prime-directions.md#counting-small-rank-multipliers-at-a-prime-and-across-a-dyad) supplies $P_1(x)=0$ in the prime field, $d\le n$, $H\ll h$, and a common set of candidate polynomials for all primes in a dyad $X<p\le2X$. For any fixed $\sigma>0$ this dyadic set has cardinality at most $X^\sigma$ upon requiring $h\le h_0(\sigma)$: apply the catalogue estimate at its fixed small linear rank cutoff. Its members have degree $\le n$ and $H=O(1)$. There are at most two lengths $n$ on the dyad. Dobrowolski's bound gives $H\gg(\ln(2n))^{-3}$ and hence $E\gg n/(\ln(2n))^3$. The [exact disjoint-layer comparison, (4)](equal-sums-on-every-prescribed-disjoint-sparse-layer.md) gives $\pi_j=\Pr(W(x)=0)\ge(1-o(1))e^{-E}$ uniformly on the stated density interval.

For each nonzero signed tape of width $n$, a catalogue label $P_1$, and $a\le(2X)^\eta$, either $W(\alpha^a)=0$, or
$$
 0\le\ln|N_{\mathbb Q(\alpha)/\mathbb Q}W(\alpha^a)|
       \le d\ln n+anH .
$$
In the second case a prime with $P_1(x)=0=W(x^a)$ divides that nonzero integer. Sum the numbers of its dyadic prime divisors over the indices $a$ and over all catalogue labels. This gives at most $X^{2\eta+\sigma+o(1)}$ primes per tape. For a fixed $j,n$ average this count over the **unconditioned** balanced tapes. Markov, followed by a union over $O(n)$ choices of $j,n$, shows that outside $O(X^{2\eta+\sigma+2\kappa+o(1)})$ primes the probability of any spurious vanishing is at most $X^{-2\kappa}$, simultaneously for all catalogue labels, their marked roots and all $a$. Choose fixed $\sigma,\kappa>0$ with $2\eta+\sigma+2\kappa<1$. The density-one statement follows on dyadic intervals. This exceptional set can be chosen before fixing any rate at which $h\to0$. Conditioning costs $1/\pi_j=p^{o(1)}$. The implication from native to modular vanishing always holds by evaluation in $\mathbb Z[\alpha]\to\mathbb F_p$. Thus, apart from conditional probability at most $p^{-\kappa}$,
$$
              J=\{1\le a\le p^\eta:P_a\mid W\text{ in }\mathbb Z[T]\}.
 \tag{3}
$$
This is a single exceptional event for the whole observed tape, including its primary test $a=1$.

Every genuinely accepted positive $a$ is $O(dH)$, uniformly for small $h$. Indeed the largest modulus $R$ among the conjugates of $\alpha$ satisfies $(6+10d\ln R)H\ge1$. Every zero of a nonzero signed polynomial has modulus strictly smaller than $2$, by geometric summation after dividing by its leading term. Thus $a\ln R<\ln2$ and $a\le 20(\ln2)dH$ eventually. In particular there are at most $O(n)$ possible native indices for each marked source. [House and measure bound](../../solved-conjectures/research/lehmer-mahler-measure/a-quadratic-lehmer-bound-from-the-capacity-of-a-disk-and-radial-slits.md)

## Counting the Mahler measure seen in one return

Put $u=j/n$. The balanced law is the iid ternary law of probabilities $u,1-2u,u$ conditioned on the two sign counts. Stirling bounds the cost of that conditioning by $O(n)$ uniformly in our range. Its one-site Fourier transform $1-2u(1-\cos\theta)$ lies between zero and the transform at $u=1/6$. For every monic integer unit polynomial $B$ of sufficiently small positive height $s=\ln M(B)$, multiplication on the native character group and the [fixed-bias Gaussian comparison, (1)](../../solved-conjectures/research/lehmer-mahler-measure/biased-binary-differences-and-the-largest-polynomial-residue-class.md) therefore give
$$
     \Pr_x(B\mid W)\le C_0 n\exp[E-n(s-C_0s^3)] .                    \tag{4}
$$
This applies to a reducible product and keeps the full leading constant on $s$.

For one nontorsion irreducible $B$ of arbitrary height $s$, the [periodic dissociation estimate](../../solved-conjectures/research/lehmer-mahler-measure/periodic-dissociated-powers-and-the-mahler-gap.md) supplies $c n\min(s,1)$ dissociated sites. The iid ternary word is a difference of independent binary words of bias $w$ with $w(1-w)=u$. On those sites, injectivity of binary sums gives collision probability $(1-2u)^b$ for $b$ sites. Adding the other independent sites only decreases the collision. Thus the all-height replacement for (4) is $C_0n\exp[E-c_0n\min(s,1)]$ on an individual irreducible, with absolute $c_0>0$.

Fix $K>0$. By this last estimate, outside conditional probability $O(e^{-(K+2)E})$, every accepted native index has $\ln M(P_a)\le C_Kh$. Here we summed only over the $O(n)$ possible indices in (3), and $\ln n=o(E)$. If the total native height exceeds $(1+\epsilon)h$, list the accepted indices in increasing order and stop when their sum of heights first exceeds that level. Off the removal event, their product has height between $(1+\epsilon)h$ and $(1+\epsilon+C_K)h$. The list has $O_{K,\epsilon}(1+h/H)$ entries, since each costs at least $H$. There are at most
$$
 \exp[O_{K,\epsilon}((1+h/H)\ln(2n))]=\exp[o(E)]
$$
possible stopped products, by the stated lower bounds on $H,E$. On each, (4) gives $\exp[-\epsilon E+o(E)]$. Taking $K>\epsilon+1$ and adding the exceptional event of (3) proves (1).

For (2), if $q_S\ge e^{-CE}$, (3) and (1) with $\epsilon=C+1$ imply the deterministic inequality $\sum_{a\in S}\ln M(P_a)\le(C+2)h$ for large $n$. Apply (4) directly to this prescribed product. On the event of (3) it divides $W$ whenever $S\subset J$; the additive error $p^{-\kappa}=o(q_S/n)$ can be absorbed into the logarithm. This gives (2) uniformly in $S$. Under $nH/E\to1$, every additional index alongside $1$ brings the sum to at least $2H=(2-o(1))h$. Applying (1) at each fixed $\epsilon<1$ yields the stated exponential saving.
