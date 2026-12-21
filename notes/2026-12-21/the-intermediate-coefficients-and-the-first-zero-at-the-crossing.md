# The intermediate coefficients and the first zero at the crossing

## One test for all intermediate sizes

Use either the first $n$ powers of a nontorsion algebraic unit, or the first $n$ powers of $x$ modulo an $n$-bit prime $p$ with $`\mathop{\mathrm{ord}}_p(x)\ge n`$. Put $F=[0,n)\cap\mathbb Z$. Let $C_U$ be the probability of equal sums of the powers at two independent uniform subsets of $U\subseteq F$. Suppose $a=-(\ln C_F)/n\to0$. Use positive integers $b$ with $ba\to c\in(0,\infty)$ and the polynomial

~~~math
       Z_b(w)=\sum_{k=0}^n L_k(b)(w-1)^k,\qquad
       L_k(b)=\sum_{|U|=k} C_U^b .
~~~

Write $r=1-e^{-c}$. At $k/n\to\xi$ the [coefficient upper bound (8)](covering-small-collision-costs-by-a-few-sets-of-positions.md#the-sets-attaining-the-coefficient-bound) is

~~~math
       \frac1n\ln L_k(b)\le
       \begin{cases}
           -\xi\ln(e^c-1)+o(1),&0<\xi\lt r,
           \\ h_2(\xi)-c+o(1),&r\le\xi\le1 ,
       \end{cases}                                                   \tag{1}
~~~

where $h_2$ is binary entropy in nats. Above and at $r$ equality follows from $C_U\ge C_F$. We study the whole open interval below $r$.

Let $t$ be the first slope of the integer relation lattice on $F$, the least log covolume per rank of a nonzero sublattice. Define

~~~math
    K(I)=\min_{M\subseteq\Lambda_I}
     \{\ln\det M+\sqrt t(|I|-\mathop{\mathrm{rank}}M)\}
~~~

on finite sets of integer positions, using the integer relations $\Lambda_I$ at the given reading, and $\det 0=1$. By the [first slope comparison (3)](the-full-mask-transition-at-the-original-width.md#comparing-the-first-slope-with-the-collision-count), $t\sim a$. Say a sequence $V\subseteq F$ is tight if $K(V)=t|V|+o(nt)$.

For the main result assume that every tight sequence, also on subsequences, satisfies

~~~math
   \sup_{\theta\in\mathbb R}
       \left|\sum_{i\in F}\left(\mathbf1_V(i)-\frac{|V|}{n}\right)
                               e^{2\pi\mathrm i i\theta}\right|=o(n).                  \tag{2}
~~~

This is a conclusion of the [Fourier estimate (2)](all-frequencies-at-the-finite-width-crossing.md#uniformity-of-the-sets-attaining-the-first-slope) in the finite width regime specified below. In the prime case it is enough to work with $t,K$ at a unit preserving all the binary equalities, since every coefficient is identical. We give a version without (2) as well.

**Theorem.** If equality up to $o(1)$ occurs in (1) for **one** choice of $c$ and $\xi$ with $0<\xi<r$, then on that same sequence of readings there is equality for **every** choice of positive integers $b$ and sizes $k$ with $ba\to c'\in(0,\infty)$ and $k/n\to\xi'\in(0,1)$. The values $c'$ and $\xi'$ need not agree with the original ones.

Conversely, suppose at even one such interior test there is a fixed positive loss in (1). Then for every $b$ with $ba\to c'\in(0,\infty)$ and every compact subinterval of $(0,1-e^{-c'})$ the loss is bounded below by a positive constant uniformly on that subinterval. In this case let $s_n$ be the real number at which the logarithmic derivative of $Z_b$ in log radius is $n/2$. Then $s_n\to c'$ and

~~~math
  \boxed{\displaystyle
    \frac{Z_b(\exp(s_n+z/n))}{Z_b(\exp s_n)}
                    \longrightarrow \frac{1+e^z}{2}
           \quad\text{locally uniformly on }\mathbb C .}              \tag{3}
~~~

In particular there is a zero of log modulus $s_n+o(1/n)$ and argument $(\pi+o(1))/n$. The least absolute argument among all zeros is asymptotic to $\pi/n$.

These are implications along sequences. A sequence alternating between different behaviors need not itself have a limit. At $c=\ln2$, one may test just $k=\lfloor n/4\rfloor$. The alternatives are distinguished by whether $L_k(b)$ has log size $o(n)$ or has exponential decay, passing to a subsequence when necessary. We do not decide this test in general.

## Ordinary probabilities and tight sets

Let $R=e^{ba}$ and $\rho=1-1/R$. Define a random set $D$ by its probability generating polynomial in separate variables. Use $b$ independent uniform characters of the additive group, with character values at power $i$ denoted $e^{\mathrm i\theta_{i,j}}$. For a unit use Haar measure on the character torus of the order it generates. Put $X_i=\prod_{j=1}^b\cos^2(\theta_{i,j}/2)$. The [two positive expansions](the-zeros-of-a-generating-function-of-collision-counts.md#two-positive-expansions) give

~~~math
    \mathbb E\prod_{i\in D} w_i
       =\frac{\mathbb E\prod_{i\in F}(1-X_i+R w_i X_i)}{Z_b(R)} .
~~~

Indeed all coefficients on the right are nonnegative and sum to one. Retain each site in $D$ independently with probability $\rho$, obtaining $J$. Substitution $w_i\mapsto 1-\rho+\rho w_i$ gives the exact law

~~~math
             \Pr(J=U)=\frac{(R-1)^{|U|} C_U^b}{Z_b(R)} .             \tag{4}
~~~

Here $1\le Z_b(R)=e^{o(n)}$ by (1), or by the [real pressure (4)](the-zeros-of-a-generating-function-of-collision-counts.md#two-positive-expansions). For the endpoint near size zero one can bound $L_k(b)$ by $\binom nk$.

For each $0<u<1$ the following statements are equivalent without (2).

1. There are tight sets of density tending to $u$.
2. For $k/n\to r u$ the probability $\Pr(|J|=k)$ is $\exp(o(n))$.
3. For every fixed $\epsilon>0$, $\Pr(\big||D|/n-u\big|<\epsilon)=\exp(o(n))$.

Here $\exp(o(n))$ for a probability means that its negative log divided by $n$ tends to zero. Statement 2 is equality in (1) at $\xi=ru$.

For the equivalence of 1 and 2, write $B(V)=-\ln C_V$. Use the [cover and single-set formula](covering-small-collision-costs-by-a-few-sets-of-positions.md#reduction-to-the-subsets-of-one-set), which works also on the character torus as explained in the [transfer argument](residue-distribution-inside-a-large-collision-coefficient.md#transferring-the-estimate-to-a-weighted-random-set). It gives

~~~math
   \ln L_k(b)=\max_{|V|\ge k}
           \left(\ln\binom{|V|}{k}-bB(V)\right)+o(n).
~~~

The scalar Fourier bound gives $B(V)\ge(1-o(1))K(V)$ uniformly by using the auxiliary integer $\lfloor1/t\rfloor$ in the [cost estimate (3)](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#a-scalar-estimate-on-arbitrary-subsets). Also $K(V)\ge t|V|$ by padding. As a function of $z=|V|/n$, the exponent $z h_2(\xi/z)-cz$ has its unique maximum at $\xi/r$ for $\xi<r$, by differentiation. Thus equality forces tightness at the indicated density.

In the other direction remove all inactive sites of a largest-rank minimizer for $K(V)$. Each costs $\sqrt t$, so $o(n)$ sites are lost. The active set $V'$ has $K(V')\le K(V)$, and the [active coordinate and projection bounds](covering-small-collision-costs-by-a-few-sets-of-positions.md#estimates-at-a-small-lattice-threshold) give $B(V')\le(1+o(1))K(V')$. Indeed the codimension on this set is $O(K(V')/\ln(1/t))$, and Shannon entropy is bounded by the log covolume plus a constant times this codimension. Since $r<1$, eventually $|V'|>k$. Testing $V'$ gives equality.

Given $|D|=m$, the size of $J$ is binomial with parameters $m,\rho$. If $|m/n-u|\ge\epsilon$, the probability of $|J|=k$ is exponentially small by bounded differences. This gives 3 from 2. For the converse take a neighborhood of $u$ of radius tending to zero sufficiently slowly in 3. On that neighborhood the binomial probability at $k$ is $\exp(o(n))$ uniformly by Stirling's formula.

In particular, the set of such $u$ in the ordinary positive expansion is independent of the positive limiting value of $ba$. It contains the endpoints as well in the neighborhood formulation. At one use the leading term $R^n C_F^b=1$. At zero use the [constant term bound (3)](the-zeros-of-a-generating-function-of-collision-counts.md#two-positive-expansions). For the torus version of that bound a single phase is uniform on the circle, with mean negative log of its squared sine equal to $2\ln2$, so no exclusion of zero frequencies is required.

## Producing every density by small translations

Here we need only one tight sequence $V$ of limiting density $u\in(0,1)$ satisfying (2). A translate by $h=o(n)$ clipped to $F$ is tight. Indeed $K$ is increasing and translation invariant and clipping loses at most $|h|$ sites, so its excess over $t$ times size rises by at most $t|h|$. Unions and intersections of tight sets are tight by [submodularity](residue-distribution-inside-a-large-collision-coefficient.md#near-equality-forces-balanced-counts) and $K(W)\ge t|W|$ inside $F$.

We claim that for any sequence of sets $A\subseteq F$ one may choose $h=o(n)$ with

~~~math
               |A\cap(V+h)|=u|A|+o(n).                               \tag{5}
~~~

Work first on the cycle of positions. With Fourier coefficients normalized by $1/n$, put $f=\mathbf1_V-|V|/n$. Parseval gives

~~~math
     \mathbb E_h\left|\mathbb E_x \mathbf1_A(x)f(x-h)\right|^2
        =\sum_j|\widehat{\mathbf1_A}(j)|^2|\widehat f(j)|^2
        \le\max_j|\widehat f(j)|^2=o(1).
~~~

Restrict to $|h|\le\epsilon_n n$ for $\epsilon_n\to0$ sufficiently slowly. The mean square still tends to zero, and returning to the line changes at most $|h|$ sites. This proves (5). The same shift works for any fixed finite list of sets by adding their squared errors. In fact for this argument it suffices that (2) hold on the grid $\theta=j/n$ for this one $V$.

Starting with $V$, at each step use (5) on every cell of the partition generated by the previous translates. This gives arbitrarily many, but fixed in number, translates with the pattern densities of independent Bernoulli variables of parameter $u$. Every monotone Boolean combination of them is tight since it can be built by unions and intersections. For $l$ translates order their binary membership strings lexicographically. Any final segment is monotone. The limiting mass of the largest single string is at most $\max(u,1-u)^l$. Thus final segments approximate every density in $[0,1]$ to within this error. A diagonal choice with $l$ increasing sufficiently slowly gives a tight sequence at every prescribed density. No quantitative rate in (2) is needed.

The three equivalent statements now prove the first implication of the theorem. For the second, any failure of uniform strict loss on a compact interior subinterval would give a subsequence attaining (1) with an interior limiting density, contradicting the assumed loss at the original test by the first implication.

## Without Fourier uniformity

There is still an interval of attainable densities under a weaker hypothesis. Suppose $V$ is tight and for a measurable $0\le g\le1$ on $[0,1]$ put $`g_i=n\int_{i/n}^{(i+1)/n}g(x)\,dx`$. Assume that all discrete Fourier coefficients of $\mathbf1_V-g_i$, with the preceding normalization, tend uniformly to zero. Then every $u'$ in

~~~math
            \boxed{\displaystyle
              |\{g=1\}|\le u'\le |\{g>0\}|}                          \tag{6}
~~~

occurs as a limiting density of tight sets. Vertical bars on subsets of the unit interval denote length. This includes a profile varying on the macroscopic scale.

Indeed $\mathbf1_V$ converges weakly against bounded measurable test functions on the unit interval to $g$, viewing its entries as step functions. Test first against trigonometric polynomials and then use approximation in $L^1$. In (5) subtract $g_i$ instead of the constant. For $h=o(n)$ the mean absolute change in the $g_i$ under translation tends to zero by continuity of translation in $L^1$. Thus the right side of (5) becomes $\sum_{i\in A}g_i+o(n)$. Use simultaneously the preceding cells intersected with intervals having rational endpoints, taking a slowly increasing finite list. Inductively each cell with $a$ ones in $l$ bits has weak limit $g^a(1-g)^{l-a}$. The induction uses $g$ itself as a test function against the previous cells.

Use the final segments as before. The all-ones string has limiting mass $\int g^l$ tending to $`|\{g=1\}|`$, and the complement of the all-zeros string has limiting mass $1-\int(1-g)^l$ tending to $`|\{g>0\}|`$. The largest mass of any other string is bounded by $\int_{0<g<1}\max(g,1-g)^l$, tending to zero. This proves (6) by a diagonal choice. Macroscopic balance by itself would not justify (5). For instance, on an even cycle a set of alternate sites always meets a translate of itself in either the whole set or the empty set.

## The first zero in the strict case

For the new sequence with $ba\to c'$ write $r=1-e^{-c'}$. In the second alternative the law of $|D|/n$ at $R$ places at most $e^{-\gamma_\epsilon n}$ mass on $[\epsilon,1-\epsilon]$ for each fixed $\epsilon>0$. Indeed given such a size for $D$, the conditional probability that $|J|/n$ belongs to $[r\epsilon/2,r(1-\epsilon/2)]$ tends to one uniformly by binomial concentration. Use (4) and the uniform strict loss in (1).

For real $s$, tilt the law of $D$ by the factor $\exp((s-ba)|D|)$ and normalize. The mean of $|D|/n$ is the derivative of $n^{-1}\ln Z_b(e^s)$, strictly increasing from zero to one by positivity of the two extreme coefficients and the variance formula. Thus $s_n$ is uniquely defined by

~~~math
                  e^{s_n}Z_b'(e^{s_n})/Z_b(e^{s_n})=n/2 .
~~~

At $s=ba+\delta$ with fixed $\delta>0$ the new mass below $1-\epsilon$ is at most $\exp(-\delta\epsilon n+o(n))$ by the original mass at one. Likewise at $s=ba-\delta$ use the mass at zero. Hence $s_n-ba=o(1)$. The change to $s_n$ multiplies probabilities by at most $\exp(o(n))$, preserving exponential decay on every compact interior interval. Since the mean is exactly $1/2$, the new law converges to equal masses at zero and one. Its moment generating function at $z$ is the ratio in (3). Convergence is locally uniform by bounded support, for instance by a uniformly convergent exponential series on compact sets.

The limiting function has a simple zero at $\mathrm i\pi$. Rouché's theorem on small circles around this point gives zeros at $z=\mathrm i\pi+o(1)$ for the ratios. On the other hand a polynomial of degree $n$ with nonnegative coefficients and positive constant term cannot vanish for $|\arg w|<\pi/n$. After rotation by $-n\arg(w)/2$ all its nonzero terms have positive real part. This proves the assertion about the nearest angle. The first-zero estimate was deduced from the strict case. It alone need not imply exponential suppression of the interior.

## Which sets contribute in either case

In the setting of [the finite width theorem (1)](all-frequencies-at-the-finite-width-crossing.md#uniformity-of-the-sets-attaining-the-first-slope), one can test the actual set $D$ in the ordinary expansion, with no conditioning on its size. For each fixed $j\ge2$ and $\epsilon>0$, some $\gamma>0$ gives

~~~math
            \Pr\left(
               \|\mathbf1_D-|D|/n\|_{U^j(\mathbb Z/n\mathbb Z)}
                    \ge\epsilon\right)\le e^{-\gamma n}.             \tag{7}
~~~

The same bound holds for the retained set $J$. The theorem uses $\sqrt H$ instead of $\sqrt t$ in $K$. Since $H\le t$ and $\sqrt H>t$ there, tightness at $\sqrt t$ implies tightness at that smaller threshold. The result can also be used if one works from the start with the smaller threshold, since $t=O(H)$ there.

To prove (7) first use (4). If the assertion for $J$ fails for every fixed saving, pass to a sequence where the bad probability is $\exp(o(n))$. Some size $k$ carries this much bad probability to exponential order. We can take $k/n\to\xi$. Densities tending to zero or one already give a vanishing norm by bounding the absolute cube product by the absolute first factor. Densities strictly above $r$ are exponentially unlikely by (4) and (1), since the exponent there is strictly negative after adding $\xi\ln(e^c-1)$. Thus $0<\xi\le r$.

Assign each $k$-set to a witnessing pair $(S,V)$ in the [subexponential cover (1)](covering-small-collision-costs-by-a-few-sets-of-positions.md#a-small-subset-determines-a-larger-set). A single pair carries bad weight $\exp(o(n))$ in (4). Its assigned probabilities are bounded above by $(R-1)^k C_V^b\exp(o(n))$ since $B(V)-B(S)=o(na)$. Even allowing all $k$-subsets of $V$, the exponent is at most zero. Thus $V$ is tight by the same maximization as before, including the boundary case $\xi=r$ when $|V|/n\to1$. The [centered Gowers estimate (2)](all-frequencies-at-the-finite-width-crossing.md#uniformity-of-the-sets-attaining-the-first-slope) applies to $V$. A uniform $k$-subset of $V$ differs from $(k/|V|)\mathbf1_V$ by $o(1)$ in the norm, with exponentially small probability of any fixed deviation, by the [cube concentration estimate (9)](local-fourier-bounds-and-translation-invariance-in-gowers-norms.md#the-collision-coefficient). Hence only an exponentially small fraction of these subsets can be bad, a contradiction.

Finally, conditional on any fixed $D$, independent thinning gives the same concentration for $\mathbf1_J-\rho\mathbf1_D$, uniformly in $D$. In the proof of that estimate the distinct-vertex centered products now have mean exactly zero and the martingale exposes independent Bernoulli choices. Also $||J|-\rho|D||/n$ exceeds any fixed tolerance with exponentially small probability. The triangle inequality and $\rho\to r>0$ give (7) for $D$.

For example the [application at the lower degree bound](all-frequencies-at-the-finite-width-crossing.md#application-at-the-lower-degree-bound) supplies the hypotheses at strict degree records with $H(\ln d/\ln\ln d)^3\to9/4$ and $n=\lceil A d\ln d/H\rceil$, for every fixed $A>1/14$. Such sequences have not been shown to exist. Even in this range the argument permits intermediate densities provided their sets are sufficiently uniform. The absolute positive lower bound on $a$ remains open.
