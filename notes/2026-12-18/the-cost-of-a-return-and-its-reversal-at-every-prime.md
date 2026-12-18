# The cost of a return and its reversal at every prime

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$, and $`\mathcal X=\{x\in\mathbb F_p^\times:\mathrm{ord}_p(x)\ge n\}`$. Take two independent uniform binary polynomials $U,V$ on the first $n$ positions and put $F=U-V$. Define
~~~math
 \begin{aligned}
 c_n(x)&=\Pr(F(x)=0),\qquad C_p=\max_{x\in\mathcal X}c_n(x)=e^{-ns},

 \\ R_p&=\Pr\big(\exists x\in\mathcal X:\ F(x)=F(x^{-1})=0\big).
 \end{aligned}
~~~
All evaluations here take place in the prime field. We include the zero difference. Write $L_s=\ln(1/s)$.

**Theorem.** For all sufficiently large primes and all sufficiently small $s$, with absolute constants,
~~~math
 \boxed{\displaystyle
      -C n\exp(-c L_s/s)
       \ \le\ \ln\frac{R_p}{C_p}
       \ \le\ C\frac{n s^{7/3}}{\ln n}.}                              \tag{1}
~~~
In particular on every sequence with $-\ln C_p=o(n)$ we have
~~~math
                    -\ln R_p=(1+o(1))(-\ln C_p).
~~~
If $s$ stays bounded away from zero, $R_p$ is exponentially small in $n$. Thus the two events have the same subexponential regime at individual primes. Both conclusions remain valid when the zero difference is excluded from both probabilities. A uniform positive exponential rate for either probability remains open.

## Independent symmetric and antisymmetric polynomials

The following estimate controls the union over all multipliers whose individual return probabilities are small. For $n\ge5$, $m=\lfloor n/2\rfloor$, and every $v\ge0$,
~~~math
 \Pr\big(\exists x\in\mathcal X:\ c_n(x)\le e^{-v},
                         \ F(x)=F(x^{-1})=0\big)
 \le 2n e^{-(v-3\ln2)/1536}+2(3/8)^m.                              \tag{2}
~~~
The factor $n$ comes from a root count after conditioning.

Let $`F^*(T)=T^{n-1}F(1/T)`$ and put $`G=F+F^*`$, $`H=F-F^*`$. At a nonzero $x$ the two desired equations are equivalent to $G(x)=H(x)=0$. Write
~~~math
            2F_i=\xi_{i,1}+\xi_{i,2}
~~~
with independent fair signs, possible since each $F_i$ is a difference of two independent bits. For $0\le i<m$, put $j=n-1-i$ and reveal just the signs
~~~math
                 \epsilon_{i,l}=\xi_{j,l}/\xi_{i,l}
                                   \qquad(l=1,2).
~~~
Conditionally the signs $\xi_{i,l}$ on the left half are still independent and fair. A pair with $\epsilon_{i,l}=1$ contributes $\xi_{i,l}(T^i+T^j)$ to $G$ and nothing to $H$. A pair with $\epsilon_{i,l}=-1$ contributes $\xi_{i,l}(T^i-T^j)$ to $H$ and nothing to $G$. When $n$ is odd the middle coefficient contributes only to $G$. Consequently $G,H$ are conditionally independent as polynomials.

Fix the revealed signs. For each $x\in\mathcal X$ let $Y_+,Y_-$ be the conditional support sizes of $G(x),H(x)$ and $A_+,A_-$ the negative logs of their conditional largest probabilities. The [binary comparison (1)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives $\ln Y_\pm\le96 A_\pm$, since fair signs are translated and scaled fair bits.

Retain only the first sign layer for the following deterministic comparison. Set
~~~math
          z_i=x^i+\epsilon_{i,1}x^{n-1-i}
                              \qquad(0\le i\lt m).
~~~
The subset sums of these $m$ steps have size at most $Y_+Y_-$. Indeed the steps of each sign occur in the respective conditional law, and allowing the remaining independent inputs can only increase support. For each $i<m-1$ put $\theta_i=\epsilon_{i,1}\epsilon_{i+1,1}$. Then
~~~math
                     z_i-\theta_i xz_{i+1}=(1-\theta_i x^2)x^i.
~~~
Both possible denominators are nonzero because $x$ has order at least five. Split a subset sum of the first $m-1$ powers into the two possible values of $\theta_i$. The formula expresses it by at most four scaled subset sums of the $z_i$. Hence the number of such sums of powers is at most $(Y_+Y_-)^4$. Two consecutive blocks of length $m-1$ leave at most three bits. By Cauchy–Schwarz for the ordinary collision probability,
~~~math
       1/c_n(x)\le|\mathrm{supp}\,U(x)|
                     \le 8(Y_+Y_-)^8
                     \le 8\exp(1536\max(A_+,A_-)).                    \tag{3}
~~~

Among the eligible $x$ with $c_n(x)\le e^{-v}$, assign each to the sign with larger $A_\pm$, resolving ties arbitrarily. This assignment depends only on the revealed signs. For the plus class expose $H$. Unless it is identically zero it gives fewer than $n$ candidates. For each candidate the remaining conditional probability that $G(x)=0$ is at most $e^{-(v-3\ln2)/1536}$ by (3) and conditional independence. Exchange $G,H$ for the minus class. Finally, before conditioning, each reflected coefficient pair satisfies $F_i=F_j$ with probability $3/8$ and $F_i=-F_j$ with the same probability. The pairs are independent. Each of $G,H$ is therefore identically zero with probability at most $(3/8)^m$, proving (2).

## Counting the large individual probabilities

We record the following uniform count for sufficiently small $b>0$ and sufficiently large $p$:
~~~math
        \ln\big(1+\#\{x\in\mathcal X:c_n(x)\ge e^{-nb}\}\big)
                     \ll \frac{n b^{7/3}}{\ln n}.                    \tag{4}
~~~
The dependence on the small measure cutoff is useful here. Collision probability is at most the largest atom. The [transfer (4)](counting-slow-ordinary-multipliers-with-a-power-saving-at-every-prime.md#transferring-the-largest-probability) therefore gives a nontorsion algebraic unit $\alpha$ reducing to $x$ with $\ln M(\alpha)\ll b$ and native negative log peak at most $2nb$. By the [degree bound (11)](a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#consequences-at-small-rates),
~~~math
                         d=\deg\alpha\ll nb^{4/3}/\ln(1/b).
~~~
Whenever the list is nonempty we have $b\gg1/(\ln n)^3$ by the [degree lower bound used in the count](counting-slow-ordinary-multipliers-with-a-power-saving-at-every-prime.md#counting-and-returning-to-the-original-prime).

Here are details retaining the small cutoff in the [exterior-factor sampling proof](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md#choose-the-folding-radius-and-the-groups-together). For squarefree monic integer polynomials of degree $d$ with $\ln M\le C_0 b$ the log count is
~~~math
 O\left(
       \frac{d b\ln(1/b)}{\ln(2d)}
                 +d^{11/16}\sqrt{\ln(2d)}+(\ln(2d))^2
   \right).                                                          \tag{5}
~~~
Use a fixed upper bound of two for the measure in all filter and approximation constants. In the notation of that proof, take $T=\lfloor(\ln d)/16\rfloor$, $D=d/T$ and the same uniform choice of folding parameter between $T$ and $2T-1$. We need only large $d$. The number of roots that can be folded is at most $C_0 b D$, since each has positive log modulus at least $T/d$. Thus its equation (4) improves to
~~~math
                \mathbb E r_i\ll b\,2^{-i}D,\qquad J_i\ll 2^iD .
~~~
Here $r_i$ is the group population and $J_i$ the number of base angular intervals. The far group has at most $C_0 bD$ roots. With the same accuracies $`\eta_i=\eta_*/(i+1)^2`$, apply the concavity estimate after (4) there to its class bound (2). Inserting $`C b\,2^{-i}D(i+1)^2`$ as the upper bound for the mean of $r_i/\eta_i$ gives expected log cost at most
~~~math
                C bD\,2^{-i}(i+1)^2\big(i+1+\ln(1/b)\big).
~~~
The far group costs $O(bD\ln(1/b))$ by the same bound with fixed accuracy. Sum over the groups and select a folding parameter of at most this mean total cost. The parameter and group sizes cost $O((\ln(2d))^2)$ in the logarithm, and the powered filter costs $O(d^{11/16}\sqrt{\ln(2d)})$ as in the linked proof. This proves (5).

For $d\ge\sqrt n$ the first term of (5) is $O(nb^{7/3}/\ln n)$ by the degree bound. Below $\sqrt n$ that term is $O(\sqrt n)$. The remaining terms, summation over degrees and the at most $n$ possible reductions per polynomial are absorbed since $b\gg1/(\ln n)^3$ on nonempty lists. This proves (4).

## The two sides of the comparison

Apply (2) with $v=4608ns$. This costs $O(ne^{-3ns}+(3/8)^m)$. For the remaining multipliers use (4) at $b=4608s$ and bound every individual probability by $C_p$. Since $s\gg1/(\ln n)^3$ by the same nonempty-list estimate, the first cost is $o(C_p)$ for sufficiently small $s$. This gives the upper bound in (1). Applying (2) at $v=ns$ alone proves exponential decay whenever $s$ is bounded below.

For the other direction select a maximizer $x$. Its negative log peak per site is at most $s$. By the [one-factor comparison (8)](one-native-factor-for-all-low-cost-congruences-at-one-multiplier.md#the-binary-count-at-every-prime) at the ordinary reading there is a nontorsion unit $\alpha$ with minimal polynomial reducing to zero at $x$ such that each modular binary class splits into at most
~~~math
                         \exp\big(C n e^{-c L_s/s}\big)
~~~
native classes at $\alpha$. This factor has $\ln M(\alpha)\ll s$ by the native peak comparison and the [native lower estimate (4)](a-sharp-linear-lower-bound-for-binary-hasse-readings.md#the-native-estimate-with-a-repeated-factor) at multiplicity one, taking the parameter $r=1$. Indeed the first term there is increasing in the log measure, with positive derivative at zero. Thus $\alpha^{-1}$ is a conjugate by [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169) for sufficiently small $s$. Every native equality therefore reduces to equalities at both $x$ and $x^{-1}$. In each modular class, Cauchy–Schwarz bounds the sum of the squared native masses below by the squared modular mass divided by the displayed splitting bound. Summing proves the lower bound in (1).

The zero difference contributes exactly $2^{-n}$. For $s$ sufficiently small this is exponentially negligible on both sides of (1), including relative to the lower bound. If the two counts omit it, the same comparison holds after adjusting constants. Outside the subexponential regime the exponential upper bound persists by inclusion.
