# The first nonperiodic binary digit of the unthresholded score series

For a minimal polynomial $P$ of a nontorsion algebraic unit, let $P^{[n]}$ have the $n$th powers of its roots with multiplicity. Use the unrestricted integer score $G_n=\min_P 2^{\deg P}\|P^{[n]}\|_1$ and its ordinary generating series $S(q)=\sum_{n\ge1}G_nq^n$. The degree-ten benchmark is the Salem polynomial

~~~math
      P_0(T)=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1 .
~~~

A first drop means that a nontorsion unit has measure below $M(P_0)$, equivalently that the unrestricted score beats the benchmark at some dyadic width at least 64. The binary digit studied here is taken directly from every coefficient of $S$:

~~~math
             b_n=\left\lfloor G_n/2048\right\rfloor\bmod 2.
~~~

**At the benchmark**, $G_n\bmod 2048$ is eventually periodic. At the next precision, $G_n\bmod4096$ and even $b_n$ disagree on a lower density of at least $40/837$ with every finite-automaton prediction in any fixed integer base $k\ge2$. The optimum for both sequences is exactly

~~~math
                       D=\frac{30}{31}\min(\lambda,1-\lambda),         \tag{1}
~~~

and a periodic prediction attains it. Here $\lambda$ is the probability that the following trigonometric polynomial is negative under four independent uniform angles $t_i$ in $[0,2\pi)$, where $c_i=\cos t_i$:

~~~math
                     B(t)=6+8\sum_{i<j}c_i c_j+16c_1c_2c_3c_4 .
~~~

**After a first drop**, $G_n\bmod4096$ is eventually zero. Thus $4096$ is the first power-of-two precision at which failure of periodic approximation in density can occur. The bit series $\sum b_nq^n$ over $\mathbb F_2$ is transcendental over $\mathbb F_2(q)$ at the benchmark and a polynomial after a drop, by Christol's theorem. For comparison with congruence modular forms themselves, the coefficients of every integral holomorphic form of positive integral weight disagree with the full $G_n$ modulo $4096$ on a set of natural density exactly $30/31$ at the benchmark and zero after a drop. [Christol's theorem](https://www.numdam.org/item/BSMF_1980__108__401_0/) · [Serre's divisibility theorem](https://www.numdam.org/item/SDPP_1974-1975__16_1_A15_0.pdf#page=2)

## The two possible coefficient tails

At every width at least 4096 the minimum through degrees below 20 is $2^{10}\|P_0^{[n]}\|_1$. If all measures are at least $M(P_0)$, degrees at least 20 have score at least $2^{20}M(P_0)^n$, which bounds the benchmark above. If some unit has smaller measure, its score beats the benchmark at all sufficiently large widths, so every winner there has degree at least 20 and $2^{20}\mid G_n$. These statements treat all integer widths. [Degree comparison and its arithmetic input](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md)

Write $P_0^{[n]}(T)=\sum_{i=0}^{10}a_i(n)T^i$ and $L_n=\sum_i|a_i(n)|$. Reciprocity gives $a_i=a_{10-i}$. All $a_i\bmod4$ are periodic functions of $n$, because they are coefficients of the characteristic polynomial of $C^n$ for the companion matrix $C\in\mathrm{GL}_{10}(\mathbb Z/4\mathbb Z)$. Modulo two, $P_0$ is the product of distinct irreducible quintics whose roots have order 31. Consequently $C^{31}\equiv I\bmod2$, and $L_n\equiv P_0^{[n]}(1)\equiv\mathbf1_{31\nmid n}\bmod2$. In particular at the benchmark the ordinary scores satisfy $G_n\equiv1024\mathbf1_{31\nmid n}\bmod2048$ eventually. [Quintic factorization and orders](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md#the-modular-unit-of-one-polynomial)

In the next digit use the exact congruence

~~~math
                   L_n\equiv 2\sum_{i<5}a_i(n)+|a_5(n)|\pmod4.       \tag{2}
~~~

When $31\mid n$, $a_5$ is even and $|a_5|\equiv a_5\bmod4$. Hence $L_n\equiv P_0^{[n]}(1)=\det(I-C^n)\equiv0\bmod4$, since every entry of $I-C^n$ is even. When $31\nmid n$, $a_5$ is odd. Its two signs in (2) give the two distinct odd residues. On each class of a fixed period of $C\bmod4$ divisible by 31, the sign alone decides which residue occurs. Serre's theorem makes the integral coefficients of every holomorphic congruence modular form of positive integral weight divisible by 4096 at density one. Comparison with the zero and nonzero classes just calculated proves the modular-form density assertion.

## The changing sign of the middle coefficient

Write the roots of $P_0$ as $\tau,\tau^{-1}$ and $e^{\pm i\theta_j}$ for $1\le j\le4$, where $\tau>1$. The four representatives $e^{i\theta_j}$ are multiplicatively independent modulo roots of unity. In any proposed torsion relation, take a Galois automorphism sending a particular representative to $\tau$. Its inverse is the only root sent to $\tau^{-1}$, and the other three representatives are sent to the unit circle. Taking absolute values makes the chosen exponent zero. This holds for each index. Thus $n\theta=(n\theta_1,\ldots,n\theta_4)$ is Haar equidistributed on the four-torus on every arithmetic progression.

Let $Q_t(T)=\prod_{j=1}^4(T^2-2\cos(t_j)T+1)$. Its central coefficient is exactly $B(t)$. Multiplying $Q_{n\theta}$ by $T^2-(\tau^n+\tau^{-n})T+1$ gives

~~~math
                   a_5(n)=-(\tau^n+\tau^{-n})B(n\theta)+O(1),         \tag{3}
~~~

because $Q_t$ has uniformly bounded coefficients. The zero set of the nonzero real-analytic function $B$ has Haar measure zero. By applying equidistribution away from $|B|\le\epsilon$ and then sending $\epsilon$ to zero, the sign of $a_5$ agrees with the sign of $-B(n\theta)$ outside a set of density zero.

Both signs occur with a fixed margin in density. If all four cosines have the same sign then $B>0$, giving $1-\lambda\ge1/8$. For $B<0$ choose a single minority sign with magnitude $u>\sqrt3/2$ and three cosines of the opposite sign with magnitudes $v,w,t>1/2$. The polynomial is then

~~~math
                     6+8(vw+vt+wt)-u[8(v+w+t)+16vwt].
~~~

It is affine in each of $v,w,t$ separately. At vertices of $[1/2,1]^3$ its possibilities are $12-14u$, $16-20u$, $22-28u$, and $30-40u$, all negative. The eight choices of signs are disjoint, each of measure $(1/6)(1/3)^3$. Thus $\lambda\ge4/81$, which gives $D\ge40/837$.

## The optimum over all automatic predictions

An automatic sequence is the output of a finite automaton reading the digits of $n$ in a fixed base. For any bounded automatic weight $w_n$ and any irrational $\xi$, the averages of $w_ne^{2\pi i n\xi}$ tend to zero. Products with indicators of arithmetic progressions and indicators of particular output values are also automatic. By multiplicative independence, every nonconstant torus character evaluated at $n\theta$ gives such an irrational frequency. Trigonometric approximation now gives, for either sign chamber $U$ of $B$ and any such weight with $|w_n|\le1$,

~~~math
          \frac1N\sum_{n\le N}w_n\mathbf1_U(n\theta)
                 =\mathrm{Haar}(U)\frac1N\sum_{n\le N}w_n+o(1).        \tag{4}
~~~

Indeed continuous majorants and minorants approximate each chamber indicator in Haar mean, since its boundary has measure zero. The unweighted equidistribution bounds the errors from these approximations even if the automatic weight has no limiting average. [Eisner and Konieczny, Proposition 5.1](https://arxiv.org/pdf/1710.08643#page=11)

Fix a residue of the period in (2) outside multiples of 31. The two possible actual outputs there have proportions $\lambda$ and $1-\lambda$ independently of any proposed automatic output, in the sense of (4). Its fraction of errors on this class is at least $\min(\lambda,1-\lambda)$ up to $o(1)$ when normalized by the class size. Outputs different from both possible values can only increase the error. The same argument applies to the single bit $b_n$, since the two residues have different bits. There is no unavoidable error on multiples of 31. Choosing the more frequent output on each periodic class attains (1).

## At prime indices, including Hecke traces

Allow a prediction at $p$ to be any function of its Frobenius conjugacy class in one fixed finite Galois extension of $\mathbb Q$, outside the ramified primes. This includes the trace of any fixed continuous finite-image Galois representation and any fixed function of finitely many such traces. For a normalized cuspidal newform of integral weight at least two with rational integer coefficients, its $p$th Hecke eigenvalue modulo $4096$ is such a prediction: use a stable lattice in the associated 2-adic representation and reduce modulo $2^{12}$. [Galois representation and Frobenius trace, Theorem 2.2](https://aif.centre-mersenne.org/item/10.5802/aif.3392.pdf#page=7)

At the benchmark the minimum relative prime-density of disagreement of $G_p\bmod4096$ with all these Frobenius-class predictions is

~~~math
                        \min(\lambda,1-\lambda)\ge4/81 .               \tag{5}
~~~

The same equality holds for the bit $b_p$. After a first drop the zero prediction is exact for all sufficiently large primes.

To prove (5), adjoin to the predicting field the roots of unity of order equal to the period used in (2). This makes the relevant residue of $p$ constant on each Frobenius class. For any nonzero $m\in\mathbb Z^4$ put $\xi=m\cdot\theta/(2\pi)$. The algebraic number $e^{2\pi i\xi}$ has infinite order. The linear-forms-in-logarithms theorem applied to this number and $-1$ gives $\|s\xi\|_{\mathbb R/\mathbb Z}\gg_m s^{-K_m}$ for integers $s\ge1$ and some finite $K_m$. Indeed take the fixed logarithm $2\pi i\xi$ and subtract twice the nearest integer to $s\xi$ times $\log(-1)=i\pi$ from $s$ times that logarithm. The resulting form is nonzero and its integer coefficients are $O_m(s)$. [Baker and Wüstholz](https://doi.org/10.1515/crll.1993.442.19)

For each fixed Frobenius class $\mathcal C$, the prime exponential-sum theorem of Ji, Kazdan and McDonald gives

~~~math
        \sum_{p\le X,\,\mathrm{Frob}_p\in\mathcal C}
                       (\ln p)e^{2\pi i p\xi}=O_m(X^{1-\eta_m})
~~~

for some $\eta_m>0$, allowing the constants to depend also on the field. In detail, apply Dirichlet approximation with cutoff $X^{1/2}$ and reduce the fraction. Its denominator $s$ satisfies $\|s\xi\|\le X^{-1/2}$, hence $X^{\epsilon}<s\le X^{1/2}$ for a sufficiently small fixed $\epsilon>0$ and large $X$. This gives the required minor-arc denominator in their Theorem 2.4 with $B=X^\epsilon$ after decreasing $\epsilon$. Partial summation, Chebotarev, and Weyl's criterion give Haar equidistribution of $p\theta$ on the four-torus within every fixed class. The sign error in (3) also has relative density zero there. [Ji, Kazdan and McDonald, Theorem 2.4](https://arxiv.org/pdf/1907.12529#page=5)

On each class the two possible residues thus have frequencies $\lambda$ and $1-\lambda$. Only the single prime 31 was excluded by the zero class in the all-integer argument. This proves the lower bound in (5). The more frequent output on each residue class of the period is itself a Frobenius-class prediction in the cyclotomic field, proving attainment.

Proving that the actual bit series has positive distance in density even from the zero sequence would rule out a first drop. The computation of the distances above determines the two alternatives; deciding which one the unrestricted minima realize remains open.
