# The first Fourier index of a target theta series at the benchmark width

Let $\tau$ be the Mahler measure of the degree-ten polynomial $T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$. In the dyadic Graeffe minimum starting at width $64$, a first strict loss for this polynomial is equivalent to a nontorsion algebraic unit of measure below $\tau$. The following test for that loss uses a holomorphic theta series with nonnegative integer coefficients. [Dyadic first-drop equivalence](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent)

Fix $0<a<\ln2$. At an odd prime $p$ take the smallest even $W\ge(\ln p)/a$ and write $A=(1,x,\ldots,x^{W-1})$ for $x\in\mathbb F_p^\times$. Assume $\varphi(\operatorname{ord}_p x)\ge W/2$. For $q=e^{2\pi iz}$ form
~~~math
 \Theta_{p,x}(z)=
 \sum_{\substack{v\in\mathbb Z^W\\ A\cdot v=1/2\bmod p}}
       q^{\|2v-\mathbf1\|_2^2},
 \qquad V(p,x)=\operatorname{ord}_{q=0}\Theta_{p,x}.
~~~
This is a modular form of weight $W/2$ on $\Gamma(16p^2)$. Its coefficient at $q^W$ counts the ordinary binary words hitting $1/2$. Subsequent coefficients allow larger integral digits and charge their exact squared lengths. The series is nonzero because its first position represents every residue with an integral digit.

**At $a=\ln\tau$, the benchmark persists if and only if $V(p,x)\le14W$ for every eligible multiplier at every sufficiently large prime.** The same equivalence holds on a density-one set of primes. The lower bound needed for a positive answer is simply
~~~math
                    \sum_{m=W}^{14W}[q^m]\Theta_{p,x}\ \ge\ 1.           \tag{1}
~~~
If a smaller unit exists, then $V(p,x)\ge p^\delta$ at some eligible multiplier on a positive proportion of primes in each sufficiently large dyadic interval, for some $\delta>0$. Thus (1) has a strict margin on the failure side. At any fixed $0<a<\ln2$, the analogous statement with $14$ replaced by $(8e/\pi)e^{4a}$ tests $M\ge e^a$ for all nontorsion units.

## The first Fourier index at an individual multiplier

Consider the monic irreducible nontorsion unit polynomials $P$ with $d=\deg P<W/2$, $P(x)=0\bmod p$ and $H(P)=\ln M(P)<a$. Put
~~~math
 \kappa_{p,x}=\max\left(\{0\}\ \cup\
       \left\{\frac{1-H(P)/a}{d}:P\text{ as above}\right\}\right).
~~~
The list is finite by the degree and coefficient bounds. At every eligible input with $W\ge4$ there are two-sided bounds
~~~math
 \frac{e^{-2a}}{9W}\,p^{2\kappa_{p,x}}\ \le\ V(p,x)\
       \le \frac{8e}{\pi}e^{4a} W p^{2\kappa_{p,x}} .                 \tag{2}
~~~
In particular, among eligible multipliers all but $\exp(O_a(\ln p/\ln\ln p))$ multipliers per prime already satisfy the linear upper bound. Indeed there are at most $\exp(O_a(W/\ln W))$ candidate polynomials across the prime, each supplying fewer than $W$ roots. [Bounded-measure polynomial count](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md)

To prove the lower bound take any admissible $v$, let $F(T)=\sum_{i=0}^{W-1}v_iT^i$, and write $R=\|2v-\mathbf1\|_2^2\ge W$. For any marked $P$ with root $\alpha$, the nonzero algebraic integer $2F(\alpha)-1$ has absolute norm divisible by $p$. Nonvanishing follows from integrality of $F(\alpha)$. At all conjugates the coefficient bound gives
~~~math
 p\le (1+2\|v\|_1)^d e^{(W-1)H(P)}
      \le (3\sqrt{WR})^d e^{(W-1)H(P)} .
~~~
Here $2\|v\|_1\le W+\sqrt{WR}$ by Cauchy–Schwarz. Since $W-1<(\ln p)/a+1$, this gives the first inequality of (2). For an empty list $R\ge W$ suffices.

For the upper bound let $\Lambda_t=\{u\in\mathbb Z^t:\sum_{i<t}u_ix^i=0\bmod p\}$. Set $b=2a+\kappa_{p,x}\ln p+\epsilon$ for any $\epsilon>0$. The stable filtration of the prefix lattices gives the following alternative. Either $e^b\Lambda_t^*$ is weakly stable at some $1\le t\le W$, meaning every nonzero sublattice has covolume at least one in its span, or there are $1\le k<W/2$ and a marked irreducible noncyclotomic polynomial $P$ of degree $d\le k$ satisfying
~~~math
             \ln p>(W-2k)H(P)+bk .                                    \tag{3}
~~~
This is the determinant bound at the last pair of consecutive prefixes with equal high codimension. It applies because $b>2(\ln p)/W$ and the totient assumption rules out a cyclotomic marked factor. [Stable-prefix alternative and determinant proof](../../research/lehmer-mahler-measure/the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#a-finite-inverse-for-the-diameter)

In (3) one must have $H(P)<(\ln p)/W\le a$. The marked factor has nonzero constant term and measure below two, so both extreme coefficients have modulus one. Normalize it to be monic. It now belongs to the defining list, and (3) forces
~~~math
   b<2H(P)+\frac{\ln p-WH(P)}{k}
    \le 2a+(\ln p)\frac{1-H(P)/a}{d}.
~~~
This contradicts the choice of $b$. At the stable prefix, the Euclidean covering radius of $\Lambda_t$ is at most $e^b\sqrt{2e/\pi}\sqrt t$, by the Gaussian covering theorem applied to $e^{-b}\Lambda_t$. Every integral coset has a representative within this distance of $\mathbf1/2$, including the coset evaluating to $1/2$. Use that representative on the prefix and zero digits on the remaining sites. Its squared odd length is at most $(8e/\pi)e^{2b}t+(W-t)$. Taking $\epsilon\downarrow0$ proves (2). Since $\tau<1.18$ and $(8e/\pi)(1.18)^4<14$, it also proves (1) whenever the benchmark is optimal. [Letwin, Reis and Rothvoss, Theorem 1.2](https://arxiv.org/pdf/2610.29238#page=4)

## The exponent over primes

Let $\kappa(a)$ be the supremum of $(1-H(P)/a)_+/\deg P$ over all nontorsion unit minimal polynomials. It is a maximum if positive. Indeed every competitor above a positive cutoff has bounded degree and bounded measure. Writing $V_p$ for the maximum over eligible $x$, one has
~~~math
                  \limsup_{p\to\infty}\frac{\ln V_p}{\ln p}
                        =2\kappa(a).                                   \tag{4}
~~~
The upper bound follows from (2). For the lower bound take a fixed polynomial with $H(P)<a$. A positive proportion of primes in every sufficiently large dyad split completely in its splitting field. Exclude primes dividing the nonzero norms of $\alpha^j-1$ for $1\le j\le(\log_2(2p))^2$ by using the upper endpoint of each dyad in that cutoff. On $(X,2X]$ this removes $O_P((\ln X)^4)$ primes by the norm bound. The remaining reductions have order greater than $(\log_2p)^2$, which implies the totient assumption for large $p$, for instance by $\varphi(r)\gg r^{3/4}$. The fixed polynomial is now on their list, proving the claimed positive-proportion lower bound and (4). When $\kappa(a)=0$, use $V_p\ge W$ and a primitive root to get the lower limit inequality. These arguments also show that the limsup survives restriction to any density-one set of primes. [Split-prime order argument](../../research/lehmer-mahler-measure/the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-two-sides-of-the-threshold)

## A finite list at every positive power tolerance

Put $C_a=(8e/\pi)e^{4a}$. For each fixed $\eta>0$ form the finite list
~~~math
 \mathcal P_\eta=\{P:\ P\text{ is a nontorsion unit minimal polynomial},
              \quad H(P)<a(1-\eta\deg(P)/2)\}.
~~~
Every member has degree strictly less than $2/\eta$. At all sufficiently large primes and all eligible multipliers,
~~~math
 V(p,x)> C_a W p^\eta
     \quad\Longleftrightarrow\quad
              P(x)=0\bmod p\text{ for some } P\in\mathcal P_\eta .       \tag{6}
~~~
In one direction the upper bound of (2) forces $2\kappa_{p,x}>\eta$. In the other direction, all degrees on the finite list eventually lie below $W/2$. If the list is nonempty, the smallest positive excess $2(1-H(P)/a)/\deg P-\eta$ on it is bounded away from zero. The lower bound in (2) then absorbs the factor $C_a W^2$ uniformly. The strict inequality and the factor $C_a W$ in (6) handle equality of an exponent with $\eta$.

This bounds the number of exceptional multipliers by the fixed integer $\sum_{P\in\mathcal P_\eta}\deg P$ at every sufficiently large prime. Their primes also have an exact relative density. In the splitting field of the product of the list, it is the fraction of Galois elements fixing at least one root. Indeed outside the ramified primes the linear-factor criterion is the Frobenius fixed-point criterion, with the finitely many primes dividing the product discriminant omitted. Excluding small-order roots of this fixed list costs density zero by the norm argument above. The empty list gives density zero. At $\eta=0$ the uniform finite degree cutoff disappears. Proving (1) would handle precisely that endpoint.

## Modularity and a value at the square torus

To check the level, use the lattice $2p\mathbb Z^W$ with bilinear form $2u\cdot v$ and Gram matrix $8p^2 I_W$. Its level is $16p^2$. Each admissible odd vector belongs to an integral residue class modulo $2p$, which is a coset in the dual lattice. Thus $\Theta_{p,x}$ is a sum of components of the even-rank lattice theta series. The principal congruence group at this level acts trivially in its Weil representation. This also applies to $Z(z)^W$, where $Z(z)=\sum_{u\ {\rm odd}}q^{u^2}$, with the sum over all odd integers. [Theta transformation, Borcherds, Theorem 4.1](https://math.berkeley.edu/~reb/papers/aut/aut.pdf) · [Congruence kernel, Scheithauer, Proposition 4.3](https://www2.mathematik.tu-darmstadt.de/~scheithauer/papers/weil.pdf#page=14)

Write $D_{p,x}(z)=\Theta_{p,x}(z)/Z(z)^W$. This weight-zero modular function is positive and at most one on the positive imaginary axis. At the square torus $z=i$, its value is the probability of the target with independent digits $v$ weighted by $\exp(-2\pi(2v-1)^2)$. The term at $V=V(p,x)$ gives a lower bound, and removing half the Gaussian exponent from every term gives an upper bound,
~~~math
 \frac{e^{-2\pi V}}{Z(i)^W}\le D_{p,x}(i)
      \le e^{-\pi V}\left(\frac{Z(i/2)}{Z(i)}\right)^W .
~~~
Thus the worst exponent in (4) can also be read as the limsup of $\ln(1+\ln(1/\min_x D_{p,x}(i)))/\ln p$. At the benchmark width, a uniform inverse-polynomial lower bound on this one normalized value for a density-one set of primes is equivalent to absence of a first drop.

## A fixed relative tolerance after theta inversion

With $b_0=1+2a$, put $T=\lceil64e^{1+2b_0}\ln(2W)\rceil$. If the list defining $\kappa_{p,x}$ is empty, the same proof gives a stable prefix at $b_0$. For every target residue, the Gaussian endpoint law at $z=i/T$ satisfies
~~~math
          p\,\Pr(\text{target})=1+O(W^{-3}) .                            \tag{5}
~~~
Indeed on the prefix the digits have Gaussian weight $\exp(-\pi\|v-\mathbf1/2\|^2/s^2)$ with $s^2=T/8$. Poisson summation for each shifted coset gives main term $s^t/p$. The relative error is bounded by the mass of the nonzero dual vectors with weights $\exp(-\pi s^2\|\xi\|^2)$. By weak stability of $e^{b_0}\Lambda_t^*$, this mass is at most
~~~math
   \left(1-\exp\!\left[-s^2e^{-2b_0}/(2e)\right]\right)^{-t}-1
                   = O(W^{-3}).
~~~
Normalizing by the total mass introduces the same relative error, since $\mathbb Z^t\subseteq\Lambda_t^*$. Appending the other independent sites preserves the pointwise estimate. [Gaussian mass comparison, Letwin, Reis and Rothvoss, Corollary 4.4](https://arxiv.org/pdf/2610.29238#page=19)

Conversely, on the split-prime witnesses to a fixed $H(P)<a$, (2) gives $V\ge p^{2(1-H(P)/a)/d-o(1)}$. The preceding half-exponent comparison at $z=i/T$ yields $D_{p,x}(i/T)\le e^{-p^\delta}$ for every fixed $\delta<2(1-H(P)/a)/d$ with $\delta>0$, at all sufficiently large witness primes. Here $T=O_a(\ln W)$ and $Z(i/(2T))/Z(i/T)=O(1)$ by the one-dimensional Gaussian integral comparison. Consequently the single inequality $pD_{p,x}(i/T)\ge1/2$ on a density-one set, simultaneously for all eligible $x$, also characterizes $H(P)\ge a$ for all nontorsion units. Proving (1) or this fixed-tolerance inequality uniformly at the benchmark remains open.
