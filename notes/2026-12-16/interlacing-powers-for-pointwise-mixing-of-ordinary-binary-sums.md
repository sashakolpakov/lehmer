# Interlacing powers for pointwise mixing of ordinary binary sums

Put $Q=\ln p$, $n=\lceil\log_2p\rceil$ and $D(Q)=(\ln Q/\ln\ln Q)^3$. Outside a set of at most $X^{o(1)}$ primes in each dyad $X<p\le2X$, the following holds simultaneously for every $x\in\mathbb F_p^\times$ of order at least $n$. For independent fair bits, the original consecutive powers give

~~~math
 \max_{z\in\mathbb F_p}\left|p\,\Pr\left(\sum_{i<m}\epsilon_i x^i=z\right)-1\right|
       \le 1/Q,\qquad m=(4/9+o(1))Q D(Q).
~~~

Here the width is an upper bound. Every fixed coefficient greater than $4/9$ suffices eventually. The conclusion holds after prescribing the values of any $\lfloor\sqrt{D(Q)}/32\rfloor$ bits, even with independently biased remaining bits having success probabilities in $[\eta,1-\eta]$ for any fixed $0<\eta\le1/2$. Specifying bits includes deleting them by setting them to zero. The exceptional prime set is independent of the choices of positions, biases and multiplier. In particular every residue occurs. The earlier support estimate at this leading width was $p^{1-o(1)}$. [Previous reaching-width bound](near-uniform-binary-words-from-one-joint-prefix-and-the-density-one-reaching-width.md)

## Detecting a useful prefix

Write $\Lambda_j(y)$ for the kernel of evaluation at $y$ modulo $p$ on the first $j$ integer coefficients. Call a lattice weakly stable if each nonzero sublattice has Euclidean covolume at least one in its span. For $0<h\le1/4$ take $t=\lceil Q/h\rceil$. Either $e\Lambda_j(y)^*$ is weakly stable for some $j\le t$, or some monic irreducible unit polynomial $F$ satisfies

~~~math
             F(y)=0\bmod p,\qquad \deg F\le Q,\qquad \ln M(F)<Q/t\le h.
~~~

Indeed, if all these prefixes fail weak stability, the stable filtration at slope one and its last pair of equal positive codimensions give a polynomial $B$ vanishing at $y$, with degree at most their common codimension $v\le Q$ and $Q>(t-2v)\ln M(B)+v$. If $\ln M(B)\ge Q/t$ the right side is at least $Q+v(1-2Q/t)>Q$. Take an irreducible factor vanishing at $y$. Since $y\ne0$ and $e^{Q/t}<2$, the nonzero integer constant and leading coefficients both have absolute value one. This statement includes cyclotomic factors. [Stable filtrations and the last equal pair](../../research/lehmer-mahler-measure/the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-determinant-at-the-last-equal-pair)

At such a stable prefix, let $v_\xi$ be the centered representative of $(\xi/p)(1,y,\dots,y^{j-1})$ modulo $\mathbb Z^j$ for each frequency $\xi$. The Fourier modulus of one block is bounded by $f(\xi)=\exp(-c_\eta\|v_\xi\|^2)$, even for different biases within the block. This follows from $|1-a+ae^{2\pi i u}|^2=1-4a(1-a)\sin^2(\pi u)$ and $\sin^2(\pi u)\ge4\|u\|_{\mathbb R/\mathbb Z}^2$. The nonzero frequencies give distinct nonzero points of $\Lambda_j(y)^*$. The weakly stable Gaussian bound gives, for an absolute positive factor times $c_\eta$ denoted by $c'_\eta$,

~~~math
       \sum_{\xi\ne0} f(\xi)^s\ \le\ (1-e^{-c'_\eta s})^{-j}-1.
~~~

Take $s\ge C_\eta\ln(2tQ)$ to make this at most $1/Q$. For $s$ disjoint copies of the prefix whose weights are scalar multiples of the same vector of powers, Hölder bounds the Fourier sum of their convolution by the same expression. Multiplication by each nonzero scalar permutes the frequencies. Additional independent positions can only decrease the Fourier moduli, and prescribed bits give translations. Fourier inversion gives the relative pointwise bound. [Letwin, Reis and Rothvoss, Corollary 4.4, equation (4.6)](https://arxiv.org/pdf/2610.29238#page=19)

## Choosing the power before using the positions

On a dyad put $u=\ln X$. List all monic irreducible unit polynomials of degree at most $\ln(2X)$ and Mahler measure at most two, including the cyclotomics. The list has $\exp(o(u))$ entries by the bounded-measure census. For every ordered pair $P,F$ on the list and every integer $1\le k\le u$, discard the dyadic prime divisors of each **nonzero** integer $\operatorname{Res}(P,F(T^k))$. Its logarithmic absolute value is at most

~~~math
        (\deg P)\ln\|F\|_1+k(\deg F)\ln M(P)=O(u^2+ku).
~~~

The coefficient bound $\|F\|_1\le2^{\deg F}M(F)$ suffices. This discards at most $X^{o(1)}$ primes. At every remaining prime, if $P(x)=F(x^k)=0\bmod p$, the resultant is zero over $\mathbb Z$. [Bounded-measure census](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

First suppose $\varphi(\operatorname{ord}_p x)>Q$. No cyclotomic polynomial of degree at most $Q$ vanishes at $x$, since the totient of its reduction's order is at most its degree. Put $h_0=D(Q)^{-1/2}$ and $v_0=\lfloor\sqrt{D(Q)}/32\rfloor$. If there is no polynomial on the list of degree at most $Q$ marked at $x$ with log measure below $h_0$, use the stable prefix for $y=x$ at $t=\lceil Q/h_0\rceil$. Take $v_0+\lceil C_\eta\ln(2tQ)\rceil$ consecutive copies of that prefix. Each prescribed bit spoils at most one copy. The required width is at most $(1/32+o(1))QD(Q)$.

Otherwise fix such a polynomial $P$, a root $\alpha$ and $H=\ln M(P)\in(0,h_0)$. Among the primes in $[1/(8H),1/(6H)]$ choose $k$ such that $\mathbb Q(\alpha^k)=\mathbb Q(\alpha)$. To see why this is possible, any bad prime $\ell$ gives each conjugate another conjugate with ratio a nontrivial $\ell$th root of unity, by transitivity. After processing a set of distinct bad primes, all manufactured conjugates have ratios to the starting root in the group of roots of unity of order dividing the product of those primes. At each new prime the chosen companions are distinct from the old vertices and from one another, by coprimality. Thus at most $\log_2\deg P$ primes are bad. The prime number theorem gives $\gg H^{-1}/\ln(1/H)$ candidates, which exceeds $\log_2\deg P$ uniformly, since $1/H>\sqrt{D(Q)}$. Louboutin's height bound for degrees up to $Q$ gives $1/H\le(4/9+o(1))D(Q)$, also ensuring $k\le u$ on large dyads. The bounded-degree part of this height estimate follows by finiteness. [Louboutin's constant in Voutier's account](https://arxiv.org/pdf/1211.3110#page=2)

Every listed $F$ of degree at most $Q$ marked at $y=x^k$ now equals the minimal polynomial of $\alpha^k$. Indeed the zero resultant and irreducibility of $P$ imply $F(\alpha^k)=0$. The power has the full degree, so its log measure is exactly $kH$. Consequently the prefix criterion with $h=kH\in[1/8,1/6]$ supplies a stable prefix of length $j\le t=\lceil Q/(kH)\rceil$ at $y$.

Partition the positions $0,\dots,kt-1$ by their residues modulo $k$. Each class starts with a copy of this prefix multiplied by a power of $x$. At most $v_0$ classes meet prescribed positions. Since $k\ge1/(8H)>\sqrt{D(Q)}/8$, at least $k-v_0\gg\sqrt{D(Q)}\gg\ln(2tQ)$ complete copies remain. Fourier inversion gives the assertion by width

~~~math
             kt\le Q/H+k\le(4/9+o(1))QD(Q).
~~~

This argument gives the individual upper bound $Q/H+O(1/H)$ for every such selected source, without a hypothesis on $(\deg P)\ln Q/Q$. It works because the $k$ copies use interlaced positions of the original word.

If instead $r=\operatorname{ord}_p x\ge n$ and $\varphi(r)\le Q$, the periodic-order estimate gives the pointwise bound using $r(\ln r)^{2e^\gamma\ln 2+o(1)}$ positions. Add $v_0$ full periods so that any $v_0$ deletions leave enough bits in every residue class. Here $r=O(Q\ln\ln Q)$, $2e^\gamma\ln 2<3$, and this total cost is $o(QD(Q))$. This last case works at every prime. [Proof for periodic orders](pointwise-binary-mixing-at-small-totient-orders.md)

## Returning to the original binary width

For fair bits, write $b_n$ for the largest probability of an endpoint at width $n$, and $S_n(x)$ for the set of endpoints. With $l=\lceil m/n\rceil$, the peaks of $l$ independent scalar copies give $b_n^l\le b_{ln}\le(1+Q^{-1})/p$. Hence on the same primes, uniformly over the indicated orders,

~~~math
   \frac{\ln |S_n(x)|}{n}\ \ge\ \frac{-\ln b_n}{n}\
       \ge\frac{9/4-o(1)}{D(Q)} .
~~~

The factor $D(Q)$ grows with $p$. This proves full coverage at the longer width and leaves the positive uniform exponent at the original width open.
