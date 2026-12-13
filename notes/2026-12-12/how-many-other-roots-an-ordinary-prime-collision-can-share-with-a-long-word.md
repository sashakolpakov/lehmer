# How many other roots an ordinary prime collision can share with a long word

Fix a uniform independent pair of binary words $U,V$ of width $m$, a prescribed $m$-bit prime $p$, and $x\in\mathbb F_p^\times$. Write $W=U-V$, $C=\Pr(W(x)=0)$ and $s=-\log C$. By Cauchy–Schwarz $e^s\le |S_m(x)|$, where $S_m(x)$ consists of the ordinary subset sums of the first $m$ powers. After seeing the entire first word one may choose any nonzero integer polynomial $A$ of width at most $m$ with coefficients in $`\{-1,0,1\}`$. The choice may also use random data independent of the fresh pair. One example is an independent nonzero collision difference from the same mark. Once $V$ is drawn, let $R$ be the degree of the common divisor of $A$ and $W$ modulo $p$, omitting powers of $T$ and counting all other roots with multiplicity in an algebraic closure. For $W=0$ use the degree of the stripped $A$.

Suppose $`\mathop{\mathrm{ord}}_p(x)>m^{4/3}`$. Along any sequence where $s/m\to0$, for every fixed $\epsilon>0$,
```math
 \Pr\left( R\ge (2+\epsilon)\frac{s}{\log(m/s)}
                      \ \middle|\ W(x)=0\right)
 \le \exp[-(\epsilon/2-o(1))s].                                      \qquad (1)
```
The estimate applies to a comparison polynomial as long as the original word. It holds at each prime separately. It also applies if the independent comparison has already been conditioned to collide at $x$. Thus even in two full word differences known to vanish at a slow mark, the entire common divisor, including repeated roots and roots in extension fields, typically has degree $o(s)$. The estimate bounds its total degree and allows a genuine shared factor.

Here is a finite version giving a lower bound on the number of ordinary subset sums. Let $D_m$ be a uniform upper bound on the number of monic rational divisors of a nonzero stripped ternary polynomial of width at most $m$. Put
```math
 L=\left\lceil\frac{m\log m}{\log p}\right\rceil,\qquad
 J_t=\int_0^1|\cos(\pi z)|^t\,dz .
```
For every $1\le r\le m$,
```math
 |S_m(x)|\ \ge\ e^s\ \ge
 \ \frac{\Pr(R\ge L+r\mid W(x)=0)}
      {D_m\,J_{\lfloor m/r\rfloor}^{\,r}} .                         \qquad (2)
```
This version needs no order cutoff. In particular, if a fixed positive fraction of collisions share at least $\theta m$ comparison roots counted with multiplicity for a fixed $\theta>0$, the original subset sums grow exponentially in $m$. The logarithmic rate furnished by (2) is at least $\frac12\theta\log(1/\theta)-O(\theta)$ as $\theta\downarrow0$. This is an exclusion of a class of potentially slow marks. A general lower bound on the shared-root fraction is unavailable.

## How many degrees can appear on reduction

Strip initial monomials and normalize the leading signs. For two nonzero resulting polynomials of degrees $a,b$, the Sylvester map on coefficients of pairs of multipliers of degrees below $b,a$ has rank $a+b-d$, where $d$ is their rational gcd degree. In fact its kernel consists of the multiples of the pair of coprime cofactors, with one sign reversed and the common multiplier of degree less than $d$. The same identity holds in $\mathbb F_p$ since the leading coefficients are units. A maximal rational minor of size $a+b-d$ has nonzero integer determinant of modulus at most $m^{(a+b-d)/2}\le m^m$ by the Euclidean row norm bound. If the reduction loses $j$ ranks, the chosen minor loses at least $j$ ranks, so its determinant is divisible by $p^j$, by Smith normal form. Hence the total gcd degree can increase by at most $L$. The cases of a constant or zero second polynomial satisfy the same degree conclusion directly. [Sylvester map for signed differences](how-much-common-agreement-three-words-can-collect-over-all-small-primes.md#a-deterministic-bound-on-accidental-common-roots-at-all-primes)

## Probability of a prescribed integral divisor

Fix $U$, the independent auxiliary data and a monic rational divisor $F$ of its chosen host $A$ with degree at least $r$. The polynomial $F$ is integral by Gauss's lemma and has unit constant coefficient. If $F\mid U-V$, the remainder of $V$ modulo $F$ must equal that of $U$. The coefficient lattice $\mathbb Z[T]/F$ is free of rank $\deg F$. Each block of $r$ consecutive powers of $T$ is independent over $\mathbb Q$, since $r\le\deg F$ and multiplication by $T$ is invertible. On the dual torus the evaluations of a uniform character at these $r$ vectors are independent uniform circle phases. Indeed the map onto the $r$-torus is a surjective torus homomorphism by full row rank.

Split the powers into $t=\lfloor m/r\rfloor$ such blocks, ignoring the remainder. The modulus of the characteristic function of a fair bit with phase $z$ is $|\cos(\pi z)|$. Fourier inversion and Hölder with $t$ equal exponents, applied to the $t$ block products, bound every specified remainder atom by $J_t^r$. The discarded factors have modulus at most one. This argument allows any prescribed target depending on $U$. If $R\ge L+r$, the preceding rank bound gives a rational divisor of $A$ of degree at least $r$ dividing $U-V$. The union bound over at most $D_m$ possibilities holds before conditioning on the marked collision. Dividing by $C$ proves (2).

One can use $\log D_m=O(m^{2/3}\log(2m))$. After monomial and sign normalization the host has log measure at most $(\log m)/2$. Each noncyclotomic factor has log measure at least $c/(\log(2m))^3$ by Dobrowolski, so the total number of such factors with multiplicity is $O((\log(2m))^4)$. There are at most $O(m^{2/3})$ distinct cyclotomic factors since $\varphi(j)\ge\sqrt{j/2}$, and each multiplicity contributes at most $m+1$ possibilities. [Divisor count for a signed word](which-factor-two-ordinary-binary-collisions-recover.md#counting-the-factors-that-a-second-collision-can-keep) · [Dobrowolski's lower bound](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/34/4/102213/on-a-question-of-lehmer-and-the-number-of-irreducible-factors-of-a-polynomial)

## The scale of the bound

For completeness the elementary prefix dichotomy below is sufficient to absorb the divisor count along every eligible sequence. Take $\ell=\lfloor m^{3/4}\rfloor$. If the first $\ell$ bits have distinct endpoints then the full endpoint peak is at most $2^{-\ell}$. Otherwise a nonzero signed word of width at most $\ell$ has $x$ as a root. Choose an irreducible monic marked factor $P$ after stripping monomials and signs. Its degree is less than $\ell$ and its measure is at most $\sqrt\ell$. It is nontorsion for large $m$. Indeed a cyclotomic index $j$ satisfies $\varphi(j)\gg j^{4/5}$ by the prime product formula, and a scalar root of $\Phi_j$ has order dividing $j$.

Set $b=\lfloor m/(4\log(2m))\rfloor$. Every width-$`b`$ native nonzero signed value at a root $\alpha$ of $P$ has absolute norm at most $b^{\deg P}M(P)^{b-1}<2^{m-1}$. Thus the full binary partition at that width agrees at $x$ and $\alpha$. The binary peak estimate for a monic factor gives negative log peak at least $cb\min(\log M(P),1)$. Dobrowolski now bounds this below by a positive constant times $m/(\log(2m))^4$, which exceeds $\ell$ eventually. Convolution with later independent bits cannot increase a peak, and the collision probability is at most the peak. In either case $s\gg m^{3/4}$, in particular $\log D_m=o(s)$ and $L=o(s/\log(m/s))$. [Binary peak inequality](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

Finally $J_t\le \sqrt{2/(\pi t)}$ by integrating the Gaussian majorant for cosine on $[-\pi/2,\pi/2]$. Take $r$ to be the ceiling of the threshold in (1) minus $L$. Then $r=(2+\epsilon+o(1))s/\log(m/s)$ and $\log(m/r)=(1+o(1))\log(m/s)$. The log of the conditional upper bound from (2) is at most $s+o(s)-\frac12r\log(m/r)+O(r)$. This proves (1).
