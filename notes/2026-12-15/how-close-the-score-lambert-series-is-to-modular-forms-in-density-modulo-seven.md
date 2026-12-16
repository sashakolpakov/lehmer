# How close the score Lambert series is to modular forms in density modulo seven

For the Graeffe score bits $c_d=(G_{64d^6}/1024)\bmod2$, let $a_n=\sum_{d\mid n}d c_d$ be the positive coefficients of their weight-two Lambert series. Here $G_m$ minimizes $2^{\deg P}\|P^{[m]}\|_1$ over minimal polynomials of nontorsion units, with roots raised to the $m$th power including multiplicities. At the degree-ten benchmark the Lambert series equals the level-31 Eisenstein series $(31E_2(31z)-E_2(z))/24$. After a first drop, let $M$ be the least index prime to 31 with $c_M=0$ and set $b=(17/6)^{1/6}$. The proved score comparison gives

~~~math
 c_d=\mathbf1_{31\nmid d}\quad(d<M),\qquad c_d=0\quad(d\ge bM).
~~~

The following estimates allow any transition bits between these two ranges. [Arithmetic input at the first drop](how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval)

For a holomorphic congruence modular form $f$ of positive integral weight with integer Fourier coefficients, let $d_7(L,f)$ be the natural density of indices where its coefficient and $a_n$ differ modulo seven. Use integer-indexed expansions at infinity. Allow also coefficients in a fixed number field that become algebraic integers after multiplication by an integer prime to seven, reducing at any prime above seven. This includes the benchmark.

At the benchmark the distance is zero for every such $f$. After a first drop it equals the **same strictly positive number** $D_7$ for every such $f$, even with varying weight and level. With $\kappa=1-(1+\log\log 2)/\log 2$ one has, for sufficiently large $M$,

~~~math
 D_7\asymp
 \frac{1}{(\log M)^\kappa(\log\log M)^{3/2}} .
~~~

The constants are absolute. Thus approximation in density to arbitrarily small error for the one actual series would imply that the benchmark always wins. A single fixed allowable error can be met by inputs with a sufficiently late transition. The bounds do not imply that a transition exists.

## The exact distance

Serre's divisibility theorem gives zero natural density for the nonzero coefficients modulo seven of every form in the stated class. Clearing the prime-to-seven denominator gives the same conclusion at any prime above seven. Hence the distance in question is precisely the density of the nonzero $a_n\bmod7$ when that density exists. At the benchmark apply the theorem also to the benchmark itself. [Serre's divisibility theorem as stated by Ono](https://uva.theopenscholar.com/files/ken-ono/files/011.pdf#page=6)

After a drop the coefficients are periodic in $n$. With $S=\{d:c_d=1\}$ and $Q=\operatorname{lcm}(S)$ the distance is exactly

~~~math
 D_7=\frac1Q\#\left\{1\le n\le Q:\sum_{\substack{d\mid n\\d\in S}}d
                   \not\equiv0\pmod7\right\}.
~~~

In particular $a_n=1$ whenever $n$ has no prime factor below $bM$, giving positive density for every finite $M$.

## A matching lower bound from one isolated divisor

Write $I(h;\sigma)$ for the number of divisors $d_0$ of $h$ whose interval $(e^{-\sigma}d_0,e^\sigma d_0]$ contains exactly one divisor of $h$. Take $\sigma=\log40$ and let $\mathcal H$ be the squarefree $h\le M^{1/100}$ with all prime factors greater than 40. Ford's isolated-divisor estimate gives

~~~math
 \sum_{h\in\mathcal H}\frac{I(h;\sigma)}{h}
 \gg \frac{(\log M)^{2-\kappa}}{(\log\log M)^{3/2}} .
~~~

Indeed take $y=M$, $\alpha=1/100$, $g=1$, and $\eta=\sigma$ in his (5.5). His parameter $u=\eta/\log y$ then has order $1/\log M$. [Ford, definition (4.1) and equation (5.5)](https://arxiv.org/pdf/math/0401223#page=29)

For each such $h,d_0$ take a prime $P$ in $[4M/(5d_0),9M/(10d_0)]$. The sum of $1/P$ on this interval is $\gg1/\log M$ uniformly, by the prime number theorem since $d_0\le M^{1/100}$. Consider the integers $n$ whose part supported on primes $\le bM$ is exactly $hP$, including multiplicities. This event has density

~~~math
 \frac{1}{hP}\prod_{r\le bM}\left(1-\frac1r\right)\asymp\frac1{hP\log M}
~~~

by the Chinese remainder theorem and Mertens' product theorem. These events are disjoint as $h,d_0,P$ vary. In fact $P$ is the unique prime factor of $hP$ exceeding $M^{1/100}$ for large $M$, and the prime intervals attached to distinct isolated $d_0$ for the same $h$ are disjoint. [Mertens' product theorem](https://people.math.carleton.ca/~williams/papers/pdf/057.pdf)

Such an $n$ is odd and has exactly one divisor in $[M/2,bM]$, namely $d=Pd_0$. Any divisor in this range has to contain $P$ since $h<M/2$, and its quotient by $P$ would lie between $d_0/40$ and $40d_0$, strictly at both ends. For every odd $n$,

~~~math
 3a_n-a_{2n}=2\sum_{e\mid n}e(c_e-c_{2e}).
~~~

All terms outside $[M/2,bM]$ vanish by the score comparison. For the one remaining divisor $d$, we have $4M/5\le d\le9M/10$, $2d>bM$ and $7\cdot31$ is coprime to $d$. Thus the difference is exactly $2d$ and is nonzero modulo seven. At least one of $a_n,a_{2n}$ is nonzero modulo seven. The densities of these two events are at most $D_7$ and $2D_7$, respectively. Summing the disjoint densities and applying the displayed estimate for isolated divisors proves the claimed lower bound.

## How a late drop approaches the Eisenstein series

Write $L=\log M$, $R=\exp(L^{2/3})$, and call a prime $r$ good for $n$ if $r\equiv-1\pmod7$ and $r$ divides $n$ exactly once. The density computations below use independent prime valuations $V_r$ with $\Pr(V_r\ge k)=r^{-k}$. Every event needed for a fixed $M$ depends on finitely many divisibilities, so the Chinese remainder theorem identifies its probability with its natural density. Mertens' theorem in the class $-1\bmod7$ bounds the probability of no good prime up to $R$ by

~~~math
  \prod_{\substack{r\le R\\r\equiv-1\ (7)}}(1-1/r+1/r^2)
          \ll (\log R)^{-1/6}
          =L^{-1/9}=o\!\left(L^{-\kappa}(\log L)^{-3/2}\right),
~~~

since $\kappa<1/9$. [Williams, Mertens' theorem for arithmetic progressions](https://people.math.carleton.ca/~williams/papers/pdf/057.pdf)

If the least good prime is $p\le R$, write $n=pm$, so $p\nmid m$. Pair $d\mid m$ with $pd$. For $d\le M/(2p)$ both bits equal $\mathbf1_{31\nmid d}$ since $pd<M$ and $p\ne31$. For $d>bM$ both bits are zero. Each such pair contributes zero modulo seven. Thus a nonzero $a_n\bmod7$ requires a divisor of $m$ in $(y,z]$, with $y=M/(2p)$ and $z=bM$. The probability of the condition that $p$ is the least good prime is

~~~math
           (1/p-1/p^2)\prod_{\substack{r<p\\r\equiv-1\ (7)}}(1-1/r+1/r^2)
                      \ll \frac{1}{p(\log(2p))^{1/6}}.                 \tag{1}
~~~

There is a uniform bound for the divisor event *conditioned* on this least-prime condition. Under the condition the valuation of $m$ at $p$ is zero. At each $r<p$ in the class $-1\bmod7$ its valuation is geometric conditioned to be different from one. All the remaining valuations are unrestricted, and all these local laws are independent. Take fresh independent geometric valuations $U_r$ with the unrestricted laws. For each restricted $r<p$ take an independent Bernoulli variable $B_r$ of parameter

~~~math
             t_r=\Pr(V_r\ge2\mid V_r\ne1)
                 =\frac{r^{-2}}{1-r^{-1}+r^{-2}}.
~~~

The conditioned valuation at $r$ has the law of $B_r(2+U_r)$ by the geometric tail formula. It is at most $U_r+2B_r$. At $p$ the zero valuation is at most $U_p$. Coupling the remaining valuations identically shows that every divisor of $m$ divides the profinite integer with valuation vector $U$ multiplied by $A=\prod_{r<p,\ r\equiv-1\ (7)}r^{2B_r}$. Here $A$ and $U$ are independent. Every divisor of this product splits as $dh$ with $d\mid A$ and $h$ a divisor of $U$, even when the two factors share primes.

Denote by $H(u,w)$ the natural density of integers with a divisor in $(u,w]$. A union bound and independence give the conditional upper bound $\mathbb E\sum_{d\mid A} H(y/d,z/d)$. For any fixed $0<\eta<1/2$,

~~~math
      \mathbb E\sum_{d\mid A} d^\eta
       =\prod_{\substack{r<p\\r\equiv-1\ (7)}}(1+t_r(r^\eta+r^{2\eta}))
       \ll_\eta 1 .
~~~

Thus $d>M^{1/4}$ contribute $O_\eta(M^{-\eta/4})$. For $d\le M^{1/4}$ one has $\log(y/d)\asymp L$ uniformly since $p\le R$. The ratio of endpoints is $2bp$, and $2(y/d)\le z/d\le(y/d)^2$ for sufficiently large $M$. Ford's Theorem 1(v) with $u=\log(2bp)/\log(y/d)$ gives

~~~math
 H(y/d,z/d)
    \ll u^\kappa (\log(2/u))^{-3/2}
    \ll L^{-\kappa}(\log L)^{-3/2}(\log(2p))^\kappa .
~~~

Indeed $u\ll L^{-1/3}$, and the theorem applies by taking its counting endpoint to infinity with $M,p,d$ fixed. The moment bound above also gives $\mathbb E\sum_{d\mid A}1\ll1$. [Ford, Theorem 1(v)](https://arxiv.org/pdf/math/0401223#page=5) · [Ford, Luca, Pomerance and Shallit on the least-prime strategy](https://www.ford126.web.illinois.edu/wwwpapers/smalldiv3.pdf#page=5)

Multiply by (1) and sum over possible least primes. The tail error $O_\eta(M^{-\eta/4})$ occurs with total weight at most one. The sum $\sum_p (\log(2p))^{\kappa-1/6}/p$ converges by partial summation and the prime number upper bound $\pi(t)\ll t/\log t$, since $\kappa<1/6$. Including the event with no good prime up to $R$ proves

~~~math
                      D_7\ll (\log M)^{-\kappa}(\log\log M)^{-3/2}.
~~~

## A modular coefficient density for ordinary binary subset sums

Let $p$ be prime, $x\in\mathbb F_p^\times$, and fix $0<\delta<1$. Let $Y_j$ be the number of distinct binary subset sums of $1,x,\ldots,x^{j-1}$. Define the Lambert series by its coefficients

~~~math
 A_n=\sum_{\substack{d\mid n\\31\nmid d}}d\,
             \mathbf1_{\,Y_{1+\lfloor\log_2 d\rfloor}<p^\delta},
 \qquad
 D(p,x,\delta)=\operatorname{dens}\{n:A_n\not\equiv0\bmod7\}.
~~~

Let $m$ be the first width reaching $p^\delta$ distinct sums. It exists because a nonzero translate cannot preserve a nonempty proper subset of $\mathbb F_p$. Monotonicity of the supports makes the divisor bits exactly $\mathbf1_{31\nmid d}$ below $M=2^{m-1}$ and zero from $M$ onward. The preceding two-sided theorem therefore gives, for large $m$ with absolute constants,

~~~math
       D(p,x,\delta)\asymp m^{-\kappa}(\log m)^{-3/2}.
~~~

Reading the widths on a logarithmic scale in $d$ is important here. It ensures that a multiplicative constant in the coefficient density costs only a multiplicative constant in the recovered width. Also $m\ge\delta\log_2p$ because $Y_m\le 2^m$. This gives the upper bound $D(p,x,\delta)\ll_\delta(\log p)^{-\kappa}(\log\log p)^{-3/2}$ at every sufficiently large prime and every nonzero $x$.

On any specified family of prime-multiplier pairs, uniform positive exponential growth at $N=\lceil\log_2p\rceil$ is equivalent to the **matching lower bound** at some fixed $\delta>0$:

~~~math
 D(p,x,\delta)\gg (\log p)^{-\kappa}(\log\log p)^{-3/2}.
~~~

Indeed $Y_N\ge p^\epsilon$ gives $m\le N$ for $\delta\le\epsilon$. In the other direction, combine the prescribed lower bound with the two-sided estimate. If $m>\log p$, then $\log m\ge\log\log p$, and cancellation gives $m\ll\log p$. Splitting the first $m$ positions into at most a fixed $C$ blocks of length at most $N$ now gives $p^\delta\le Y_m\le Y_N^C$. Thus the required lower bound implies $Y_N\ge p^{\delta/C}$. The density is also the mismatch density from the level-31 Eisenstein series modulo seven by Serre's theorem. A uniform lower bound of this order for the eligible cyclic multipliers is unproved.
