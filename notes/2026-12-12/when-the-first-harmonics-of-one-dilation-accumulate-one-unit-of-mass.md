# When the first harmonics of one dilation accumulate one unit of mass

For a probability law on the prime cycle let $Z,Z'$ be independent samples, $\rho=\Pr(Z=Z')$, and $F(a)=|\mathbb E e^{2\pi i aZ/p}|^2$. Thus $F$ is both nonnegative and the characteristic function of $Z-Z'$. For the ordinary binary sums at $x$ on $m$ sites,
```math
            F(a)=\prod_{j=0}^{m-1}\cos^2(\pi a x^j/p).
```
Take a nonzero dilation $h$ and a scale $s>0$, and set $r=s/(1+s)$. Sum the intensities at its successive integer harmonics with Abel weights:
```math
      A_h(s)=\sum_{k=1}^{\infty} r^k F(kh)
             =\frac{\sum_{k=1}^p r^k F(kh)}{1-r^p}.                     \tag{1}
```
The second expression is exact at finite $p$. For any $L>0$ there is a unique $s_L(h)>0$ with $A_h(s_L(h))=L$. Indeed the terms are nonnegative, the term at every multiple of $p$ has intensity one, and $A_h$ grows continuously and strictly from zero to infinity. Then
```math
          L\ \le\ \rho\max_{h\ne0}s_L(h)
             \ \le\ L+\frac{1-\rho}{2}.                                 \tag{2}
```
In particular the best scale for accumulating one unit estimates the reciprocal collision probability to a factor of at most $3/2$. Any particular $h$ with $A_h(s)\le1$ certifies $`|\mathrm{supp}\,Z|\ge(1+2s)/3`$. The binary specialization only involves $p,x,m$ and the single residue $h$.

## The positive kernel and its average over dilations

For real $u$ the Poisson kernel here is
```math
   1+2\sum_{k\ge1}r^k\cos(2\pi ku)
    =\frac{1+2s}{1+4s(1+s)\sin^2(\pi u)}.
```
Average at $u=h(Z-Z')/p$. The diagonal contributes $(1+2s)\rho$, and the complementary kernel stays nonnegative. Consequently $A_h(s)\ge s\rho-(1-\rho)/2$ for every $h$. For $h$ uniform on the nonzero residues, all $k$ coprime to $p$ have the same mean intensity $f=(p\rho-1)/(p-1)$ by character orthogonality. The multiples of $p$ have intensity one. Therefore
```math
        \mathbb E_h A_h(s)=fs+(1-f)\frac{r^p}{1-r^p}\le s\rho.            \tag{3}
```
The inequality uses $p\sum_{j\ge1}r^{jp}\le\sum_{k\ge1}r^k=s$, by grouping terms in consecutive blocks of $p$. At $s=L/\rho$ some dilation has $A_h(s)\le L$. The pointwise lower bound at $s=s_L(h)$ proves the other side of (2).

There is a single-sample version. For $0<t<L$,
```math
 \Pr_h\{\rho s_L(h)\le L-t\}
     \le \frac{1-\rho}{2t+1-\rho}.                                      \tag{4}
```
Apply Markov's inequality at $s=(L-t)/\rho$ to the nonnegative quantity $A_h(s)-s\rho+(1-\rho)/2$. Its mean is at most $(1-\rho)/2$. For fixed confidence the additive error in estimating $L$ by $\rho s_L(h)$ stays bounded as $L$ grows, uniformly in the prime and input law. At $L=1$, direct Markov on $A_h(s)$ gives $\Pr(s_1(h)\le s)\le s\rho$.

## The sharp leading constant from an equally spaced configuration

At fixed $L$ and small $\rho$ the upper constant in (2) can be sharpened. Set $n=\lceil1/\rho\rceil$. At every dilation,

```math
      A_h(s)\ge\frac{r^n}{1-r^n},\qquad
      s_L(h)\le\frac1{(1+1/L)^{1/n}-1}.                                \tag{6}
```

In particular $\rho s_1(h)\le 1/\log2+O(\rho)$ uniformly. This leading constant is attained as $p\to\infty$ for the uniform distribution on the prime cycle.

Here is a polynomial proof for any atomic probability law on the circle, with $\rho$ its collision probability. Put $v=\cos\theta$, $b=(r+r^{-1})/2>1$ and $c=(1-r^2)/(2r)$, so the Poisson kernel is $P(v)=c/(b-v)$. Write $T_j,U_j$ for the Chebyshev polynomials of the first and second kinds. At an integer $n\ge2$ use

```math
 Q_n(v)=\frac{1-T_n(v)}{1-v}
       =n+2\sum_{j=1}^{n-1}(n-j)T_j(v),\qquad
 g(v)=\frac{c}{Q_n(b)}\frac{Q_n(b)-Q_n(v)}{b-v}.
```

$Q_n(\cos\theta)=|\sum_{a=0}^{n-1}e^{ia\theta}|^2$, so $g\le P$ on the circle and equality holds at the nonidentity $`n`$th roots of unity. Every Fourier coefficient of $g(\cos\theta)$ is nonnegative. Indeed the polynomial difference quotient for $T_j$ equals

```math
 \frac{T_j(b)-T_j(\cos\theta)}{b-\cos\theta}
   = U_{j-1}(b)+2\sum_{a=1}^{j-1}U_{j-1-a}(b)\cos(a\theta).
```

Multiplying by $b-\cos\theta$ verifies this identity by the Chebyshev recurrence, and $U_a(b)>0$. Thus the expectation of $g$ on the difference of independent samples is at least its constant Fourier coefficient. On equal samples one can add $P(1)-g(1)=P(1)n^2/Q_n(b)$. Evaluate the resulting bound on the equally weighted $`n`$th roots of unity to determine its constant term. On that configuration the nonconstant coefficients of $g$ integrate to zero since $\deg g<n$, and the diagonal correction is exact. This proves for every integer $n\ge2$

```math
     A_h(s)\ge \frac{r^n}{1-r^n}
             +\frac12\left(\rho-\frac1n\right)(1+2s)\frac{n^2}{Q_n(b)}.
```

Take $n=\lceil1/\rho\rceil$ and discard the nonnegative correction. The point mass case $n=1$ gives equality in (6) directly.

Even ordinary binary words attain the leading constant in (6). Take $x=2$ and primes $p$ just below $2^m$ with $2^m/p\to1$. These exist by the prime number theorem, first in every fixed relative interval and then by a diagonal choice. Each integer from zero through $2^m-1$ occurs once before reduction, whence $p\rho=1+o(1)$. The total intensity over all nonzero residues is $p\rho-1=o(1)$. At $s=tp$ for fixed $t>0$, the contribution of all nonzero residue classes in (1) is therefore $o(1)$ uniformly in $h$, and the multiples of $p$ contribute $(e^{1/t}-1)^{-1}+o(1)$. This gives $s_1(h)/p\to1/\log2$ uniformly. One may also take $2$ of order greater than $p^{1/3}$ along these primes. In every fixed relative interval below $X=2^m$ only $O(X^{2/3}/\log X)$ primes can divide $\prod_{j\le X^{1/3}}(2^j-1)$, by taking logarithms.

## A finite harmonic test and an orbit restriction

One can stop the ordinary partial sum at its first crossing $`T(h)=\min\{M\ge1:\sum_{k=1}^M F(kh)\ge1\}`$. It lies in $[1,p]$. For every $h$ one has $T(h)\le3/\rho$, and for $1\le M<p$ the proportion of dilations with $T(h)\le M$ is at most $M\rho$. For the upper bound take $D=T(h)$ and average the nonnegative kernel $|D^{-1}\sum_{j=0}^{D-1}e^{2\pi i jh(Z-Z')/p}|^2$. The diagonal gives
```math
 \rho\le\frac1D\left[1+2\sum_{k=1}^{D-1}(1-k/D)F(kh)\right]\le 3/D .
```
For the probability bound use the common mean $f\le\rho$ of the first $M$ harmonics. In particular a median stopping time lies between $1/(2\rho)$ and $3/\rho$, up to integer rounding.

The initial dilation can be restricted to a sequence with small nontrivial additive Fourier coefficients. Specifically take any law on nonzero $h$ for which $|\mathbb E_h e^{2\pi i v h/p}|\le\delta$ at all $v\ne0$. For $p\nmid k$, expanding $F(kh)$ over the difference law gives $\mathbb E_h F(kh)\le\rho+(1-\rho)\delta$. For the partial sums the upper bound on the proportion of early crossings becomes $M(\rho+\delta)$. In (3) the upper bound becomes $s(\rho+\delta+1/p)$. Thus some allowed $h$ has $s_L(h)\ge L/(\rho+\delta+1/p)$. Under a fixed $\epsilon>0$, one may for example take $h=h_0 x^t$ with $t$ in any consecutive interval of length greater than $p^\epsilon$ if the order of $x$ also exceeds $p^\epsilon$. Bourgain's incomplete sum theorem gives $\delta\le p^{-c(\epsilon)}$ for large primes. Along sources with $-\log\rho=o(\log p)$ the restricted maximum therefore has the same lower bound in (2) up to a factor tending to one. Here moving the dilation means shifting the original word along its own orbit. [Bourgain, Theorem 3.2](https://www.numdam.org/item/10.1016/j.crma.2004.06.013.pdf#page=5)

## What one fixed dilation proves at every prime

Fix $2\le m<p$ and prescribe $h\ne0$ before choosing the multiplier. For every $s>0$ the average over $x\in\mathbb F_p$, including zero, satisfies
```math
   \mathbb E_x A_h(s)\le
          s\left(2^{1-m}+\frac{m-2}{\sqrt p}+\frac1p\right).             \tag{5}
```
For $p\nmid k$, expand $F(kh)$ as the expectation of $e^{2\pi i kh R(x)/p}$ for a random signed difference of two binary words. The polynomial is constant with probability $2^{1-m}$. Every nonconstant realization has degree between one and $m-1<p$. The complete additive Weil bound gives absolute mean over $x$ at most $(m-2)/\sqrt p$ for each one. The multiples of $p$ cost at most $s/p$ as above. [Weil's additive polynomial estimate, Theorem 4](https://tsapps.nist.gov/publication/get_pdf.cfm?pub_id=928827#page=5)

In particular take $m=\lfloor\log_2p\rfloor+1$, $0<\eta<1/2$, and $s=p^{1/2-\eta}$. For any prescribed $h$, at most $O(m p^{1-\eta})$ multipliers fail $A_h(s)\le1$. Every passing multiplier has at least $(1+2s)/3$ distinct ordinary sums. In this estimate the exceptions are multipliers at one prime. Lehmer's finite-field formulation requires control of the primes admitting even one exceptional high-order multiplier.

## One dilation for all the slow multipliers at the same prime

At width $m=\lfloor\log_2p\rfloor+1$ write $E_x=-\log\rho_x$ for the ordinary collision cost at $x\ne0$, and give $s_1$ a superscript $x$ to indicate the input law. There are absolute $c_0>0$ and $C$ such that a proportion tending to one of the nonzero $h$ satisfy, **simultaneously at every mark with $E_x\le c_0m$**,

```math
        E_x-\frac{C E_x}{\log(2+E_x)}
         \ \le\ \log s_1^x(h)\ \le\ E_x+\log(3/2).                    \tag{7}
```

In particular one can choose the same starting frequency before specifying which of the slow multipliers is to be tested. All primes and all multiplicative orders are allowed. The lower bound in (7) concerns the observed collision cost at each mark, which may vary across the prime.

First, $E_x\ge\frac12\log m-O(1)$ uniformly. In the Fourier formula for $\rho_x$, apply Hölder to the $m$ factors. Each $x^j$ permutes residues under multiplication, so the resulting bound is the mean of $\cos^{2m}(\pi a/p)$ over $a\bmod p$. As $m<p$, only its zero Fourier term survives the mean. That term is $4^{-m}\binom{2m}m=O(m^{-1/2})$.

For $u\le c_0m$, all the marks with $E_x\le\min(2u,c_0m)$ are roots of a list of monic irreducible integer polynomials of degree $O(u)$ and bounded Mahler measure. Indeed the negative logarithm of the largest atom does not exceed $E_x$, so the observed-atom lift applies for sufficiently small $c_0$; its degree estimate is even $O(u/\log(2+m/u))$. The count of such polynomials through degree $D$ is at most $\exp(O(D/\log(2+D)))$. Each has at most $D$ scalar roots at this prime since it is monic. Absorbing that factor shows there are at most $\exp(C_1 u/\log(2+u))$ marks in the band. [Observed-atom lift and degree bound](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom) · [Bounded-measure polynomial count](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md)

For each mark in the band $u\le E_x\le 2u$ take $s=\exp(E_x-C E_x/\log(2+E_x))$ in (3). By Markov the probability that $s_1^x(h)<s$ is at most $s\rho_x$. Taking $C$ sufficiently large absorbs the count of the whole band, leaving at most $\exp(-c u/\log(2+u))$. Sum over dyadic bands from $u\gg\log m$ to $c_0m$. The sum tends to zero, proving (7). If $h$ is sampled in a prescribed multiplicative segment with the same generator and starting point for the entire catalogue, the per-mark failure bound has the additional term $s(\delta+1/p)$. After decreasing $c_0$ in terms of the segment exponent this term is exponentially small in $m$, even after summing it over all the marks in the catalogue.

One can cover the remaining, faster marks with an absolute number of additional starting frequencies. Choose $r$ independent uniform dilations. For $E_x>c_0m$ each fails $A_h^x(e^{c_0m/2})\le1$ with probability at most $e^{-c_0m/2}$. Taking $r>2\log 2/c_0$ makes the probability that any of the at most $p$ marks fails at all $r$ choices tend to zero. Together with (7) this gives a bounded list chosen once for the entire prime. Establishing an absolute positive lower bound on the smallest eligible $E_x/m$ remains necessary for this argument to give uniform exponential growth.

For all sufficiently large primes that bounded list reaches, at every multiplier of order at least $(\log_2p)(\log_2\log_2\log_2p)$, a scale of at least

```math
                    \exp\left(c m\left(\frac{\log\log m}{\log m}\right)^3\right).
                                                                         \tag{8}
```

Indeed for a slow mark the lift also bounds the logarithmic Mahler measure of its marked polynomial by $O(E_x/m)$. If the polynomial were cyclotomic of conductor $v$, the reduced order would divide $v$. The totient estimate $\varphi(v)\gg v/\log\log v$ at large $v$ would force its degree to be at least an absolute positive multiple of $m$ at this order threshold. This contradicts the degree bound after decreasing $c_0$. For a nontorsion lift of degree $O(m)$, Dobrowolski gives $E_x\gg m(\log\log m/\log m)^3$, with bounded degrees absorbed in the constant. Apply (7) to these marks and use the additional frequencies for the others. [Rosser and Schoenfeld, Theorem 15](https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf#page=9) · [Dobrowolski's lower bound](https://doi.org/10.4064/aa-34-4-391-401)

There is also a direct bound for one shared dilation without a catalogue. Average (3) over all $x$ and use $\sum_{x\bmod p}\rho_x\le p2^{-m}+m-1$ by counting the roots of each nonzero signed difference polynomial. Thus at any prescribed $s$ there is a common $h$ for which at most $s(p2^{-m}+m-1)$ marks have $A_h^x(s)>1$. This counts exceptional marks at this prime.

## The outstanding quantifier

At logarithmic width, exponential support and exponentially small fair collision probability are equivalent up to absolute changes in the exponent. Indeed if the largest dissociated set of sites has size $d$, conditioning off it gives $\rho\le2^{-d}$. A lexicographically first representative for each endpoint restricts to the first representative of its partial sum on every subset of sites. Hence it only shatters dissociated sets and $|S|\le\sum_{j\le d}\binom mj$. This proves the implication from a positive support exponent to a positive collision exponent. In the other direction $|S|\ge1/\rho$. [Support and dissociation on binary lists](../../solved-conjectures/research/lehmer-mahler-measure/binary-subset-sums-on-arbitrary-masks-of-geometric-powers.md#support-size-and-dissociation)

Use the order threshold $(\log_2 p)(\log_2\log_2\log_2 p)$ and the width $m=\lfloor\log_2 p\rfloor+1$. By (2) the finite-field target can equivalently be stated as follows. For every $\epsilon>0$ there is a $c>0$ such that, outside $O_\epsilon(X^\epsilon)$ primes $p\le X$, each eligible $x$ admits a nonzero $h$ with $A_h(p^c)\le1$. Inequality (5) proves this size of scale for almost all multipliers at each prime. A bound with the stated exceptional-prime quantifier remains open. [Finite-field formulation, Theorem 4(c)](https://arxiv.org/pdf/1810.13363#page=3)


One can further require the starting dilation to be a power of the multiplier and select a bounded list of starting **times** for the entire prime. More precisely, fix $0<\epsilon<1$ and put $\tau=\epsilon/8$. An equivalent target is the existence of $c>0$ and an integer $b$, depending only on $\epsilon$, with this property outside $O_\epsilon(X^\epsilon)$ primes $p\le X$. In any prescribed interval of $\lceil 2p^\tau\rceil$ consecutive times there are $t_1,\ldots,t_b$ such that
```math
     \forall x\text{ of order }>p^\tau,\qquad
                  \min_{j\le b} A^x_{x^{t_j}}(p^c)\le1 .                 \tag{9}
```
Each starting time shifts the same geometric word along its own orbit. The common time list may depend on the prime and interval.

To verify necessity, Lehmer's finite-field implication and the dissociation estimate above give $\rho_x\le p^{-a}$ simultaneously for this range of orders outside the allowed primes, for some $a=a(\epsilon)>0$. A uniform time in the prescribed interval gives an additive bias $\le p^{-a'}$ for $x^t$ by Bourgain, uniformly in the starting position, with $a'=a'(\tau)>0$. By the orbit estimate the failure probability of a time for each mark is at most $p^c(p^{-a}+p^{-a'}+1/p)\le p^{-c}$ for sufficiently small $c>0$ and large primes. Taking $b>1/c$ independent times and summing failure probabilities over the marks proves existence. There is no need to take a union over intervals because existence is proved inside each prescribed interval.

Unconditionally the same common-time assertion holds at the scale in (8), with the constant and list length allowed to depend on $\tau$. For the slow marks apply the dyadic union argument of (7) to one random time. Each mark now uses its own dilation $x^t$, but Bourgain bounds its probability of failure with respect to the same uniform time variable. The sum over the catalogue is unchanged. For the fast marks use a bounded number of additional independent times, decreasing $c_0$ so the bias error is smaller than $e^{-c_0m}$. This proves the stated subexponential scale at every sufficiently large prime.

Conversely (9) certifies support at least $(1+2p^c)/3$ at these orders. For orders from the published threshold up through $p^\tau$, the high-order cyclotomic prefix estimate and its exceptional-pair count already give support larger than $p^{\epsilon/8}$ outside $O_\epsilon(X^\epsilon)$ primes. Use its width constant $1/\log 2$, any slowly growing $g(m)$ below the ratio of the published order cutoff to $m$, and support exponent $\epsilon/8$. The exceptional pair exponent is $\epsilon/8+2\tau<\epsilon$. Summing dyads and decreasing the final support exponent absorbs constants. Thus exhibiting (9) with a positive fixed $c$ suffices. [Exceptional pairs below a polynomial order cutoff](../../solved-conjectures/research/lehmer-mahler-measure/near-full-binary-entropy-for-prefixes-of-high-order-roots-of-unity.md)

[Finite comparisons of the Fourier sum, pair kernel and polynomial bounds](verify_first_harmonic_mass.py)
