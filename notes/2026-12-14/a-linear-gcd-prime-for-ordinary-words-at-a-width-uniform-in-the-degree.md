# A linear gcd prime for ordinary words at a width uniform in the degree

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit $\alpha$, of degree $d$ and logarithmic Mahler measure $0<H\le0.01$. Fix any binary word $V$ of length $n$ and draw a uniform binary word $U$ of the same length, interpreting each as a polynomial. Set $R=|\mathrm{Res}(P,U-V)|$. For **all** sufficiently large $n$, simultaneously as a probability bound for each such $P,V$ with $d\le n^{9/10}$, the following holds except with probability at most $\exp(-0.0001nH)$:
```math
 R\ne0,\qquad
 \sum_{p}\ln p\ \ge\ 0.99nH .
```
The sum uses distinct primes $p>n^2$ of valuation exactly one in $R$, away from the discriminant of $P$. Their polynomial gcd is a single $T-x$ over $\mathbb F_p$, with $`\mathop{\mathrm{ord}}_p(x)>\max(n,p^{19/40})`$. In particular the two different words coincide in the ordinary additive cyclic group of order $p$ at this multiplier. The threshold for $n$ is independent of the unit. The event is per input and reference. The percentage is relative to $nH$, which can be smaller than a fixed fraction of $n$ if $H$ tends to zero. The degree-uniform estimates below complement the sharper height-dependent percentage and prime cutoff for each fixed unit. [Fixed-unit theorem and ideal sieve](one-linear-gcd-carries-almost-all-of-an-ordinary-word-norm-at-small-measure.md)

Write $w=(U-V)(\alpha)$ and $I=(w)$ in the ring of integers for $w\ne0$. Put $Y=n^2$, $s=0.96$, $t=0.0401$, $\kappa=19/40$. Call a prime excluded if it divides the discriminant, or some residue image of $\alpha$ there has order at most $\max(n,p^\kappa)$. For an integral ideal $I\ne0$ let $G(I)$ be the product of the unexcluded primes above $Y$ appearing to exponent one in its absolute norm $NI$. At these primes reduction of $P$ gives the prime ideals and residue degrees, since the index of the power order is prime to $p$. For $I=(w)$, valuation one entails exactly one residue factor dividing $U-V$ and its degree is one. [Dedekind's factorization theorem](https://www.jmilne.org/math/CourseNotes/ANT.pdf)

## Bounding the sieve as the degree grows

Use the Euler series $Z=\sum_{I\ne0}(NI)^{-s}G(I)^{-t}$. We show $\ln Z=O(n^{0.98}\ln(2n))$ with an absolute implied constant. At primes up to $Y$ the Euler factor is at most $(1-p^{-s})^{-d}$, so their log contribution is $O(d Y^{1-s})=O(n^{0.98})$. At unexcluded primes above $Y$ put $u=p^{-s}$. The coefficient series of the unweighted factor is dominated coefficientwise by $(1-u)^{-d}$ since the possible residue degrees are positive and there are at most $d$ prime ideals above $p$. The degree-one terms have the extra factor $p^{-t}$, and all terms of higher degree total $O(d^2u^2)$ uniformly for $du\le1/4$. This follows from $\binom{j+d-1}{j}\le d^j$ for $d\ge1$. Therefore the total log cost there is
```math
 O\left(d\sum_{m>Y}m^{-s-t}+d^2Y^{1-2s}\right)
                  =O(d+d^2Y^{1-2s}).
```
The first sum converges since $s+t>1$. Excluding primes above $Y$ adds at most a constant times $d\sum p^{-s}$ over the excluded primes. Split that sum into three bounds.

* The polynomial discriminant satisfies $\ln|\mathrm{disc}(P)|\le d\ln d+(2d-2)H$ by Hadamard's bound on the Vandermonde determinant after dividing each row by the largest modulus of its entries. This costs $O(d^2\ln(2d)Y^{-s})$ in $\ln Z$.
* A residue image of order at most $n$ forces $p\mid\prod_{j\le n}N(\alpha^j-1)$. Each nonzero integer factor has log absolute value at most $d\ln2+jH$. All these primes together cost $O(d(dn+Hn^2)Y^{-s})=O(n^{0.98})$.
* In a dyadic interval $[X,2X]$, a residue image of order at most $p^\kappa$ makes $p$ divide that product up to $j\le(2X)^\kappa$. The number of such primes is $O(d X^\kappa+H X^{2\kappa})$. Summing their costs in $\ln Z$ gives $O(d^2Y^{\kappa-s}+dH Y^{2\kappa-s})$, since $2\kappa<s$. This is $O(n^{0.90})$ for $d\le n^{0.9}$.

All constants so far depend at most on the displayed numerical parameters. Each possible $w$ has $NI\le n^d e^{nH}$. The number of distinct $w$ from this construction giving the same principal ideal is at most $\exp(O(d\ln(2n)))$ uniformly. Indeed the positive parts of the archimedean log moduli have sum at most $d\ln n+nH$, counting complex conjugates twice. Their negative parts have no larger sum by integrality. Bin the log modulus at each embedding into intervals of length $1/8$ and the argument into intervals of length $1/8$. The number of joint cells is at most $(C(d\ln n+nH+1))^d$. Two generators of one ideal in the same cell have unit ratio $u$ with $|\sigma(u)-1|<1$ at every embedding and consequently $u=1$.

## From ideals to fair words

At every target the length-$`n`$ fair binary word has maximum atom at most $e^{-nJ}$, where for any positive integer $r$
```math
 J=H+\frac{1}{r}\ln\frac{\Theta(2r)}{\Theta(2r e^{-2rH})},
                 \qquad \Theta(v)=\sum_{j\in\mathbb Z} e^{-vj^2}.
```
In the progression Gaussian bound, the modulus of the one-bit characteristic function is $`|\cos(\pi y)|\le e^{-2\|y\|^2}`$, so its parameter $g$ is two. Fourier inversion at any target is bounded by the integral of that modulus product. This is the iid estimate before any conditioning on digit counts. Poisson summation gives the displayed formula. [Gaussian progression estimate](../2026-12-13/random-permutations-that-recover-every-subset-of-a-prime-power-list.md#a-bound-using-all-conjugates)

Take $r$ nearest to $1/(2H)$. Then $0.495\le rH\le0.505$, $r\ge49.5$ and $2r e^{-2rH}>32$. Since $\ln\Theta(v)\le 3e^{-v}$ at $v\ge32$, we have $J/H\ge1-7e^{-32}>0.99999$ throughout the stated range.

For the nonzero outcomes with $\ln G(I)<0.99nH$, bound their number of possible values $w$ by $\exp(O(d\ln(2n)))(n^d e^{nH})^s \exp(0.99tnH) Z$. Each value has probability at most $e^{-nJ}$. The single zero outcome obeys the same atom bound. Thus the nonzero exceptional probability is at most
```math
  \exp\big[-(0.99999-s-0.99t)nH+O(n^{0.98}\ln(2n))\big].
```
Here $0.99999-s-0.99t=0.000291$. Uniformly through $d\le n^{9/10}$ the degree lower bound for logarithmic Mahler measure gives $H\gg(\ln(2n))^{-3}$. Hence the error is $o(nH)$ uniformly and the asserted probability follows after including the zero difference. [Degree lower bound](https://doi.org/10.4064/aa-34-4-391-401)

For example a prime-norm test at width $n=\lceil d^{10/9}\rceil$ already captures this percentage for every sufficiently large degree in the height window. This controls an unbounded set of degrees at one finite width. No assumption about prior splitting of $P$ at small primes enters the estimate.

More generally fix any $0<\epsilon<1$, $B\ge2$, $0<\kappa<1/2$ and $0<\theta<1$. There are $H_0,c>0$ such that at all sufficiently large widths the conclusion holds uniformly with $d\le n^{1-\epsilon}$, $0<H\le H_0$, prime cutoff $n^B$, order greater than $\max(n,p^\kappa)$, fraction $\theta$ and exceptional probability $e^{-cnH}$. To verify this put $Y=n^B$ and first let $s$ approach one from below. The exponents of $n$ in the error bounds above are at most
```math
 \begin{gathered}
 1-\epsilon+B(1-s),\quad 1-\epsilon,\quad 2-2\epsilon+B(1-2s),\quad
 2-2\epsilon-Bs,\quad 3-2\epsilon-Bs,\quad 3-\epsilon-Bs,
 \\ 2-2\epsilon+B(\kappa-s),\quad 1-\epsilon+B(2\kappa-s).
 \end{gathered}
```
At $s=1$ every exponent is strictly below one. Choose $s<1$ sufficiently close to one, also with $s>2\kappa$, then choose $t>1-s$ with $s+\theta t<1$. These choices make the sieve and counting errors $O(n^{1-\xi}\ln(2n))$ for fixed $\xi>0$. Since $J/H\to1$ uniformly as $H\to0$ in the Gaussian calculation, choose $H_0$ so that the atom exponent exceeds $s+\theta t$ by a fixed positive margin in units of $H$. The same degree bound absorbs the errors. In particular, along any sequence $H\to0$, at width any fixed power $d^{1+u}$ rounded up with $u>0$, the fraction captured tends to one in probability for each fixed $B,\kappa$. Indeed $\ln R\le nH+d\ln n=(1+o(1))nH$ in this range.

## Width within a logarithmic factor of the degree in the smallest-height regime

The same $99$ percent conclusion, cutoff $n^2$ and order $>\max(n,p^{19/40})$ hold with exceptional probability at most $\exp(-0.001\sigma nH)$ throughout the wider range
```math
   \sigma=\max\{1/\ln n,\ 2000e^{-0.88/H}\},\qquad
        d\,n^{2\sigma}(\ln n)^5\le n,\qquad 0\lt H\le0.01 .
```
In particular $d\le n/(e^2(\ln n)^5)$ suffices when $H\le0.8/\ln\ln n$ and $n$ is sufficiently large. For any sequence of units with $H\to0$, this gives widths $d^{1+o(1)}$ that capture the stated fraction at simple scalar reductions.

Here take $s=1-\sigma$ and $t=1.005\sigma$. For sufficiently large $n$ these have $s>0.98$ and $s-2\kappa>0.03$ uniformly in $H$. Now $s+0.99t=1-0.00505\sigma$. Using $g=4.9$ instead of two in the fair binary Fourier bound and $r=\lfloor 1/(2H)\rfloor$ gives $J/H\ge1-5e^{-0.88/H}\ge1-0.0025\sigma$. Indeed $0.49\le rH\le0.5$, so $gr e^{-2rH}>0.88/H$, and $`|\cos(\pi y)|\le\exp(-4.9\|y\|^2)`$ by integration of the logarithmic derivative. [Explicit theta bound](one-linear-gcd-carries-almost-all-of-an-ordinary-word-norm-at-small-measure.md#the-largest-binary-atom-at-small-measure)

For the small primes use $\sum_{p\le Y}p^{-s}\le Y^\sigma\sum_{p\le Y}p^{-1}=O(n^{2\sigma}\ln\ln n)$ by Mertens' estimate. For the unexcluded linear terms above $Y$ use $\sum_p p^{-1-0.005\sigma}\le\ln\zeta(1+0.005\sigma)=O(\ln\ln n)$ since $\sigma\ge1/\ln n$. Their higher terms are $O(d^2Y^{1-2s})$. All excluded-prime contributions and the higher terms together are $O(d n^{2\sigma}+d\ln(2n))$ by the previous estimates with $d\le n$. For instance $d^2 Y^{\kappa-s}\le d n^{2\sigma}$ since $2\kappa<1$, and $d(dn+Hn^2)Y^{-s}=O(d n^{2\sigma})$. The dyadic constants stay bounded because $s-2\kappa$ does. The total counting cost is therefore
```math
          O(d\ln n+d n^{2\sigma}\ln\ln n)
                    =O(n/(\ln n)^4)=o(\sigma nH).
```
The last comparison uses the full degree estimate $H\gg(\ln\ln n/\ln n)^3$ for $d\le n$ at large $n$, by eventual monotonicity and bounded-degree finiteness. The atom margin of $0.00255\sigma$ proves the claim, including the single zero outcome. [Prime harmonic sum](https://math.mit.edu/classes/18.785/2018fa/LectureNotes18.pdf) · [Dobrowolski's bound](https://doi.org/10.4064/aa-34-4-391-401)

For the asserted width along a sequence, put $b=4000e^{-0.88/H}$ and take $n=\lceil(d(\ln d)^6)^{1/(1-b)}\rceil$ for large $d$. Then $n^{1-b}\ge d(\ln d)^6$ and $n^{2\sigma}=\max(e^2,n^b)$. The extra logarithm absorbs both the constant and the replacement of $\ln d$ by $\ln n$. As $H\to0$, bounded-degree finiteness implies $d\to\infty$ and $b\to0$, so $\ln n/\ln d\to1$.
