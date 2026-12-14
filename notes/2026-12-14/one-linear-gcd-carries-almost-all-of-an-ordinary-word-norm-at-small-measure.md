# One linear gcd carries almost all of an ordinary word norm at small measure

Fix a nontorsion algebraic unit $\alpha$ with monic minimal polynomial $P$, degree $d$ and logarithmic Mahler measure $H$. Take an arbitrary binary reference word $V$ on exponents $0,\ldots,n-1$. Draw a binary word $U$ on those sites with independent fair bits. Put $w=U(\alpha)-V(\alpha)$ and $`R=|N_{\mathbb Q(\alpha)/\mathbb Q}w|=|\mathop{\mathrm{Res}}(P,U-V)|`$.

Suppose $0<H\le1/100$ and set $\eta=\exp(-1/(3H))$. Uniformly in the reference, except with probability at most $\exp(-\eta^2nH/8)$ at all sufficiently large widths for this unit, $R$ is nonzero and
```math
   \sum_{\substack{\ell>n^{1/\eta},\ v_\ell(R)=1
            \\ \gcd(P,U-V\bmod\ell)=T-x,
              \ \mathop{\mathrm{ord}}_\ell(x)>\ell^{(1-\eta)/2}}}\ln\ell
                   \ \ge\ (1-\eta)nH .                                \tag{1}
```
All primes here are rational, distinct and outside the discriminant of $P$. One linear gcd therefore captures a fraction tending to one across every signature as $H$ tends to zero. The cutoff exponent grows at the same time. The proof gives a positive fraction of $nH$. The original uniform question requires a positive fraction of $n$ when the unit varies.

A statistic with thresholds specified in advance follows. Let $L_n$ be the sum of $\ln\ell$ at valuation-one primes above $n^2$ with a linear gcd and root order exceeding $\ell^{1/3}$, assigning zero to the zero difference. For every source in (1) and every sequence of reference words,
```math
       (1-e^{-1/(3H)})H\le \liminf_n\frac{\mathbb E L_n}{n}
          \le\limsup_n\frac{\mathbb E L_n}{n}\le H .
```
The lower estimate is (1) with weaker thresholds and the upper estimate is the integer norm bound below. Thus a source-independent prime test recovers the logarithmic measure to a vanishing relative error in the small-measure regime.

There is also a growing prime cutoff at a fixed Salem number $1<\alpha<2$, where $H=\ln\alpha$. Let $S_n$ be the set of **distinct** ordinary endpoints $U(\alpha)$ and sample uniformly from $S_n$. Fix $A>0$, $0<\delta<1$ and $0<\kappa<1/2$. There is $c>0$ such that for
```math
      Y=\exp\!\left(cn\frac{\ln\ln n}{\ln n}\right)
```
and every reference $V$, at all sufficiently large $n$, except with probability $\le n^{-A}$,
```math
          \sum_{\substack{\ell>Y,\ v_\ell(R)=1
                \\ \gcd(P,U-V\bmod\ell)=T-x,
                       \ \mathop{\mathrm{ord}}_\ell(x)>\ell^\kappa}}\ln\ell
                         \ \ge\ (1-\delta)nH .                         \tag{2}
```
All these equalities and gcds depend only on the endpoints of the two words. At each such prime the scalar $x$ also has exactly the signed relations of $\alpha$ through width $\lfloor\ln\ell/(2H)\rfloor$. Indeed a signed polynomial $F$ of this width $m$ has $|N F(\alpha)|\le m^d e^{(m-1)H}<\ell$ for all sufficiently large $\ell$ if the value is nonzero. Every native equality reduces.

## A sieve that keeps track of the gcd degree

Write $K=\mathbb Q(\alpha)$. Every nonzero $w$ has integral ideal $I=(w)$ with $N I=R\le n^d e^{(n-1)H}$. Each ideal has at most $n^{O_d(1)}$ generators from this list at fixed $\alpha$. The sum of the positive parts of $\ln|\sigma w|$ over all embeddings is at most $d\ln n+(n-1)H$. Integrality bounds the sum of the negative parts by the same number. Bin each logarithm and each argument into intervals of width at most $1/8$. This costs polynomially many cells at fixed degree and height. Generators of the same ideal in the same cell have unit ratio $u$ satisfying $|\sigma u-1|<1$ for every embedding. The integer norm of $u-1$ forces $u=1$. [Generator packing for binary norms](../2026-12-09/how-much-binary-growth-one-autocorrelation-value-retains.md#uniform-multiplicity-at-a-reciprocal-unit)

Exclude primes dividing the discriminant and primes at which any image of $\alpha$ has multiplicative order $\le\ell^\kappa$. There are $O_\alpha(X^{2\kappa})$ excluded primes in $[X,2X]$. Indeed each prime of the second kind divides one of the nonzero integers $N(\alpha^j-1)$ for $j\le(2X)^\kappa$. The sum of their logarithmic absolute values is $O_\alpha(X^{2\kappa})$, since $|N(\alpha^j-1)|\le 2^d e^{jH}$. At an unexcluded prime the factorization of $P$ modulo $\ell$ is squarefree and gives the primes of $K$ above $\ell$ with their residue degrees $f_j$. For $I=(w)$, $v_\ell(R)=\sum_j f_jv_{\mathfrak p_j}(I)$ and the gcd degree is $\sum_{j:v_{\mathfrak p_j}(I)>0} f_j$. In particular valuation one gives a unique linear gcd. [Prime decomposition in a power order away from its index](https://www.jmilne.org/math/CourseNotes/ANT.pdf)

For an integer $k\ge1$, define $G(I)$ as the product, once each, of the unexcluded primes above a cutoff $Y$ with $1\le v_\ell(NI)\le k$. For $s,t>0$ use the series
```math
                 Z=\sum_{I\ne0}(NI)^{-s}G(I)^{-t} .
```
The sum is over integral ideals. Its Euler factor at an excluded or small prime is at most $(1-\ell^{-s})^{-d}$. At any other prime the number of ideals of norm $\ell^j$ is at most $\binom{j+d-1}{d-1}$, by coefficientwise comparison with $(1-X)^{-d}$. Thus the logarithm of its factor is bounded by
```math
                  d\ell^{-s-t}+O_{d,k}(\ell^{-2s-t}
                                       +\ell^{-(k+1)s})                 \tag{3}
```
for large $\ell$ and $s$ bounded away from zero. If $k=1$ the first error can be omitted. The number of nonzero possible differences with $\ln G(I)\le\theta nH$ is at most
```math
        n^{O_d(1)}\,(n^d e^{nH})^s\exp(t\theta nH)Z .                  \tag{4}
```
All these bounds are uniform in $V$. They also apply when $V$ depends on $n$.

## The largest binary atom at small measure

Let $\Theta(y)=\sum_{j\in\mathbb Z}e^{-yj^2}$. For the fair word and any target, the native Fourier progression estimate gives an atom bound $e^{-nJ}$, where for any integer $r\ge1$ one may take
```math
     J=H+\frac1r\ln\frac{\Theta(gr)}{\Theta(gr e^{-2rH})},
                      \qquad g=49/10 .
```
Indeed the single-bit Fourier modulus is $`|\cos(\pi y)|\le\exp(-\pi^2\|y\|^2/2)`$. Integrate $\tan v\ge v$ on $[0,\pi/2)$ and use periodicity. Thus the integrated Gaussian majorant in the progression proof applies with $g=49/10<\pi^2/2$. The Fourier phase for the chosen target has modulus one. No conditioning on a word's weight is necessary. Poisson summation gives the displayed form. [Progression estimate using all conjugates](../2026-12-13/random-permutations-that-recover-every-subset-of-a-prime-power-list.md#a-bound-using-all-conjugates)

For $H\le1/100$ choose $r=\lfloor1/(2H)\rfloor$, so $0.49\le rH\le0.5$. Then $gr e^{-2rH}\ge0.88/H$, since $4.9\cdot0.49/e>0.88$. Use $\Theta(y)\le1+2e^{-y}/(1-e^{-3y})$ and $\ln(1+u)\le u$ to obtain
```math
            J/H\ \ge\ 1-5e^{-0.88/H}\ \ge\ 1-\eta^2/8 .
```
The second inequality follows from $40\exp[-(0.88-2/3)/H]<1$.

Take $k=1$, $Y=n^{1/\eta}$, $\kappa=(1-\eta)/2$, $s=1-\eta/2$, $t=\eta/2+\eta^2/8$ and $\theta=1-\eta$. Formula (3) is summable since $s+t>1$ and $2s>1$. The excluded primes above $Y$ cost $O_\alpha(1)$ in $\ln Z$ by the dyadic count and $s>2\kappa$. All primes below $Y$ cost $O_{\alpha,d}(Y^{1-s})=O_{\alpha,d}(\sqrt n)$. Now $s+t\theta\le1-3\eta^2/8$. Multiply (4) by the atom bound and include the possible zero difference, whose probability is also at most $e^{-nJ}$. This proves (1) with the stated margin.

## A growing prime cutoff and ordinary Salem endpoints

At a positive real radix $1<\alpha\le2$, consecutive points of the ordered set $S_n$ have gaps at most one. This follows by adjoining $\alpha^n+S_n$ to $S_n$: the separation between the start of the translate and the last old point is $\alpha^n-(\alpha^n-1)/(\alpha-1)\le1$. Hence $|S_n|\ge1+(\alpha^n-1)/(\alpha-1)\ge\alpha^n$. For a Salem number this is $e^{nH}$. More generally the proof of (2) and the reference averaging below apply to every fixed unit with $|S_n|\ge e^{nH}$ at every width. For instance, if $r$ counts expanding conjugates with both members of every complex pair, it suffices that $rH\le[\mathbb Q(\alpha):\mathbb Q(\alpha^r)]\ln2$. This is the power-lane volume bound with the first power selected. [Positive volume of the binary attractor on expanding coordinates](../2026-12-13/the-measure-window-for-a-first-extra-equality-after-five-degree-squares.md#selecting-independent-lanes-of-an-auxiliary-power)

Fix a constant $B>0$, put $\eta=B\ln n/(nH)$, $s=1-\eta$, $t=\eta+1/n$, and choose $c=H/(2B)$ in the definition of $Y$. Then $Y^\eta=\sqrt{\ln n}$. With $k=1$, formula (3) above $Y$ costs $O_d(\ln n)$ in $\ln Z$. Indeed $\sum_\ell \ell^{-1-1/n}\le\ln\zeta(1+1/n)\le\ln(1+n)$ and $2s$ stays bounded away from one. The excluded-prime tail stays bounded since $s-2\kappa$ is bounded away from zero. Below $Y$, convexity of $e^{\eta v}$ on $0\le v\le\ln Y$ gives
```math
    \sum_{\ell\le Y}\ell^{-1+\eta}
       \le\sum_{\ell\le Y}\ell^{-1}
           +\frac{Y^\eta-1}{\ln Y}\sum_{\ell\le Y}\frac{\ln\ell}{\ell}
       =O(\ln\ln Y+Y^\eta)=O(\ln n).
```
Here the constants in the coefficient of $\ln n$ can be chosen independently of the fixed $B$, with the width threshold allowed to depend on $B$. [Mertens' estimates for the two prime sums](https://math.mit.edu/classes/18.785/2018fa/LectureNotes18.pdf#page=1)

Take $\theta=1-\delta$ in (4) and divide by $|S_n|\ge e^{nH}$. Including the zero difference gives an exceptional fraction bounded by $e^{-nH}+\exp((-B\delta+O_{\alpha,\kappa}(1))\ln n)$. Choosing $B$ sufficiently large gives (2).

There are many different scalar primes even for one long endpoint when the short reference varies. Put $L=\lfloor(\ln Y-2d\ln n)/H\rfloor$. For large $n$ this is positive and shorter than $n$. All signed equalities up to width $L$ are preserved at every scalar root of $P$ modulo every unexcluded prime above $Y$, since $L^d e^{(L-1)H}<Y$. Average (2) over $S_L$ and use Markov's inequality. For at least a fraction $1-n^{-A/2}$ of the long endpoints, a fraction $1-n^{-A/2}$ or more of the short references have the asserted prime divisors. At a fixed prime each of the at most $d$ scalar roots can match at most one of these short endpoints, by injectivity on $S_L$. Thus each such long endpoint needs at least
```math
            (1-n^{-A/2})|S_L|/d\ \ge\ (1-n^{-A/2})Y/(d e^H n^{2d})
```
distinct rational primes to realize the collisions. Each witness prime is at most $e^{nH}n^d$.

## A numerical example under the fair word law

For the degree-ten Salem number with $P=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$, take $Y=n^2$, $\kappa=1/4$, $k=1$, $s=0.501$, $t=1/2$ and $\theta=0.96$. One may also exclude every prime where an image of $\alpha$ has order at most $n$. There are $O_\alpha(n^2)$ of these, costing $O_\alpha(n^{2-2s})=o(n)$ in $\ln Z$ above $n^2$. The primes below $n^2$ cost $O_d(n^{2-2s})$ as well. The other excluded primes have $2\kappa<s$ and formula (3) converges.

Use $r=3$ in the atom bound. The isolating interval $11762/10000<\alpha<11763/10000$ gives $3H>0.48$ and $3g\exp(-6H)>5.5$. Since $e^{5.5}>240$, the relative deficit in $J/H$ is at most $2/[0.48\cdot240(1-240^{-3})]<0.018$. Thus $J/H>0.982$ and $s+t\theta=0.981$. The inequalities are strict, leaving the margin to absorb the sublinear terms in (4). For all sufficiently large widths, with exceptional probability at most $e^{-0.001nH}$, at least $0.96nH$ is carried by primes $\ell>n^2$ of valuation one with the unique scalar gcd root of order greater than $\max(n,\ell^{1/4})$. This conclusion holds for the original independent fair bits against every reference word. [Real root interval](second-order-count-of-positive-power-representations.md#removing-distinct-digits-in-blocks)
At width $21$ take $U=T^{20}$ and $V=1+T+T^8$. The entire absolute resultant is the prime $20177$. The unique scalar root is $6859$ and its order is $20176$.

```gp
P=x^10+x^9-x^7-x^6-x^5-x^4-x^3+x+1; W=x^20-1-x-x^8; p=20177;
if(abs(polresultant(P,W))!=p || !isprime(p),error("integer norm"));
g=gcd(P*Mod(1,p),W); z=Mod(6859,p);
if(poldegree(g)!=1 || subst(g,x,z)!=0 || znorder(z)!=20176,error("scalar gcd"));
l=11762/10000; u=11763/10000; a=4/25;
if(sum(j=0,10,a^j/j!)+a^11/11!/(1-a/12)>=l,error("lower height"));
if((147/10)/u^6<=11/2 || sum(j=0,14,(11/2)^j/j!)<=240,error("theta argument"));
if(2/((12/25)*240*(1-240^-3))>=18/1000 || 501/1000+12/25!=981/1000,error("rate"));
```
