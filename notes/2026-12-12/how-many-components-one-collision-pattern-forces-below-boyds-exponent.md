# How many components one collision pattern forces below Boyd's exponent

Put $P(X,Y)=1+X+(1+X+X^2)Y+(X+X^2)Y^2$, $H=\log M(P)$ and $\delta_B=H/\log 2=0.328186032335\ldots$. In the prime field use $n=\lfloor\log_2 p\rfloor$. Mark each $x$ of multiplicative order greater than $(\log p)^2$ with at most $p^\delta$ distinct binary subset sums on $1,x,\ldots,x^{n-1}$. Join two distinct marks when they have equal nonzero powers with exponents of magnitude at most $(\log p)^2$. The partition at a mark specifies which labeled binary words give the same sum.

There are absolute $c,\epsilon_0>0$ such that for every $0<\epsilon<\epsilon_0$, a positive lower relative density of primes has one partition occurring in at least $c\epsilon^{-2/3}$ components at cutoff $\delta_B-\epsilon$. One may take $c=1/500$ for all sufficiently small $\epsilon$. At $\delta_B$ the number exceeds every fixed bound on a positive lower relative density of primes, with the set of primes allowed to depend on the bound. In particular the earlier restriction to cutoffs strictly above $\delta_B$ in the explicit construction can be removed. The argument gives the oscillation producing the examples and an integral degree bound for every nontorsion factor in the family. [Earlier graph and partition transfer](the-entire-small-support-spectrum-in-one-prime-cycle-at-full-width.md#the-same-word-partition-in-arbitrarily-many-components) · [Boyd and Mossinghoff on small bivariate measures](https://doi.org/10.1080/10586458.2005.10128936)

## The oscillating specialization

Let $H_m=\log M(P(T^m,T^{m+1}))$, $b=\arccos(-3/4)$ and $\beta=5/(2\sin b)$. For $m\to\infty$ we have
```math
 H_m-H=-\sqrt{\frac{2}{\pi\beta}}\,(m+1)^{-3/2}
               L((2m+1)b)+O(m^{-2}),\qquad
 L(v)=\sum_{k\ge1}\frac{\cos(kv-\pi/4)}{k^{3/2}} .                  \tag{1}
```
In particular some $c_0>0$ has $H_m<H-c_0m^{-3/2}$ on a set of positive lower density of integers $m$. The reverse inequality $H_m>H+c_0m^{-3/2}$ also holds on a set of positive lower density. More precisely both sets of signs for $H_m-H$ have natural densities given by the normalized lengths of the corresponding opposite sign sets for $L$. The two nondegenerate critical points of the torus curve determine the power and phase in (1).

On the torus remove the central monomial $XY$ and write
```math
 F(s,t)=1+2\cos s+2\cos t+2\cos(s+t),\qquad f=\log|F|.
```
Use the Fourier coefficients with exponent $-i(js+kt)$ and normalized Lebesgue measure on each circle. For fixed $m$ the continuous function
```math
 g_m(w)=\frac1{2\pi}\int_{-\pi}^{\pi}f(mv,(m+1)v+w)\,dv
```
has $g_m(0)=H_m$. Continuity follows from Jensen's formula and continuity of the roots of $P(T^m,e^{iw}T^{m+1})$, whose leading coefficient has modulus one. Its mean is $H$ by the torus covering. The map $(v,w)\mapsto(mv,(m+1)v+w)$ has kernel of size $m$. Thus $g_m$ has Fourier modes only at multiples $mk$, and the coefficient there is $\widehat f(-(m+1)k,mk)$. Indeed $mkw=mk t-(m+1)k s$ modulo $2\pi$ on this covering. Fubini applies to the integrable logarithm. The coefficient estimate below is summable, so uniqueness of Fourier series for this continuous function gives
```math
 H_m-H=2\sum_{k\ge1}\widehat f(-(m+1)k,mk).
```
The coefficients in this sum are real by invariance under simultaneous negation.

For $-\pi<t<\pi$ put $A(t)=\cos(t/2)-1/(4\cos(t/2))$. Then $F=4\cos(t/2)(A(t)+\cos(s+t/2))$. Put $a=2\arccos((\sqrt2-1)/2)$. For $|t|<a$ the two real zeros in $s$, taken modulo $2\pi$, are
```math
 s_\pm(t)=-t/2\ \pm\arccos(-A(t)).
```
Set $N=(m+1)k$, $r=m/(m+1)$. The partial Fourier coefficient at frequency $-N$ in $s$ is $-(e^{iNs_+(t)}+e^{iNs_-(t)})/(2N)$ for $|t|<a$. This follows by factoring the quadratic in $e^{is}$ and using the Fourier coefficients of $\log|1-e^{is}|$. On $a<|t|<\pi$ the two roots have reciprocal moduli, and the partial coefficient has modulus $`e^{-N\mathop{\mathrm{arcosh}}(-A(t))}/N`$ by the convergent logarithm series. Its contribution after integration in $t$ is $O(N^{-3})$, since $`\mathop{\mathrm{arcosh}}(-A(t))`$ is bounded below away from the endpoints $|t|=a$ and grows at least as a positive constant times $\sqrt{|t|-a}$ near them.

The oscillatory integrals left over have phases $s_\pm(t)-rt$ and prefactor $-1/(4\pi N)$. For $r=1$, stationarity on the zero curve is $F_s+F_t=0$. With $U=(s+t)/2$, $V=(s-t)/2$, the two equations are
```math
 F=4\cos^2 U+4\cos U\cos V-1=0,\qquad
 F_s+F_t=-4\sin U(2\cos U+\cos V)=0 .
```
The factor $2\cos U+\cos V$ cannot vanish on this curve. The two stationary points on the torus are $(b,-b)$ and $(-b,b)$. At the first, $F_s=-2\sin b\ne0$, the first derivative of $s(t)$ is one, and the second is $-(F_{ss}+2F_{st}+F_{tt})/F_s=-5/(2\sin b)=-\beta$. The second point has the opposite second derivative.

For all $r$ sufficiently near one these points continue uniquely. Denote the maximum-phase point by $(s_r,t_r)$, its phase by $\phi_r=s_r-rt_r$, and its absolute second derivative by $\beta_r$. They vary smoothly. Outside fixed neighborhoods of the two stationary points the oscillatory integrals are $O(1/N)$ by integration by parts, uniformly in $r$. At each branch endpoint use $t=\pm(a-z^2)$ for $z\ge0$. Since $A$ crosses $-1$ simply, the branches extend smoothly in $z$ with nonzero first derivative of the phase at zero, and the integration amplitude has a factor $2z$. On the remaining compact pieces one uses the original variable. The one-dimensional stationary phase formula for the two interior points therefore gives, uniformly for $k\ge1$ and all large $m$,
```math
 \widehat f(-N,mk)
 =-\frac{\cos(N\phi_r-\pi/4)}{\sqrt{2\pi\beta_r}\,N^{3/2}}
      +O(N^{-2}).
```
The uniformity also follows from the smooth parameter version of stationary phase on compact neighborhoods where the second derivative stays away from zero. [Stationary phase with parameters](https://math.stanford.edu/~andras/205C-2.pdf#page=6)

Now $\phi_1=2b$ and $\phi'_1=-t_1=b$. Hence $(m+1)\phi_r=(2m+1)b+O(1/m)$ and $\beta_r=\beta+O(1/m)$. The series for $L$ is uniformly convergent and $1/2$-Hölder by summing $k^{-3/2}\min(2,k|h|)$ for an increment $h$. Summing the coefficient estimate and replacing the phase gives (1). Since $2\cos b=-3/2$ is a rational noninteger, $e^{ib}$ is not a root of unity. Thus $(2m+1)b$ equidistributes on the circle, including on dyadic intervals of integers. The continuous function $L$ has mean zero and nonzero first Fourier coefficient. There are open arcs where it exceeds a fixed positive constant and where it falls below its negative. For the exact sign densities, $L$ is real analytic away from $v=0$ modulo $2\pi$, from the continuation of $`\mathop{\mathrm{Li}}_{3/2}(e^{iv})`$ there, or from the integral for the series obtained by inserting the Laplace integral for $k^{-3/2}$. Its zero set has measure zero.

## How many conjugates give different components

The polynomial $P(T^m,T^{m+1})$ is monic with constant term one. Its degree is $4m+2$ and the gap from its highest term to the next is $m$, for $m\ge2$. Every root of modulus $r>1$ satisfies $r^m\le6$ by the triangle inequality. Dimitrov's house bound gives $r\ge2^{1/(4d)}$ for at least one conjugate of each nontorsion factor of degree $d$, so
```math
                       d\ge\frac{m\log2}{4\log6}.                   \tag{2}
```
One may apply the disk form of the house bound to the reversed minimal polynomial, normalized to constant coefficient one. At least one nontorsion factor exists for all large $m$ because $H_m\to H>0$. [Dimitrov's house theorem](https://arxiv.org/abs/1912.12545)

Each rational multiplicative line contains at most twelve of the conjugates of any one such factor. Here lines are taken modulo roots of unity. To see this, fix a conjugate $\alpha$ with $|\alpha|>1$ and put $u=\alpha^m,v=\alpha^{m+1}$. Every root $\zeta\alpha$ in its torsion class gives a torsion point $(X,Y)=(\zeta^m,\zeta^{m+1})$ of $C(X,Y)=P(uX,vY)$, and that pair determines $\zeta$ since $m,m+1$ are coprime. The reciprocal conjugate curve also contains the pair. The two curves are distinct and absolutely irreducible. Indeed $P$ is primitive quadratic in $Y$ with nonsquare discriminant $X^4-2X^3-5X^2-2X+1$; translation preserves irreducibility. Normalize by the monomial $uvXY$ and write the seven Laurent terms with central coefficient one. The coefficient of $X$ changes from $u$ to $1/\bar u$ on passing to the reciprocal conjugate. These coefficients differ. The common support also rules out any nontrivial monomial shift between the two curves. [Irreducibility calculation](the-critical-support-exponent-for-independent-slow-multipliers.md#a-specialization-with-linearly-many-distinct-lines)

Under $(X,Y)=(A,1/B)$, multiplication by $AB$ converts each Laurent equation into a cubic in $A,B$ with support $AB,A^2B,B,A,AB^2,A^2,B^2$. Their projective closures have the three common points $[0:0:1],[1:0:0],[0:1:0]$ outside the torus. Neither has a coordinate line as a component. Plane Bézout leaves at most six common torus points. Thus the torsion class above has size at most six. Galois transitivity gives the same size bound at every conjugate. If two conjugates lie on one rational line, equality of positive absolute Weil heights forces their exponents in a common power relation to have the same magnitude. They agree up to torsion and possibly inversion, which gives at most twelve per line. In particular (2) supplies at least $m\log2/(48\log6)$ lines in a single conjugacy orbit.

Take any large $m$ for which $H_m<H$. Choose one nontorsion irreducible factor and take primes splitting completely in its normal closure. At width $n$ the conjugate reductions preserve its full labeled binary partition for every sufficiently large such prime. A nonzero signed word at this root has absolute norm at most $n^d e^{(n-1)H_m}<p$ because $H_m<\log2$. The number of classes is $O_m((n+1)^d e^{nH_m})$ by embedding lattice counting. At every fixed $\delta>H_m/\log2$ this is at most $p^\delta$ for large $p$. Discard the density-zero exceptions for short order, short common powers between different native lines, and the theorem that the full graph is a disjoint union of cliques. Every selected line then contributes to a different component with this very same partition. The remaining primes have positive lower relative density. [Prime-field graph theorem](the-entire-small-support-spectrum-in-one-prime-cycle-at-full-width.md#consequence-for-ordinary-geometric-progressions)

In (1) take an arc about zero, where $L(0)=\zeta(3/2)/\sqrt2$. Since $\zeta(3/2)>2$ by integral comparison and $\beta=10/\sqrt7$, the leading coefficient times $L(0)$ exceeds $1/4$. By continuity the discrepancy is below $-m^{-3/2}/4$ for large $m$ with angle in a fixed open arc. For $\delta=\delta_B-\epsilon$, equidistribution then supplies such an integer
```math
        \tfrac14\epsilon^{-2/3}\le m\le\tfrac13\epsilon^{-2/3}
```
for every sufficiently small $\epsilon$. This gives $H_m<H-\epsilon\log2$. The number of conjugate lines is at least $\epsilon^{-2/3}\log2/(192\log6)>\epsilon^{-2/3}/500$. Since the normal closure of the chosen degree-$`d`$ factor has Galois group of order at most $d!$, the surviving prime set has lower relative density at least $1/(4m+2)!$. In particular this is at least $\exp(-C\epsilon^{-2/3}\log(1/\epsilon))$ for an absolute $C$.

At $\delta=\delta_B$, take $m$ in an interval $[A R,2A R]$ for a fixed sufficiently large absolute $A$. For all large $R$ this gives more than $R$ components on a set of lower relative prime density at least $\exp(-C'R\log(2R))$. A uniform component bound at some smaller fixed positive exponent remains open. The same family has a positive lower bound for its single-multiplier growth, including arbitrary signs on its seven terms. [Single-input lower bound](a-lower-bound-for-one-binary-support-satisfying-boyds-seven-term-relation.md)
