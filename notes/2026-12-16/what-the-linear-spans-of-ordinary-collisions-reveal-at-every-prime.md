# What the linear spans of ordinary collisions reveal at every prime

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$, and let $x\in\mathbb F_p^\times$ have order at least $n$. Write $Y_m$ for the number of subset sums of $1,x,\ldots,x^{m-1}$ and $g=(\ln Y_n)/n$. For $\ell=2,3$, identify $\mathbb F_\ell^n$ with the polynomials of degree less than $n$. Define $C_\ell$ as the linear span over $\mathbb F_\ell$ of the reductions of the observed polynomials

~~~math
 E=\sum_{i=0}^{n-1}e_iT^i,\qquad e_i\in\{0,\pm1\},\qquad
 E(x)=0\bmod p,\qquad \sum_i |e_i|\le 65536 .
~~~

Each input is the difference of two ordinary binary words with the same endpoint. One can use any subset of the observed polynomials in every result below. Write $v_i$ for the image of $T^i$ in $\mathbb F_\ell^n/C_\ell$. A dependence of the $v_i$ can use arbitrarily many observed polynomials and need not itself be a collision at $x$.

The ternary quotient gives two sufficient conditions for $Y_n>\exp(n/55)$ at every eligible prime. Either eight consecutive sites in some progression of stride $3^k$ have dependent images, or the ternary code contains three-term words whose nonzero differences between their two adjacent gaps have greatest common divisor at most $25$. The second test allows gaps comparable to $n$. A binary dual-code statistic below gives a separate positive-growth test through a growing range of window lengths.

## Which relations lift

For $n\le255$, adding a nonzero direction increases support by at least one until saturation, so $Y_n\ge\min(n+1,p)>\exp(n/55)$. Suppose $n\ge256$ and $g\le1/55$. The fixed-scale inverse estimate supplies a monic irreducible nontorsion unit polynomial $P$ with $P(x)=0\bmod p$, $d=\deg P\le(\ln p)/12$, and $H=\ln M(P)<3/160$. It is reciprocal by Smyth's bound. For each input $E$ a nonzero resultant would be divisible by $p$, yet satisfy

~~~math
 \ln|\mathop{\mathrm{Res}}(P,E)|
     \le d\ln(65536)+(n-1)H
     <\left(\frac{16\ln2}{12}+\frac{3}{160\ln2}\right)\ln p<\ln p .
~~~

Here $(n-1)\ln2<\ln p$, and $0.69<\ln2<0.70$. Thus $P\mid E$ over the integers and every member of $C_\ell$ is divisible by $\bar P=P\bmod\ell$. Along a sequence with $g\to0$ the all-prime inverse supplies a reciprocal mark with $d=o(n)$ and $H\le g+O(e^{-c/g})$ for some absolute $c>0$. The same resultant proof applies to that mark. [Fixed-scale inverse, with constants](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word) · [All-prime inverse, equation (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

For the observed subclass $Y_b\le e^{b/4}$ with $b=\lfloor\log_2 n\rfloor$, the weight cap may be removed at every sufficiently large eligible prime. A short collision then supplies a mark of degree $d<b$ and $H\le(\ln2)/2$ for which $d\ln n+(n-1)H<\ln p$. Every signed collision lifts to this mark. The native lower bound $g\ge(1-e^{-2H})/2$ gives $H<3/160$ under $g\le1/55$, and $H\le(1+o(1))g$ along $g\to0$. [Short mark and exact transfer](a-sparse-residue-polynomial-of-bounded-span-forces-ordinary-binary-growth.md#two-consequences-for-the-original-prime-cycle)

## Progressions of ternary syndrome columns

Let $R=\deg\mathop{\mathrm{rad}}(\bar P)$ over $\mathbb F_3$, counting each irreducible factor once. Suppose that $v_a,v_{a+q},\ldots,v_{a+(s-1)q}$ are dependent for $q=3^k$ and sites in the word. Then $T^aU(T^q)\in C_3$ for some nonzero $U\in\mathbb F_3[T]$ of degree at most $s-1$. Since $P$ is a unit polynomial and $U(T^q)=U(T)^q$, every residual root of $P$ is a root of $U$. Thus $R\le s-1$, whatever the multiplicities or the size of $q$.

Put $A=\ln3$ and $\lambda=A^2/\ln12$. We use the local estimate that if a fraction $\eta>0$ of the residual conjugates of an algebraic nontorsion unit equal a single sign, then its log measure is at least $f((\ln2)/\eta)$, where

~~~math
 f(B)=\frac{A^2}{3^j(A+2b)},\qquad j=\lfloor B/A\rfloor,\quad b=B-jA .
~~~

The function decreases and $f(\ln2)=\lambda$. If a positive integer $m$ sends a fraction $\eta$ of the residual conjugates of $\alpha$, a root of $P$, to one sign, the same fraction bound holds for $\alpha^m$ because each conjugate of $\alpha^m$ has the same number of lifts. Consequently $mH\ge\ln M(\alpha^m)\ge f((\ln2)/\eta)$. [Local fraction estimate, (6)–(8)](a-sparse-residue-polynomial-of-bounded-span-forces-ordinary-binary-growth.md#the-legendre-elliptic-period-in-its-modular-parameter)

For general $R$ the residual root orders have a common multiple
$m\le 2e^{1/2}3^{R/2}$. Indeed the linear factors $T\pm1$ cost at most a factor of two. In a pair of distinct reciprocal irreducibles of degree $h$, both root orders divide $3^h-1$. In a self-reciprocal irreducible of degree greater than one, inversion acts on the Frobenius orbit as a nonidentity involution, so the degree is $2h$ and all orders divide $3^h+1$. For each pair $(h,\pm)$ that occurs, include the corresponding integer only once. Each such occurrence consumes at least $2h$ of radical degree. The extra factor from the plus signs is at most $\prod_{h\ge1}(1+3^{-h})\le e^{1/2}$. All residual conjugates of $\alpha^m$ equal one. This gives

~~~math
 H\ge\frac{\lambda}{2e^{1/2}3^{R/2}},\qquad
 R\ge\frac{2}{\ln3}\ln(1/g)-O(1)\quad(g\to0).
~~~

In particular every Frobenius progression of at most $R$ sites has independent images. Eight sites give the explicit threshold above. Indeed a dependence would imply $R\le7$. If every reciprocal orbit or pair has total degree at most four, its orders divide $2,4,8$ or $10$ by the preceding finite-field computation. At most one orbit or pair of degree four occurs, so all root orders divide an $m\le20$, and $H\ge\lambda/20>3/160$. If one has degree six, its roots all have the same order, a divisor of $28$ for a sextic and of $26$ for two cubics. They all go to one sign under a single power $m\le14$: take the order itself for odd order, half of it for even order. At most one linear factor lies outside this orbit or pair. If at least a quarter of the conjugates occur at that linear sign then $H\ge f(4\ln2)>1/21$. Otherwise $mH\ge f(4\ln2/3)>1/3$, so $H>1/42>3/160$. The comparisons follow from $1.09<\ln3<1.10$ and $0.69<\ln2<0.70$ (for the latter bound on $f$, the numerator exceeds $1$ and the denominator is less than $3$). These cases exhaust $R\le7$.

A collection of progressions allows **arbitrary** strides, including strides comparable to $n$. Fix $s\ge2$ and put

~~~math
 E_s=\mathop{\mathrm{lcm}}\bigl(\{2\}\cup
       \{3^j-1,3^j+1:1\le j\le\lfloor(s-1)/2\rfloor\}\bigr).
~~~

Suppose a nonempty list of progressions with positive strides $q_i$ and at most $s$ sites each has dependent ternary columns on every progression. For each $i$ the values $\gamma^{q_i}$ on the residual roots $\gamma$ satisfy one nonzero polynomial of degree at most $s-1$. Their set is closed under Frobenius and inversion. Therefore each value has order dividing $E_s$, by the orbit computation above. All $\gamma^{q_iE_s}$ equal one. Taking the gcd over $i$ and removing powers of three (all residual orders are coprime to three) gives $H\ge\lambda/(DE_s)$, where $D$ is the part of $\gcd_i q_i$ coprime to three. Whenever $s,D$ are bounded this forces a uniform positive $g$ by the inverse theorem. For $s\le4$ and $D\le6$ it already gives $Y_n>\exp(n/55)$ since $DE_s\le24$. None of the individual strides has to be bounded or close to a power of three.

There is a density conclusion for the entire word. Let $M$ be the least common multiple of the orders of all residual roots. The local estimate gives $M\ge\lambda/H$. Every stride $q$ supporting even one dependent progression on at most $s$ sites has $M\mid qE_s$. Thus all such strides are multiples of a single $k=M/\gcd(M,E_s)\ge\lambda/(H E_s)$. For every $Q\ge1$, the number of them through $Q$ is bounded by

~~~math
           \lfloor Q/k\rfloor\le (E_s/\lambda)(1+o(1))gQ
                     \qquad(g\to0).
~~~

The error is uniform in $Q$ and in the starting sites of the progressions. In particular, if strictly more than one seventh of the strides in any initial range support a dependent progression on at most four sites, then $Y_n>\exp(n/55)$. Indeed $E_4=4$ and such a density gives $k\le6$, forcing $M\le24$ under the slow alternative.

The same conclusion of independence holds at **growing lengths** on almost all strides up to macroscopic scales. Fix $0<\epsilon<1$ and let $g\to0$. For every integer $s$ with

~~~math
            2\le s\le\frac{2(1-\epsilon)}{\ln3}\ln(1/g)
~~~

and every $Q\ge1$, at most $O_\epsilon(g^{\epsilon/2}Q)$ strides $q\le Q$ support a dependent progression of at most $s$ sites. Indeed the least common multiple of the orders of $\gamma^q$ is exactly $M/\gcd(M,q)$, by taking the maximum valuation at each prime dividing $M$. On a bad stride the reciprocal Frobenius orbits of these powers have total size at most $s-1$. The earlier common-multiple bound gives $M/\gcd(M,q)\le B_s=2e^{1/2}3^{(s-1)/2}$. Grouping by the divisor $l=M/\gcd(M,q)$ bounds the number of bad strides by

~~~math
       \sum_{\substack{l\mid M\\ l\le B_s}}\left\lfloor Ql/M\right\rfloor
                \le \frac{QB_s\,\tau(M)}M ,
~~~

where $\tau$ counts positive divisors. For any fixed $u>0$ one has $\tau(M)\ll_u M^u$: for primes $r\ge2^{1/u}$ use $a+1\le2^a\le r^{ua}$, and for each smaller prime take the finite supremum of $(a+1)r^{-ua}$ over $a\ge0$. Now $M\ge\lambda/H\gg1/g$, $B_s\ll g^{-(1-\epsilon)}$ and $u=\epsilon/2$ gives the claim.

For example take $Q=\lfloor(n-1)/(s-1)\rfloor$. On all but this fraction of strides, **every** length-$`s`$ progression has jointly uniform symbols for $y$ drawn uniformly from $C_3^\perp$, by linear duality. This includes progressions spanning a fixed fraction of the original word, by restricting to $Q/2\le q\le Q$ when $Q\to\infty$. For $s\to\infty$, representing the symbols by $-1,0,1$ and dividing their sum by $\sqrt{2s/3}$ gives a standard Gaussian limit there by the ordinary independent central limit theorem.

## Syndromes on three sites with long gaps

Suppose a member of $C_3$ is supported on $a,a+u,a+v$, with $0<u<v$ and respective coefficients $`A_0,B_0,C_0\in\{1,-1\}`$. Every residual root $\gamma$ of $P$ is nonzero, and its inverse is also a root. Hence both $A_0+B_0\gamma^u+C_0\gamma^v$ and $C_0+B_0\gamma^{v-u}+A_0\gamma^v$ vanish. Multiply the latter by $A_0/C_0$ and subtract. Since $A_0^2=C_0^2=1$, this gives

~~~math
                    \gamma^{v-2u}=C_0/A_0 .
~~~

For $v\ne 2u$, all residual roots raised to the absolute difference of the gaps therefore equal one fixed sign. For $v=2u$ it forces $A_0=C_0$, and then $\gamma^u$ is one fixed sign because $Z^2\pm Z+1$ is a square over $\mathbb F_3$. A two-term member likewise sends all roots to one sign at the separation of its sites. Thus each word supplies an exponent and sign, or excludes the slow alternative outright. By Bézout, the greatest common divisor $D$ of any nonempty collection of these positive exponents also sends all roots to one sign. This gives $H\ge\lambda/D$. In particular $D\le25$ implies $Y_n>\exp(n/55)$ since $\lambda/25>3/160$, using $\ln3>1.09$ and $\ln12<2.5$. Individual gaps, and even individual differences of gaps, may grow without bound in this test. For growing $D$ this gives a quantitative bound at the original multiplier. Uniformly as $D\to\infty$ and $p\to\infty$, one has $g\ge\lambda/D-O(e^{-c' D})$ for some absolute $c'>0$. Indeed, on the only inputs needing a proof, $g<\lambda/D$, so the sharper inverse estimate yields $\lambda/D\le H\le g+O(e^{-c/g})\le g+O(e^{-c D/\lambda})$.

A dense ordinary equality can also supply a ternary certificate when its integer difference has a short multiple. For example, take $N=3^k$ with $N+1\le30n$. At every eligible prime,

~~~math
        1+x^N=\sum_{j=1}^{N-1} x^j \pmod p
              \quad\Longrightarrow\quad Y_n>\exp(n/55).
~~~

Indeed, multiplying the difference by $T-1$ gives $F=T^{N+1}-2T^N+2T-1$, of coefficient one-norm at most six. Under the slow alternative above, a nonzero resultant would have log absolute value at most $(\ln6)(\ln p)/12+30n(3/160)<\ln p$, since $n\ge256$ gives $(\ln p)/n>11/16$. Thus $P\mid F$. But $\bar F=(T+1)(T-1)^N$ in characteristic three. All residual roots square to one, giving $H\ge\lambda/2$. This example allows an unbounded number of occupied sites in the original ordinary equality.

## A Gaussian test in the binary dual code

Take $y$ uniform on $C_2^\perp$ for the usual dot product and let $\xi_i=(-1)^{y_i}$. On any interval $I$ of length $w$ write $Z_I=w^{-1/2}\sum_{i\in I}\xi_i$. Along $g\to0$, use the mark from the lifting section. Whenever $wH/d\to0$, every fixed number $s$ of distinct coordinates of $y$ on $I$ are jointly uniform, eventually and simultaneously for every such interval. Indeed a failure produces a nonzero member of $C_2$ with support size at most $s$ and span $L<w$, by finite-vector-space duality. This member is divisible by $\bar P$. After removing its initial monomial, the sparse residue theorem gives $LH/d\ge c_{2,s,1}>0$, a contradiction. [Sparse residue bound, (1)](a-sparse-residue-polynomial-of-bounded-span-forces-ordinary-binary-growth.md)

In particular, as $w\to\infty$ the laws of $Z_I$ tend to the standard normal, uniformly in the choice of interval. For a fixed moment order $s$, the moment is eventually **exactly** that of $w$ independent fair signs normalized by $\sqrt w$, since its expansion uses at most $s$ coordinates. Odd moments vanish. For order $2j$ the terms pairing distinct indices give $(2j-1)!!+O_j(1/w)$ and other surviving terms use at most $j-1$ indices. These are the moments of the standard normal in the limit, which determine its law. Bounded second moments give tightness and the higher even moments give uniform integrability. Uniformity follows by taking an arbitrary sequence of intervals.

The window condition can be tested without factoring a collision. Fix $0<\delta\le\ln2$ and $K>0$. Suppose some $m\le n$ has $Y_m\ge e^{\delta m}$. Reduction maps native binary sums onto the prime-field sums, and the native box bound gives $\ln Y_m\le mH+d\ln(6m)$. Thus along $g\to0$ one has $d\ge \delta m/(2\ln(6m))$. For **all** intervals of lengths

~~~math
                   1\le w\le\min\!\left(n,\frac{Km}{\sqrt g\,\ln(6m)}\right)
~~~

one has $wH/d=O_{K,\delta}(\sqrt g)$. At any fixed order, moments on these windows must eventually agree exactly with the finite independent-sign moments. For example, fix $s,\delta,K$. If any eligible window as above has a different $`s`$th moment from the independent-sign moment at its own width, then $Y_n\ge e^{cn}$ for a constant $c=c(s,\delta,K)>0$ at every sufficiently large prime. The same positive-growth conclusion holds for any fixed positive discrepancy in the cumulative distribution from the Gaussian at widths tending to infinity (with a sufficiently large minimum width depending on the discrepancy). [Native box upper bound](the-ordinary-growth-rate-and-cubic-valuation-from-one-short-binary-collision.md#the-marked-factor-and-the-protected-widths)

## What the rank of the ternary quotient can force

There is a finite-field model showing why a dimension count alone cannot force a short dependence on a Frobenius progression. In the additive group of $\mathbb F_{3^{2h}}$, take $\gamma$ of order $3^h+1$ and $n=(2h)^2$. Its degree is $2h$, since every proper divisor of $2h$ is at most $h$ and $3^j-1<3^h+1$ for $j\le h$. Its minimal polynomial is reciprocal since $\gamma^{3^h}=\gamma^{-1}$. The number of ordinary binary endpoints is at most $3^{2h}=\exp(o(n))$. Even when the ternary code includes **all** actual signed collision differences, evaluation at $\gamma$ factors through its quotient. Every progression of at most $2h$ sites of stride $3^k$ has independent images because $\gamma^{3^k}$ has degree $2h$. Its collision quotient itself has dimension at most $2h\log_2 3$, since binary sums of any independent syndrome columns are distinct and equal endpoints have equal syndromes. The evaluation quotient has dimension exactly $2h$. One can also embed this example in the additive group $G$ of $\mathbb F_{3^{2h^2}}$ and take the natural width $n=\lceil\log_2|G|\rceil$. The same conclusions hold, with $3^h+1>n$ for large $h$.

The prime cyclic group itself allows an obstruction if a small number of transitions fail the geometric recurrence. Put $d=2h$, $n=d^2$ and take a prime $2^{n-1}<p<2^n$. Choose an integer $2n<B\le 2n+2n^2$ of order at least $n$ modulo $p$. For large $n$ these candidates are distinct nonzero residues and fewer than $n^2$ residues solve any of $X^k=1$ for $1\le k<n$. Represent field elements in the power basis $1,\gamma,\ldots,\gamma^{d-1}$ by polynomials $E(T)$ of degree below $d$ with coefficients in $`\{0,1,2\}`$. Put $w=\lfloor n/(\ln n)^2\rfloor$. For each block starting at $j=bw$, choose the representative $E_b$ of $\gamma^{bw}$. Set

~~~math
          a_{bw+t}= B^t E_b(B)\pmod p,\qquad 0\le t\lt w,\quad bw+t\lt n .
~~~

Every transition inside a block satisfies $a_{j+1}=Ba_j$ in $C_p$. The number of exceptional transitions is $O((\ln n)^2)$. Each raw subset sum is the value at $B$ of a polynomial with fewer than $w+d$ digit positions and coefficients at most $2n<B$. Thus all values are less than $B^{w+d}=\exp(O(n/\ln n+\sqrt n\ln n))<p$. Equality modulo $p$ forces equality of all digit sums, hence equality on substituting $\gamma$ for $T$ over $\mathbb F_3$. Each individual digit polynomial then evaluates to $\gamma^{bw+t}$. The directions in $C_p$ are therefore nonzero and distinct, as $\mathop{\mathrm{ord}}(\gamma)>n$, and each generates the group.

There are at most $B^{w+d}=\exp(o(n))$ ordinary endpoints at the natural prime width. The observed ternary quotient again maps onto the evaluation quotient, so every Frobenius progression of at most $d$ sites has independent images. Any ternary triple certificate with nonzero imbalance gcd $D$ would give $\gamma^{2D}=1$, thus $D\ge(3^h+1)/2$. Consequently, primeness, distinctness and a common high-order multiplier on all but $O((\ln n)^2)$ transitions still do not force either certificate from small growth. For a single unbroken geometric progression the converse remains open.
