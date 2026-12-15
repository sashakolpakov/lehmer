# The half threshold for two-block overlap in a prime cycle

Put $n=\lceil\log_2p\rceil$ and let the integer width $m=m(p)$ satisfy $m^2/n\to c$ for some fixed $0<c<\infty$. At each $x$ of multiplicative order at least $n$ in $\mathbb F_p^\times$, let $A$ be the subset sums of $1,x,\ldots,x^{m-1}$. Set $J=2^m$, $S=(J-1)A$ and $D=S-S$, using repeated addition in $(J-1)A$ and scalar multiplication in $JS,JD$. Consider the two exponents

~~~math
  E_R=\liminf_{p\to\infty}\min_x \frac1m\ln\frac{|S|^2}{|S+JS|},
  \qquad E_I=\liminf_{p\to\infty}\min_x \frac1m\ln|D\cap JD|.
~~~

Write $`H_*`$ for the infimum of log Mahler measure of nontorsion algebraic units and let $\tau=1.176280818\ldots$ be Lehmer's degree-ten Salem number. If $0<c\le1/2$ both exponents are zero. If $c>1/2$ and $b_c=1-1/(2c)$, then

~~~math
            \min(H_*,b_c\ln 2)\le E_R\le E_I\le H_* .                  \tag{1}
~~~

In particular, at **every single fixed $c>1/2$**, either exponent is positive if and only if $`H_*>0`$. Both are exactly $`H_*`$ for $c\ge1/[2(1-\log_2\tau)]$, about $0.653$. In the intermediate range the following additional upper bounds hold:

~~~math
        E_R\le b_c\ln3,\qquad E_I\le b_c\ln5
                         \qquad(1/2\lt c<1).                               \tag{2}
~~~

Thus if $`H_*>0`$, close enough to $1/2$ the lower bound for both is $b_c\ln2$. The upper bounds use different constants and do not identify the two exponents in this range. Every assertion also holds when all primes are restricted in advance to any density-one set. The estimates leave the unrestricted positivity question open.

## The slopes of the relation lattice at a single width

Let $L=\ln p$ and $a=\ln J=m\ln2$. Let $\Lambda\subset\mathbb Z^m$ be the coefficient lattice vanishing at $x$ modulo $p$. Denote its Euclidean stable-filtration slopes with multiplicity by $\mu_1,\ldots,\mu_m$. They are nonnegative and sum to $L$. For $s>0$ put

~~~math
                B(s)=\sum_{i=1}^m\min(s,\mu_i).
~~~

For an integer cap parameter $K=e^s\ge2$, the word support with digits from zero to $K-1$ satisfies, uniformly,

~~~math
        B(s)-O(m)\le\ln|(K-1)A|\le B(s)+\tfrac12m\ln2 .                \tag{3}
~~~

Indeed let $V$ be the rational span through the last slope at most $s$, let $U=\Lambda\cap V$, and $k=m-\dim V$. Thus $B(s)=\ln\det U+ks$. For the lower bound each fiber of the $K$-digit cube has at most $e^{\pi m}\rho_K(\Lambda)$ words, by subtracting one word. Decompose the Gaussian according to the projection onto $V^\perp$, and use Poisson summation on $U$. Both $`K U^*`$ and $(\pi\Lambda)/K$ are weakly stable. Their Gaussian masses at parameter one are at most $(1-e^{-1/(2e)})^{-\mathrm{rank}}$, so $\rho_K(\Lambda)\le e^{O(m)}K^{m-k}/\det U$. Divide the number $K^m$ of words by the fiber bound. [Gaussian fiber bound with the constants](the-cyclic-overlap-at-square-root-width.md#an-additive-constant-in-the-width) · [Reverse Minkowski estimate, equation (4.6)](https://arxiv.org/pdf/2610.29238#page=20)

For the upper bound if $k=0$, then $B(s)=L$. Otherwise $U=V\cap\mathbb Z^m$, since a proper inclusion would have index $p$ and $\det U\ge p$, while $\det\pi\Lambda>1$ and $\det\Lambda=p$. The projected integer lattice $\pi\mathbb Z^m$ therefore has determinant $1/\det U$, and every projection determines a unique residue. The projected unit cube is a zonotope containing a measurable fundamental region and having $k$-volume at most $\sqrt{\binom mk}$ by its maximal-minor formula and Cauchy–Binet. Translating this region about the projected words bounds their count by $K^k\sqrt{\binom mk}\det U$. [Projection and volume of the digit cube](overlap-between-two-adjacent-blocks-of-binary-digit-places.md#how-fast-the-occupied-fraction-falls-at-smaller-digit-caps)

Write $R=|S|^2/|S+JS|$, and assume $R\le\tau^m$: otherwise the desired lower bound is immediate. Since $S+JS=(J^2-1)A$, (3) gives

~~~math
  \sum_i\big[2\min(a,\mu_i)-\min(2a,\mu_i)\big]\le O(m).              \tag{4}
~~~

The summands are nonnegative. Each is at least $w=m^{2/3}$ if $w<\mu_i\le2a-w$, eventually. At most $O(m/w)$ slopes lie in this interval. There are at most $L/(2a-w)$ above it. The low space through the last slope at most $w$ consequently has codimension

~~~math
                 k\le \frac{L}{2a-w}+O(m/w)
                    \le \frac{n}{2m}+o(m).                             \tag{5}
~~~

For $c>1/2$ its dimension $m-k$ is positive for large primes. Its low lattice has maximum slope at most $w$, so the dual minimum in its span is at least $e^{-w}$. Euclidean transference gives $m-k$ independent integral relations $U_i$ in this space of norm at most $me^w$. The estimate follows for instance from the bound on the last successive minimum times the first dual minimum. [Banaszczyk's Euclidean transference inequalities](https://eprint.iacr.org/2018/188.pdf#page=8)

## All the short relations share a factor at the mark

Choose one nonzero relation $f$ from this family, of degree $l<m$. For large $p$ it cannot be constant because its norm is less than $p$. In width $m+l$ take $f,Xf,\ldots,X^{m-1}f$, together with a selection of $X^jU_i$ for $0\le j<l$ whose residues modulo $f$ form a basis of the ideal generated by the $U_i$ in $\mathbb Q[X]/(f)$. This choice is possible because the first $l$ powers span the quotient ring. The resulting independent vectors span a space containing the primitive gcd $G$ of all the relations: the first shifts give the entire kernel of reduction modulo $f$ in this width, and the gcd belongs to the ideal modulo $f$ by Bézout's identity.

Every selected vector vanishes at $x$ and has norm at most $me^w$. Their lattice has covolume at most $(me^w)^{2m}=\exp(o(m^2))<p$. If $G(x)\ne0$ modulo $p$, evaluation on the saturated integral lattice in the same span would be surjective, with kernel of index $p$. Since an integral lattice has Euclidean covolume at least one, the selected vectors would have covolume at least $p$. Thus $G(x)=0$. Some primitive irreducible factor $P$ vanishing at $x$ divides every $U_i$. Writing $d=\deg P$ and $H=\ln M(P)$ yields

~~~math
       d\le k\le n/(2m)+o(m),\qquad H\le w+\ln m=o(m).                 \tag{6}
~~~

The degree bound follows from the dimension $m-k$ of the independent relations among width-$`m`$ multiples of $P$. Jensen gives $`M(P)\le M(f)\le\|f\|_2`$. A cyclotomic factor would have conductor $r\ge n$ and $d=\varphi(r)\ge\sqrt{n/2}$, whereas (6) gives $d\le (1/(2\sqrt c)+o(1))\sqrt n<\sqrt{n/2}$. Also $P(0)\ne0$. The small norm in (6) gives $`\|P\|_1\le 2^dM(P)=o(J)`$ for any fixed $c>1/2$. [Determinant argument for a marked common divisor](lifting-every-binary-collision-at-one-residue-without-increasing-the-width.md#a-common-divisor-of-every-short-relation)

## Volume when the two endpoint bases overlap

Let $V_P$ be the volume of the projected unit $m$-cube in units of the native quotient lattice for $P$. Equivalently it is the sum of absolute maximal minors of the matrix of the $m-d$ shifts of $P$. If $m\ge2d$, the two-basis Gram bound gives $`\ln V_P\ge mH_*`$: for a unit one has $V_P\ge2^{d/2}M(P)^{m-2d}$, and for a nonunit $V_P\ge M(P)^{m-d}\ge 2^{m-d}$. [Proof for units and nonunits](the-cyclic-overlap-at-square-root-width.md#the-native-volume-and-reduction-modulo-the-prime)

If $d<m<2d$ put $s=m-d$. Consider the zonotope in $\mathbb R^s$ generated by the rows of the $s$-shift matrix. Its ordinary volume is $V_P$ by the same minor sum. The first $s$ rows form a triangular matrix with diagonal the constant coefficient $a_0$ of $P$. The last $s$ rows are disjoint from them and form a triangular matrix with diagonal the leading coefficient $a_d$. The Minkowski sum of the two row parallelepipeds has volume at least $(|a_0|+|a_d|)^s$ by Brunn–Minkowski. Hence $\ln V_P\ge(m-d)\ln2$ in this range, even for nonmonic $P$.

For clarity, let $E=|a_d|^{m-1}\prod_i\sum_{r<m}|\alpha_i|^r\le m^dM(P)^{m-1}$, where the $\alpha_i$ are the conjugates. If $(J-1)^d E<p$, all smaller-cap values lift exactly by the resultant bound. Native endpoint counts at cap $`q>\|P\|_1+2`$ lie between $`(q-\|P\|_1-2)^d V_P`$ and $(q+1)^d V_P$, by rounding a real cofactor and comparing projected fundamental regions. Thus $\ln R\ge\ln V_P-o(m)$. In the other case a fiber has at most $3^dJ^d E/p$ native points by norm separation in the conjugate box, giving $\ln R\ge L-2dH-O(d\ln m)-o(m)$. Now (6) makes this $L-o(m^2)$, so this case exceeds $mh_0$ eventually, where $h_0=\ln\tau$. Applying (6) in the exact case proves the lower bound in (1). A largest fiber embeds after translation in $D\cap JD$, giving $E_I\ge E_R$. Each fixed unit of measure below two gives $E_I\le\ln M$ along its completely split primes, since every congruence $u=Jv$ with $u,v\in D$ lifts when $m=o(n)$. Taking the infimum finishes (1). [Native count, resultant packing and split-prime upper bound](the-cyclic-overlap-at-square-root-width.md#the-native-volume-and-reduction-modulo-the-prime)

## Primes with a prescribed radical of two

For $1/2\le c<1$ fix $\delta>0$ small enough that $1<2c(1+\delta)<2$. Let $d=3^k\to\infty$ and take primes $p\equiv2\pmod3$ in the dyadic intervals $[X,2X]$ with $X=2^{4c(1+\delta)^2d^2}$. The prime number theorem for this fixed progression gives a positive proportion of the primes in each of these dyads, also after discarding any density-zero set of primes. Then $n\sim4c(1+\delta)^2d^2$, $m/d\to2c(1+\delta)$ and $2dm/n\to1/(1+\delta)<1$. [Prime number theorem in arithmetic progressions](https://kskedlaya.org/ant/chap-primes-in-ap.html)

There is a unique $x$ with $x^d=2$ in $\mathbb F_p$. Exponentiation by $d$ is an automorphism, so $\mathrm{ord}_p(x)=\mathrm{ord}_p(2)\ge n$ because $0<2^r-1<p$ for $r<n$. At a native root of the Eisenstein polynomial $X^d-2$, powers in positions $d,\ldots,m-1$ equal twice the respective powers in positions $0,\ldots,m-d-1$. With digits through cap $q\ge1$ the endpoints in the integral power basis thus form a rectangular box with $3q+1$ possible coordinates in each of the first $m-d$ positions and $q+1$ in the other $2d-m$. These counts also hold modulo $p$ at both $q=J-1$ and $q=J^2-1$. Indeed a nonzero native difference there has norm at most $(O(J^2)m)^d 2^m<p$ eventually, since $2dm/n<1$ by a fixed margin. The same bound covers differences of signed two-place words for the centered intersection.

Consequently the ratio $R$ on these marks is exactly

~~~math
             \left(\frac{(3J-2)^2}{3J^2-2}\right)^{m-d},
             \qquad |D\cap JD|=5^{m-d}\quad (J\ge4).
~~~

For the second identity the centered short coordinate ranges from $-(J-1)$ to $J-1$, so only zero is divisible by $J$ there. Each long coordinate ranges from $-3(J-1)$ to $3(J-1)$, yielding five allowed multiples of $J$, and each quotient lies in the long coordinate interval. Exact lifting justifies computing the intersection in the native basis. Letting $k\to\infty$ and then $\delta\downarrow0$ proves (2) and gives both exponents zero at $c=1/2$.

The ordinary binary sums have maximal exponential growth on these same radical marks. A signed binary difference of positive width cannot vanish at a native root of $X^d-2$: after stripping its initial zero coefficients the constant term is $1$ or $-1$, whereas every integer multiple of $X^d-2$ has even constant term. For any $k$ satisfying $k^d2^{k-1}<p$, the nonzero resultant bound therefore makes all $2^k$ binary words of width $k$ distinct at $x$. Take $k=\lfloor n-d\log_2 n-2\rfloor$. As $d=O(\sqrt n)$ this gives $k=n-o(n)$, so the number of ordinary binary sums at the full width $n$ has logarithm divided by $n$ tending to $\ln2$. This also holds in the critical construction at $c=1/2$ where the two-block exponents can tend to zero.

For $0<c<1/2$ the count is even simpler: at a large prime at most $m(2J^2)^m$ marks are roots of nonzero differences of two full two-place words. Their coefficients have magnitude below $p$. Removing these and the fewer than $n^2$ marks of order below $n$ leaves an eligible mark since $2m^2/n\to2c<1$. It has $R=|D\cap JD|=1$ by injectivity of the two-place words. This proves the remaining assertion.

## Unconditional growth within the critical width

Choose the specific width $m=\lceil\sqrt{n/2}+n^{1/3}\rceil$. Both exponents normalized by $m$ vanish, but the following bounds hold with no assumption on the infimum of Mahler measure:

~~~math
  2\ln2\ \le\ \liminf_{p\to\infty}\min_x \frac{\ln R}{n^{1/3}}
                  \ \le\ 2\ln3,\qquad
  2\ln2\ \le\ \liminf_{p\to\infty}\min_x
                       \frac{\ln|D\cap JD|}{n^{1/3}}\ \le\ 2\ln5 .
~~~

Write $r=m-n/(2m)=2n^{1/3}+o(n^{1/3})$. Reapply (4) at $w=\sqrt m$. At most $O(\sqrt m)$ slopes lie between $w$ and $2a-w$, and $L/(2a-w)=n/(2m)+O(\sqrt m)$. The common-factor argument therefore gives

~~~math
       d\le n/(2m)+O(\sqrt m),\qquad H\le\sqrt m+\ln m .
~~~

In particular $m-d\ge r-O(\sqrt m)$. Moreover $n/(2m)=\sqrt{n/2}-n^{1/3}+o(n^{1/3})$, so $d<\sqrt{n/2}$ and the cyclotomic exclusion still applies. The coefficient ratio $`\|P\|_1/J\le\exp(H-(m-d)\ln2)`$ decays exponentially in $r$. Thus in the exact lifting case $\ln R\ge\ln V_P-o(1)$; the other case gives $\ln R\ge L-o(m^2)$. If $d>m/2$ the endpoint parallelepipeds give $\ln V_P\ge(r-O(\sqrt m))\ln2$. When $d\le m/2$ the unit Gram estimate gives $\ln V_P\ge m\min(H,(\ln2)/4)$. Voutier gives $H>2/(\ln(3d))^3$ for nontorsion algebraic numbers of degree at least two. Hence this lower bound divided by $n^{1/3}$ tends to infinity uniformly, since $m/(n^{1/3}(\ln(3m))^3)\to\infty$. A nonunit in this range already gives $\ln V_P\ge(m/2)\ln2$. Together these estimates prove both lower bounds uniformly. [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)

For the upper bounds take $d=3^k$, $u=(2d^2)^{1/3}$, and put $X=2^{2(d+(1+\delta)u)^2}$ for any fixed $\delta>0$. In the same prime dyads $[X,2X]$ with $p\equiv2\pmod3$ one has $n^{1/3}\sim u$, $m-d=(2+\delta)u+o(u)$ and $n-2dm=2\delta du+o(du)$. This last margin dominates $d\ln m+m$, so the norm bound still lifts both digit boxes at the radical of two. Their exact ratio and intersection give upper constants $(2+\delta)\ln3$ and $(2+\delta)\ln5$. Let $\delta\downarrow0$. These dyads also give the indicated upper bounds inside any prescribed density-one set of primes.
