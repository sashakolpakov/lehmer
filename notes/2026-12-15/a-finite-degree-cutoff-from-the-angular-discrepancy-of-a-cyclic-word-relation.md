# A finite degree cutoff from the angular discrepancy of a cyclic word relation

Let $p$ be prime, $y\in\mathbb F_p^\times$, and $Y_n(y)$ the number of distinct subset sums of $1,y,\ldots,y^{n-1}$. Fix a width $a$. Form the gcd $G$ over the rationals of the nonzero signed differences of pairs of binary words with the same sum at width $a$. An initial power of the variable can be removed. If there are no such pairs then $Y_n(y)=2^n$ for $1\le n\le a$.

Here is a test giving a common positive exponential rate on a class of collision partitions. Fix an integer $V\ge1$, a real $0<\eta\le1$, and $C\ge1$. Define

~~~math
 A=1000\,V\,(1+\log(1/\eta))/\eta^2,\qquad
 D=4A\log(4A),\qquad k=4\lceil D\rceil.
~~~

Take any monic reciprocal noncyclotomic irreducible factor $P$ of $G$, a root $x$, and any integer $j\ge1$ for which $e=[\mathbb Q(x):\mathbb Q(x^j)]$ satisfies $j/e\le C$. Write $d=[\mathbb Q(x^j):\mathbb Q]$. Suppose that for some union $U$ of at most $V$ circular arcs,

~~~math
 \left|\frac{\#\{g:\ g\text{ a conjugate of }x^j,\ \arg g\in U\}}d-|U|\right|\ge\eta ,
~~~

where $|U|$ is the fraction of the circumference covered. Then

~~~math
                        Y_n(y)\ge 2^{n/(Ck)}\qquad(1\le n\le a).
~~~

If $M(x^j)<1.177$, the degree $d$ is strictly below $D$. The assertion includes $j=1$ and also allows unbounded degrees for the original $x$ when powering lowers the degree. A given word partition requires checking only $j\le C\deg P$. For rational $\eta$ the arc test is finite as well. To maximize positive discrepancy one may shrink each occupied arc to the first and last conjugate arguments it contains. A deficit is an excess for the complement. Singleton arcs and choices of open or closed endpoints cover atoms and ties. This leaves finitely many blocks in the cyclic ordering. Their total lengths can be compared to a rational multiple of a full turn by multiplying the endpoint phase ratios, keeping track of full turns and comparing the final phase to a root of unity.

## A degree bound for a union of arcs with arbitrary endpoints

Take a reciprocal nontorsion unit of degree $d$ with minimal polynomial $Q$ and $H=\log M(Q)<\log(1.177)$. Put

~~~math
 J=2+\log\left(d e^{2H}/|\mathrm{disc}(Q)|^{1/d}\right),\qquad
 2\le J<3+\log d .
~~~

Fold each conjugate into the closed disk by sending an exterior $g$ to $1/\bar g$ and leaving every other root in place. The points $z_i=r_i e^{i\theta_i}$ have the original angles. With $s_l=\sum_i z_i^l$ the discriminant estimate gives $\sum_{l=1}^d |s_l|^2/l\le e_{\rm nat} dJ$, where $e_{\rm nat}=\exp(1)$. Also $r_i\ge e^{-H}>1/2$ and $\sum_i(1-r_i)\le2H<1/2$. [Proof of the discriminant estimate](separated-conjugates-in-a-prescribed-angular-interval.md#the-discriminant-bounds-a-smoothed-angular-energy)

Let $K=\lceil512V/\eta^2\rceil$ and $\epsilon=\eta/(8V)$ in radians. If $d<K$, the asserted bound $d\le A J$ already follows. Suppose $d\ge K$ and take $U$ with positive excess at least $\eta d$, using the complement if needed. Enlarge $U$ by $2\epsilon$ on each side to give $W$. Its normalized length increases by at most $2V\epsilon/\pi$. Smooth each point by its Poisson probability measure, using a point mass for $r_i=1$, followed by the Fejér probability kernel $F_K(v)=K^{-1}|\sum_{l=0}^{K-1}e^{ilv}|^2$. Write $f$ for the sum of the resulting densities relative to Haar probability.

For $0<|v|\le\pi$ the Poisson and Fejér kernels are bounded respectively by $\pi^2(1-r_i)/v^2$ and $\pi^2/(Kv^2)$, using $\sin(|v|/2)\ge |v|/\pi$. A point originally in $U$ ends in $W$ if both angular displacements are at most $\epsilon$. Summing the two tail bounds, the total mass possibly lost is at most $\pi(2H+d/K)/\epsilon$. Together with the increase in length this costs at most

~~~math
 d\frac{2V\epsilon}{\pi}+\frac{\pi(2H+d/K)}{\epsilon}
 \le \eta d\left(\frac{1}{4\pi}+\frac{12\pi}{512}\right)<\frac{\eta d}{5}.
~~~

It follows that $\int_W(f-d)\ge4\eta d/5$. The Fourier coefficients of $f$ below $K$ are the folded power sums times factors of modulus at most one, and the higher coefficients vanish. Thus

~~~math
 \left|\int_W(f-d)\right|^2
 \le4\exp(1) dJ\sum_{l=1}^{K-1} l\,|\widehat{\mathbf1_W}(l)|^2 .
~~~

To bound the sum uniformly in the endpoints, translate $W$ by $1/N$ radians. The normalized length of the symmetric difference is at most $\min(1,V/(\pi N))$. For $N\le l<2N$, the squared Fourier multiplier of the difference is $|e^{il/N}-1|^2\ge4\sin^2(1/2)>1/2$. Parseval therefore bounds the contribution of this block by $4\min(N,V)$. Summing the blocks for $N=1,2,4,\ldots<K$ gives at most $4V(3+\log_2(K/V))\le52V(1+\log(1/\eta))$. The preceding inequalities give $d\le A J$ with the stated constant. Since $J<3+\log d$ and $4A\log(4A)>A(3+\log(4A\log(4A)))$ for $A\ge1000$, monotonicity of $d/(3+\log d)$ gives $d<D$.

## Returning to the original binary words

A reciprocal nontorsion unit of degree $d<D$ has an exterior conjugate of modulus at least $2^{1/(4d)}$ by Dimitrov's theorem. Its $`k`$th power has modulus greater than two. At the geometric subsequence of positions $0,k,2k,\ldots$, the largest differing term strictly dominates all earlier differences, giving at least $2^{\lceil n/k\rceil}$ sums at every width. For $M(x^j)\ge1.177$ the large-measure estimate already gives $Y_n(x^j)\ge1.1768^n\ge 2^{n/k}$. Alternatively, the finite small-measure list can be enumerated from the coefficient bounds $|Q_i|\le 1.177\binom{d}{i}$. [Dimitrov, *The Schinzel–Zassenhaus conjecture*](https://annals.math.princeton.edu/articles/22975) · [Large-measure bound](which-degrees-can-change-the-tail-of-the-minimum-subset-sum-series.md#comparing-exponential-growth-with-an-explicit-remainder)

The elements $1,x,\ldots,x^{e-1}$ are independent over $\mathbb Q(x^j)$, and $e\le j$. Taking $e$ residue classes of positions modulo $j$ gives $Y_{tj}(x)\ge Y_t(x^j)^e$. Submultiplicativity gives the existence of $h(x)=\lim_n n^{-1}\log Y_n(x)=\inf_n n^{-1}\log Y_n(x)$. Hence $h(x)\ge(e/j)h(x^j)\ge\log(2)/(Ck)$. Finally all differences of equal words at widths up to $a$ are divisible by $P$, since they occur at width $a$ after padding. Sending a residue represented by a word to the value of that word at $x$ is a well-defined surjection of support sets. Thus $Y_n(y)\ge Y_n(x)$ for $n\le a$. This direction requires no lower bound on the prime and uses only the observed equalities.

For example, at $p=1000000007$, $y=201833947$ and width $13$, the collision gcd is $L=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$. The counts at widths $10,11,12,13$ are $1024,2044,4018,7658$. The two positive real roots alone give an excess of at least $1/5-1/12$ on the arc of angular radius $\pi/12$ about the positive real ray. To verify the gcd, enumerate words by adding the next power both modulo $p$ and modulo $L$. At every residue all represented words have the same remainder modulo $L$, so $L$ divides the gcd. The polynomial $L$ itself is a signed difference at this width, giving the reverse divisibility. For an example of powering, at $p=100000007$ and $y=43452654$ the collision gcd at width $12$ is $Q(T^2)$ for $Q=T^4-T^3-T^2-T+1$. Here $j=e=2$. The counts are $Y_{12}(y)=3600$ and $Y_6(y^2)=60$.

## The distribution still required in a potential counterexample

At the original short width $a=\lfloor\log_2\lceil\log_2 p\rceil\rfloor$ and multiplicative order at least $\lceil\log_2 p\rceil$, every collision at sufficiently large $p$ has a nontorsion algebraic lift with precisely the same labeled binary equalities. The result above therefore applies also to that lift and to every allowed power. [Exact short-width lift](../2026-12-14/the-sharp-logarithmic-weight-for-ordinary-subset-sums-in-a-prime-cycle.md)

For every reciprocal nontorsion unit of measure below $1.177$ and sufficiently large degree $d$, partition the circle into $B=\lfloor d/(\log d)^2\rfloor$ equal arcs at any offset. Form the histogram of the $d$ conjugates, with each conjugate having mass $1/d$. Its total variation distance from the uniform histogram is at most

~~~math
                 O\!\left(\sqrt{\frac{1+\log\log d}{\log d}}\right).
~~~

Indeed the distance is the excess on a union of bins, so take $V=B$ in $d\le A J$ at that excess $\eta$. If $\eta<1/\sqrt{\log d}$ the estimate already holds. Otherwise $1+\log(1/\eta)\le1+(\log\log d)/2$, and $J<3+\log d$ gives the displayed bound. The same estimate holds for any partition into $B$ arcs when the comparison histogram uses their normalized lengths.

Along a sequence of original short-width problems with normalized logarithmic support tending to zero, every reciprocal lift and every choice of powers with bounded $j/e$ must eventually have measure below $1.177$ and degree tending to infinity after powering. Otherwise the same large-measure estimate or the bounded-degree subsequence argument supplies a positive exponent. The histogram bound holds in the degree of each such power. It still permits equidistributed conjugate angles with measure tending to one. A positive exponential rate for that remaining class is open.
