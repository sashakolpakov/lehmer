# Every small Salem number has a shift-one seed with two prescribed initial coefficients

Let $S$ be the monic minimal polynomial of a Salem number $\lambda$ and suppose $0<\lambda+\lambda^{-1}-2<1$. For **every sufficiently large prescribed integer $q$**, there is a monic irreducible Pisot polynomial $P$ satisfying

~~~math
 P(0)=-q,\qquad zP-P^*=(z-1)S,\qquad
 -P/P^*=q+(q^2+4q+2)z+O(z^2).
~~~

The threshold on $q$ may depend on $S$. The cyclotomic factor on the right is always the single factor $z-1$. In particular, a uniform gap above one on this specified class is equivalent to a uniform gap for all Salem numbers. The prescribed-norm construction in the repository uses different padding. Here the extra linear coefficient amounts to prescribing a second integral trace at the same time. [Earlier prescribed-norm construction](../../research/lehmer-mahler-measure/prescribed-pisot-association-levels-from-compact-traces.md) · [Boyd's association theorem and the signed-measure construction](../../research/lehmer-mahler-measure/pisot-association-level-and-the-integral-trace-interlacer.md)

## Prescribing both traces

Put $t=\lambda+\lambda^{-1}$ and let $t_1,\ldots,t_d=t$ be its conjugates. Here $d\ge2$, the first $d-1$ traces lie in $(-2,2)$, and $S$ has degree $2d$. Set $w_i=2-t_i$ and $\eta=t-2$. The $w_i$ are positive at the compact embeddings and $w_d=-\eta$. The nonzero integer norm of $2-t$ shows that $\eta\prod_{i<d}w_i\ge1$. Since $\eta<1$, some compact $w_i>1>\eta$.

Let $L$ be the trace dual of $\mathbb Z[t]$ in the totally real field $\mathbb Q(t)$. The map

~~~math
 L\longrightarrow\mathbb Z^2,\qquad
 v\longmapsto\bigl(\mathrm{Tr}(v),\mathrm{Tr}((2-t)v)\bigr)
~~~

is onto. Indeed $1,2-t,t^2,\ldots,t^{d-1}$ form an integral basis of the order, so its dual basis realizes the two coordinate functionals independently. The kernel is a full lattice in the real subspace on which both traces vanish.

Choose a strictly positive real vector $y$ with $\sum_i y_i=1$, $\sum_i w_i y_i=0$ and $\sum_i y_i/w_i<0$. To do so, first give positive mass just to a compact place with $w_i>\eta$ and to the exterior place, taking $y_d=w_i y_i/\eta$. The reciprocal-weight sum is then $y_i(1/w_i-w_i/\eta^2)<0$. Add sufficiently small positive compact masses at all the remaining places, restore the second equality by adjusting $y_d$, and normalize.

Take any fixed real $z_0$ with coordinate sum zero and $w$-weighted sum one. For each integer $K$, the point $Ky+z_0$ lies in the real fiber $(K,1)$. That fiber contains a translate of the kernel lattice. A bounded fundamental parallelepiped gives a lattice point $v\in L$ in the fiber whose embedding vector differs from $Ky+z_0$ by a bounded vector independently of $K$. This also works in degree two, where the real fiber is a single point. For every sufficiently large $K$ we therefore have

~~~math
 v_i>0,\quad \sum_i v_i=K,\quad \sum_i w_iv_i=1,
 \quad \sum_i v_i/w_i<0 .
~~~

## A Pisot polynomial with one fixed cyclotomic factor

Let $D=(z-1)S$. At the two roots over each $t_i$ assign equal weights $v_i/w_i$ to the roots. At the remaining root $1$ assign weight $1-2\sum_i v_i/w_i$. Write these weights as $a_\zeta$. They sum to one, agree on inverse pairs, are strictly positive at all circle roots, and are negative at $\lambda,\lambda^{-1}$. Form

~~~math
 W(z)=\sum_{D(\zeta)=0}a_\zeta\frac{\zeta+z}{\zeta-z}
     =1+2\sum_{j\ge1}m_j z^j,\qquad m_0=1 .
~~~

For $C_j(u)$ defined by $C_j(z+z^{-1})=z^j+z^{-j}$ we have

~~~math
 m_j=1+\mathrm{Tr}\!\left(v\frac{C_j(t)-2}{2-t}\right)\in\mathbb Z
 \qquad(j\ge1).
~~~

Indeed $C_j(2)=2$ and the quotient is in $\mathbb Z[t]$. In particular $m_1=1-K$. Since $C_2(t)=t^2-2$, the second moment is $m_2=1-\mathrm{Tr}((t+2)v)=2-4K$. Thus for the integer second differences $b_j=2m_j-m_{j-1}-m_{j+1}$, with $m_{-j}=m_j$, we have $b_0=2K$ and $b_1=2K-1$. In trace language the positive measure with weights $v_i$ has mass $K$, first trace moment $\sum_i t_iv_i=2K-1$, and $b_0-b_1=1$.

Define

~~~math
 P(z)=\frac{D(z)(1-W(z))}{2z}.
~~~

The poles cancel and its Taylor coefficients are integers. Since $W(\infty)=-1$, this is a monic polynomial of degree $2d$. The identities $W(1/z)=-W(z)$ and $`D^*=-D`$ give $`P^*=-D(1+W)/2`$ and $`D=zP-P^*`$. Also $P(0)=m_1=1-K$. With $q=K-1$ and $`f=-P/P^*`$ we have $(1+zf)^{-1}=(1+W)/2$. Its first coefficients give $f(0)=q$ and $[z]f=q^2-m_2=q^2+4q+2$.

For completeness, on the unit circle $W$ is purely imaginary away from the poles. At a circle pole $\zeta$, the cancellation gives $P(\zeta)=a_\zeta D'(\zeta)\ne0$. Thus $P$ has no circle zero. The circle map $`-zP/P^*=(1-W)/(1+W)`$ takes the value $-1$ exactly at the $2d-1$ circle poles of $W$. Its angular derivative there is $1/a_\zeta>0$, as follows by expanding the simple pole. Hence its winding number is $2d-1$. If $P$ has $e$ exterior roots counted with multiplicity, the argument principle gives winding number $2d+1-2e$, so $e=1$. At $\lambda$, we have $P(\lambda)=a_\lambda D'(\lambda)<0$, since $\lambda$ is the largest real root of the monic polynomial $D$. The exterior root of $P$ is therefore real and larger than $\lambda$. Any other monic factor over the integers would have nonzero integer constant term of absolute value less than one. This proves irreducibility and the Pisot assertion.

## A quartic at every positive norm

Take $S=z^4-z^3-z^2-z+1$. Its trace polynomial $u^2-u-3$ has one root between two and three and one between minus two and two. These trace roots are conjugate, so there is no cyclotomic factor. The single exterior root then gives irreducibility by Kronecker's theorem. Here $w_1w_2=-1$ and $w_1+w_2=3$. For each $K=q+1\ge2$ the unique solution of the two trace equations is positive at both places: $v_1=(1-Kw_2)/(w_1-w_2)$ and $v_2=(Kw_1-1)/(w_1-w_2)$ with $w_2<0<w_1$. Its reciprocal-weight sum is $-(3K-1)$. Thus the proof works at every $q\ge1$. The resulting polynomial is

~~~math
 P_q=z^4-(q+2)z^3-2(q+1)z^2-2(q+1)z-q .
~~~

Indeed $`zP_q-P_q^*=(z-1)S`$. Comparing coefficients in this identity, together with the prescribed linear coefficient of $`-P_q/P_q^*`$, determines the three intermediate coefficients uniquely.

## Binary sums in prime cyclic groups

Fix **any** integer schedule $q(p)\to\infty$ on the primes. Write $n=\lceil\log_2 p\rceil$, $a=\lfloor\log_2 n\rfloor$, and $`Y_a(x)=|\{\sum_{i<a}e_ix^i:e_i\in\{0,1\}\}|`$ in $\mathbb F_p$. Test multipliers $x$ of order at least $n$ which are roots modulo $p$ of a Salem polynomial $S$ with $1<\lambda<2$ and both additional properties below.

* $S$ divides a nonzero signed polynomial of degree below $a$ over $\mathbb Z$.
* There is a Pisot polynomial as in the first display at the prescribed $q=q(p)$, with the same $S$.

There is a fixed $c>0$ with $Y_a(x)\ge e^{ca}$ at every such mark at all sufficiently large primes **if and only if** there is a positive uniform Salem gap. In fact $\deg S<a$ by the signed witness. The resultant of $S$ with any signed difference $F$ of degree below $a$ has absolute value at most $a^{\deg S}\lambda^{a-1}<p$ for large $p$. Thus $F(x)=0$ exactly when $F(\lambda)=0$, and the two binary support sizes are identical. For $1<\lambda<2$, consecutive sorted real binary sums are at most one apart by induction, so their number is at least $\lambda^a$. This proves one implication. [Real lower bound and resultant comparison](the-degree-generating-polynomial-for-pisot-shifts-at-least-three.md#consequence-for-sums-of-subsets)

Conversely, fix any Salem number $1<\lambda<2$. The algebraic norm gives spacing at least $(1-\lambda^{-1})a^{-(\deg S-2)}$ between distinct real binary sums, using the inverse conjugate and the unit-circle conjugates. All these sums lie in an interval of length less than $\lambda^a/(\lambda-1)$. Thus their count has logarithm $a\log\lambda+O_\lambda(\log a)$, and some distinct binary words collide for every sufficiently large $a$. Take arbitrarily large completely split primes of $S$. For a residue root of order $r$ we have $p\le|\mathrm{Res}(S,z^r-1)|\le2^{\deg S}\lambda^r$; as $\lambda<2$, this gives $r\ge n$ eventually. The native collision supplies the signed witness, while the prescribed-norm theorem supplies the required representation for every large $q(p)$. A sequence of Salem numbers tending to one therefore contradicts every proposed $c>0$. Whether this uniform Salem gap holds remains open. [Splitting-prime transfer](the-only-coefficient-prefix-that-can-close-the-shift-two-gap.md#what-the-prefix-decides-for-binary-sums-in-a-prime-cycle)
