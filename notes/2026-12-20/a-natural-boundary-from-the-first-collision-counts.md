# A natural boundary from the first collision counts

We give a weighted version of the [Abel series for first collisions](counting-one-band-of-ordinary-collisions-at-one-prescribed-width.md#first-collisions-and-the-abel-transform). Its mean absolute value on a circle of radius $t$ is $O(\ln(1/(1-t)))$ as $t$ approaches one. We compute the limiting distribution after division by this logarithm. Under failure of uniform growth the limiting measure charges every open arc, and analytic continuation fails through every point of the unit circle.

Consequently it would suffice to improve the logarithmic upper bound to a sublogarithmic one along a sequence of radii on **one** fixed open arc. The improvement remains open.

## The finite coefficients

Fix an integer $L\ge2$. For each $r\ge2$ put $N=2^{r^2}$ and $m=LN$. For each odd prime $p$ of bit length $N/2<n\le N$ and $x\in\mathbb F_p^\times$, let $C_m(p,x)$ be the probability of equal sums for two independent uniform subsets of $1,x,\ldots,x^{m-1}$, with positions distinguished. Use the following conditions.

* The order of $x$ is at least $n$.
* The first $r-1$ positions have all subset sums distinct. The first $r$ positions admit a collision.
* We have $N^3\le pC_m(p,x)<2N^3$.

For each such pair perform these additional finite tests.

1. Among monic integral polynomials of degree at most $r-1$ with coefficients of absolute value at most $2^r r$ and vanishing at $x$ modulo $p$, take the unique one of least degree, called $P$. Discard the pair if it does not exist or is not unique.
2. Take $s$ to be the gcd of the positive exponents with nonzero coefficient in $P$ and write $P(X)=B(X^s)$. Require $s\mid r-1$ and $B(0)=\pm1$. Require that $B$ be irreducible over $\mathbb Q$ and have no root of unity as a root.
3. Set $h=\max(4096,2^r r^2)$ and $e=\deg B$. Require that $B(X^{h!/e})$ be irreducible over $\mathbb Q$.

The degrees tested in the last step are large. This step specifies the coefficient as a finite number. The proof below will only use its effect on substitutions. Testing for roots of unity in step 2 requires only orders at most $2e^2$ by $\varphi(j)\ge\sqrt{j/2}$.

Use $w(y)=\max(0,\min(1,10y-5,10-10y))$ and put

~~~math
       V_L(r)=\sum_{p,x\ {\rm retained}}\frac{n}{p}w(n/N)\,4^{-(r-1)/s},
       \qquad
       \mathcal V_L(z)=\sum_{r\ge2} V_L(r)z^{r-1}.
~~~

In particular all the coefficients are nonnegative rationals. We will show that $V_L(r)$ is bounded.

## A sum of geometric series

For an irreducible monic nontorsion unit polynomial $B$ let $a(B)$ be the least degree of a nonzero signed multiple of $B$, meaning all coefficients are in $`\{-1,0,1\}`$. Keep only polynomials for which this exists. Define $J(B)$ by the limiting negative log collision probability per position at a root of $B$ in characteristic zero as in the [one-band formula](counting-one-band-of-ordinary-collisions-at-one-prescribed-width.md#the-formula-for-the-sum).

Let $\mathcal G$ consist of these $B$ with support gcd one such that $B(X^k)$ is irreducible for every $k\ge1$. Put

~~~math
     c_B=4^{-a(B)}w\left(\frac{LJ(B)}{\ln 2}\right),
       \qquad
     C=\sum_{B\in\mathcal G}c_B .
~~~

The number of candidates at $a(B)=a$ is at most $a3^{a+1}$ by factoring all the signed polynomials of degree $a$. Thus $C$ is bounded by an absolute constant. We claim, for $|z|<1$,

~~~math
       \boxed{\displaystyle
            \mathcal V_L(z)=E_L(z)
                 +\sum_{B\in\mathcal G} c_B
                       \frac{z^{a(B)}}{1-z^{a(B)}} ,}                 \tag{1}
~~~

where $E_L$ extends to an entire function.

At all sufficiently large $r$, the short collision supplies a monic irreducible nontorsion factor $P_0$ of a signed polynomial of degree $r-1$, with $P_0(x)=0\bmod p$. Indeed the order excludes cyclotomic factors by the totient bound. The Mahler measure of $P_0$ is at most $\sqrt r$ by Parseval and Jensen. Its sum of absolute coefficients is at most $2^{r-1}\sqrt r$ by multiplying the linear factors, so it occurs in step 1. For any candidate $Q$ in step 1 the resultant with $P_0$ is divisible by $p$. Its absolute value is at most $\exp(O(r^2))$ by Hadamard on the Sylvester matrix, strictly below $p$. Thus $P_0\mid Q$ and $P=P_0$. This computation works for every pair, without any exceptional set of primes at large $r$.

The [factorial irreducibility theorem](../2026-12-13/the-polynomial-count-at-factorial-degrees-is-nondecreasing-from-4096.md#all-further-substitutions-preserve-irreducibility) applies in step 3 because $e\le h$ and the sum of the absolute values of the coefficients of $B$ is at most $`r\,2^r r\le h`$. It shows that the single test there implies irreducibility of $B(X^k)$ for all $k\ge1$. The converse is immediate.

For any $P=B(X^s)$ irreducible, take a root $\gamma$ of $P$ and write $\beta=\gamma^s$. The elements $1,\gamma,\ldots,\gamma^{s-1}$ are independent over $\mathbb Q(\beta)$ by the ratio of degrees. Sorting the terms of a signed relation modulo $s$ therefore gives a separate relation in each class of positions. At least one of the corresponding signed polynomials is nonzero. Conversely any signed relation at $\beta$ gives one at $\gamma$ by substitution. The same splitting for ordinary collisions of length $si$ gives the $`s`$th power of the probability at $\beta$ for length $i$. Hence

~~~math
                        a(P)=s a(B),\qquad J(P)=J(B).                 \tag{2}
~~~

By the [first-collision formula (9)](counting-one-band-of-ordinary-collisions-at-one-prescribed-width.md#first-collisions-and-the-abel-transform), at the surviving roots the condition on the short length selects exactly $a(P)=r-1$ for large $r$. In particular $s\mid r-1$ is automatic. The proof of that formula bounds the total absolute errors over the individual candidate polynomials by $O_L(2^{-r^2+o(r^2)})$. It first discards roots of small total weight and then applies the prime ideal theorem to each remaining candidate separately. Thus one can restrict to the retained polynomials and multiply each contribution by $4^{-a(B)}\le1$ with the same absolute error bound. By (2) and uniqueness of the decomposition by support gcd this gives

~~~math
              V_L(r)=\sum_{\substack{B\in\mathcal G\\a(B)\mid r-1}}
                             c_B + O_L(2^{-r^2+o(r^2)}).              \tag{3}
~~~

Each divisor in the sum determines just one exponent $s=(r-1)/a(B)$ for the specified $B$. Summing (3) proves (1) and boundedness of the coefficients. Any discrepancies at finitely many small $r$ contribute a polynomial to $E_L$.

## A positive boundary measure

On the unit circle let $\sigma_a$ be the uniform probability measure on the $`a`$th roots of unity. Define the finite positive measure

~~~math
                         \mu_L=\sum_{B\in\mathcal G} c_B \sigma_{a(B)}.
~~~

For any point $\xi$ of the unit circle the radial limit exists and equals

~~~math
          \boxed{\displaystyle
           \lim_{t\uparrow1}(1-t)\mathcal V_L(t\xi)
              =\mu_L(\{\xi\})=
                  \sum_{\substack{B\in\mathcal G\\\xi^{a(B)}=1}}
                       \frac{c_B}{a(B)}.}                            \tag{4}
~~~

Indeed each summand of (1) with the factor $1-t$ is bounded in absolute value by $c_B/a(B)$, since $1-t^a\ge a(1-t)t^{a-1}$. This permits termwise limits.

There is a stronger conclusion on the whole circle. Write $\lambda$ for normalized angular measure. We have weak convergence of positive measures,

~~~math
        \boxed{\displaystyle
       \frac{|\mathcal V_L(t\xi)|}{\ln(1/(1-t))}\,d\lambda(\xi)
                     \ \longrightarrow\ \frac1\pi\,d\mu_L(\xi).}     \tag{5}
~~~

In particular the total integral is $(C/\pi+o(1))\ln(1/(1-t))$ and is unconditionally $O(\ln(1/(1-t)))$ as $t\uparrow1$ for each fixed $L\ge2$.

To see this, first use a finite sum in (1). For each $a$,

~~~math
          \frac{z^a}{1-z^a}
                =\frac1a\sum_{\omega^a=1}\frac{1}{1-\bar\omega z}-1 .
~~~

At a pole $\omega$ the coefficients of $(1-\bar\omega z)^{-1}$ add with the same sign, giving precisely the mass of the finite version of $\mu_L$ there. Choose disjoint small arcs about the finitely many poles. On each arc the contribution of the other poles and the constant term stays bounded as $t\uparrow1$, so taking the absolute value introduces a bounded error in comparison with the single singular term. Off the arcs the whole sum stays bounded.

For the singular term the elementary estimate is

~~~math
        \int_{-\pi}^{\pi}\frac{d\theta}{2\pi|1-t e^{\mathrm i\theta}|}
                      =\frac1\pi\ln\frac1{1-t}+O(1).                 \tag{6}
~~~

In fact the squared denominator is $(1-t)^2+4t\sin^2(\theta/2)$. For $t\ge1/2$ and $|\theta|\le1$ replacing the sine term by $t\theta^2$ changes the reciprocal square root by $O(|\theta|)$, by Taylor's formula. Integration gives (6), with a bounded contribution for $1<|\theta|\le\pi$. The normalized mass outside every neighborhood of the pole tends to zero. Testing against continuous functions therefore gives (5) for the finite sum.

Finally the integral of the absolute value of $z^a/(1-z^a)$ at radius $t$ equals $t^a$ times the integral in (6) at radius $t^a$, by invariance of $\lambda$ under taking powers. It is at most $O(1+\ln(1/(1-t)))$ uniformly in $a$. After normalization, omitting any collection of terms changes the integral against a test function of supremum at most one by at most a constant times the omitted sum of $c_B$. This tends to zero on taking larger finite sums. The entire function $E_L$ is bounded on the closed unit disk, so (5) follows.

The logarithm in (5) is the endpoint of a family of bounded averages. For each $0<u<1$ we have

~~~math
                    \sup_{0\lt t<1}\int |\mathcal V_L(t\xi)|^u\,
                                                 d\lambda(\xi)<\infty . \tag{7}
~~~

For the geometric terms use the exact representation

~~~math
          G(z)=\int\frac{1+\bar\omega z}{1-\bar\omega z}\,d\mu_L(\omega)
                   =C+2(\mathcal V_L(z)-E_L(z)).
~~~

If $C>0$ then $G$ takes values in the open right half-plane. The principal power satisfies $\Re(G^u)\ge\cos(\pi u/2)|G|^u$. The mean value property for $\Re(G^u)$ gives $`\int |G(t\xi)|^u\,d\lambda(\xi)\le C^u/\cos(\pi u/2)`$, proving (7). When $C=0$ the entire part alone remains.

## The localized growth test

If ordinary subset sums grow uniformly exponentially at the bit length for all orders at least that length, the [uniform positive rate bound](counting-one-band-of-ordinary-collisions-at-one-prescribed-width.md#a-linear-lower-bound-under-failure-of-growth) makes every $c_B$ zero for all sufficiently large fixed $L$. Thus $\mathcal V_L$ is entire for these $L$.

If growth fails, the [root of unity construction](tuning-the-collision-rate-by-roots-of-unity.md) supplies infinitely many distinct irreducible substitution families with rates in the central band for each fixed $L\ge2$. Removing the gcd of the support preserves the rate by (2), and all substitutions of the resulting polynomial remain irreducible because any factorization would persist on restoring the gcd. Distinct families give distinct $B$. Each admits a signed relation since $J(B)<\ln2$, whereas complete distinctness of subset sums at every length would give equality with $\ln2$. Thus infinitely many $B\in\mathcal G$ have $c_B>0$. Their $a(B)$ are unbounded by the finite count at each span.

It follows that $\mu_L$ has atoms dense on the unit circle. Equation (4) precludes analytic continuation through any of these atoms. Every arc contains an atom, so the unit circle is a natural boundary. Moreover, for every nonempty open arc $I$ equation (5) gives

~~~math
              \liminf_{t\uparrow1}
              \frac{\int_I|\mathcal V_L(t\xi)|\,d\lambda(\xi)}
                   {\ln(1/(1-t))}
                               \ge\frac{\mu_L(I)}{\pi}>0.            \tag{8}
~~~

For the inequality use continuous test functions supported in $I$, bounded between zero and one and increasing to its indicator.

Consequently uniform exponential growth is equivalent to a zero lower limit in (8) for some integer $L\ge2$ and some nonempty open arc. Analytic continuation through a single point for one such $L$ would also suffice. The bounded averages in (7) hold on both sides of this alternative, so the remaining upper estimate must improve the endpoint behavior.

## The sharp factorial bound at the real endpoint

There is also a test involving only the expansion at positive real radii. Write $t>0$ and let $b_j$ be the coefficient of $t^j$ in the asymptotic expansion of $\mathcal V_L(e^{-t})$ at $t=0$ after the simple pole term. For every fixed $L\ge2$,

~~~math
       \boxed{\displaystyle
          \limsup_{j\to\infty}
             \left(\frac{|b_j|}{j!}\right)^{1/j}
                        \le\frac{1}{2\pi\ln4}.}                       \tag{9}
~~~

Under failure of uniform growth, equality holds for every such $L$. Under uniform growth the left side is zero for all sufficiently large fixed $L$. Thus any strict improvement of this Gevrey bound at one $L\ge2$ would suffice.

Indeed set $M_j=\sum_B c_B a(B)^j$ for $j\ge-1$. The [bounded measure count](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md) gives $\sum_B c_B e^{\eta a(B)}<\infty$ for every $\eta<\ln4$. To see this, positive weight requires log measure below one as in the [one-band estimate](counting-one-band-of-ordinary-collisions-at-one-prescribed-width.md#a-linear-lower-bound-under-failure-of-growth), and $\deg B\le a(B)$. Thus the count at span $a$ is $\exp(o(a))$ or smaller.

For $x>0$ we have

~~~math
       \frac{1}{e^x-1}=\frac1x-\frac12+
                              2x\sum_{m\ge1}\frac{1}{x^2+4\pi^2m^2}.
~~~

For example evaluate the absolutely convergent Fourier series of the continuous periodic extension of $e^{-xy}+e^{-x(1-y)}$ on $0\le y\le1$ at zero. Its coefficient at $m\in\mathbb Z$ is $2x(1-e^{-x})/(x^2+4\pi^2m^2)$. Finite geometric expansion in the displayed denominators and (1) now give

~~~math
 \mathcal V_L(e^{-t})-E_L(e^{-t})
   =\frac{M_{-1}}{t}-\frac{M_0}{2}+
       \sum_{k=1}^K\frac{2(-1)^{k-1}\zeta(2k) M_{2k-1}}{(2\pi)^{2k}}
                            t^{2k-1}+\mathcal R_K(t).
~~~

Here $\zeta(v)=\sum_{m\ge1}m^{-v}$ for $v>1$. The remainder is bounded in absolute value by the magnitude of the next term because the geometric remainder has the additional denominator $1+x^2/(4\pi^2m^2)\ge1$. Thus this is an asymptotic expansion to all orders. The entire function $E_L(e^{-t})$ contributes Taylor coefficients with zero upper limit in (9).

For $0<\eta<\ln4$ we have $M_j/j!\le\eta^{-j}\sum_B c_B e^{\eta a(B)}$. Letting $\eta$ increase to $\ln4$ gives (9). In the failure case take arbitrarily large spans $a$ with $c_B=4^{-a}$ from the central band. Choose the nearest odd integer $j$ to $a\ln4$. Then

~~~math
      (M_j/j!)^{1/j}\ge (4^{-a}a^j/j!)^{1/j}\longrightarrow 1/\ln4
~~~

by Stirling's formula. The odd coefficient formula gives equality in (9). This determines the constant forced by a counterexample sequence and leaves the strict saving open.

## A sharp endpoint estimate on shrinking arcs

The pole contribution at $1$ is known from (4). Remove just this contribution and write

~~~math
   R=M_{-1},\qquad F(z)=\mathcal V_L(z)-\frac{R}{1-z},\qquad
   F(1)=E_L(1)-\tfrac12(C+R).
~~~

The last value is the radial limit. For $1\le u\le\infty$ and $0<t<1$ close to one put

~~~math
       A_1(t)=\ln(1/(1-t)),\qquad
       A_u(t)=(1-t)^{-(1-1/u)}\quad(1\lt u\le\infty).
~~~

Fix $D>0$ and take the arc $I_t$ of points $e^{2\pi\mathrm i\theta}$ with $|\theta|<\delta=D/\ln A_u(t)$. Write $`\|f\|_{u,I_t}`$ for the norm on this arc using angular measure normalized to mass one, with the supremum for $u=\infty$.

**Theorem.** For each $L\ge2$, if $D<\ln4$, then unconditionally

~~~math
             \|F(t\,\cdot)-F(1)\|_{u,I_t}\longrightarrow0 .           \tag{10}
~~~

For every $D>0$, using $\ln^+ x=\ln\max(1,x)$,

~~~math
     \boxed{\displaystyle
          \limsup_{t\uparrow1}
          \frac{\ln^+\|F(t\,\cdot)\|_{u,I_t}}{\ln A_u(t)}
                   \le \left(1-\frac{\ln4}{D}\right)_+.}             \tag{11}
~~~

If uniform growth fails, equality holds for every $u,D$ above. Under uniform growth the left side vanishes for all sufficiently large fixed $L$. At $u=1$, (10) gives a bounded mean on arcs of angular radius $D/\ln\ln(1/(1-t))$. At $u=\infty$ it gives uniform convergence on the narrower arcs of radius $D/\ln(1/(1-t))$. A strict improvement of (11) for one $D>\ln4$, one $u$ and one $L\ge2$ would suffice for growth.

### The upper bound

Group (1) by span and put $p_a=\sum_{a(B)=a}c_B$. By the count used for (9),

~~~math
                       \sum_{a\ge y}p_a
                       \le\exp(-(\ln4-o(1))y).                       \tag{12}
~~~

In the series for $F$ the term multiplied by $p_a$ is

~~~math
                   H_a(z)=\frac{z^a}{1-z^a}-\frac1{a(1-z)}.
~~~

It has limit $-(1+1/a)/2$ at $1$. Fix $0<\epsilon<1$. For $a\le(1-\epsilon)/\delta$ and $z=t e^{2\pi\mathrm i\theta}$ on the arc, $H_a(z)$ is bounded by a constant depending only on $\epsilon$. Indeed put $v=-\ln t-2\pi\mathrm i\theta$. The function $g(v)=1/(e^v-1)-1/v$ with its removable value at zero is bounded for $\Re v\ge0$, $|\Im v|\le2\pi(1-\epsilon)$. Use $H_a(z)=g(av)-(1+g(v))/a$. Consequently this part of the sum converges uniformly to its limiting constant by summability of the $p_a$, first keeping finitely many indices and then increasing that cutoff.

On the whole circle the norm of $`H_a(t\,\cdot)`$ is $O_u(A_u(t))$ uniformly in $a$. For $u=1$ this follows from (6). For $1<u\le\infty$ use $|1-t e^{2\pi\mathrm i\theta}|\gg (1-t)+|\theta|$ for $|\theta|\le1/2$, and use invariance under taking powers for the first term with $t^a\le t$. Thus the norm on $I_t$ of the remaining sum is bounded by

~~~math
       O_u\left((2\delta)^{-1/u} A_u(t)
                   \exp\left(-\frac{(1-\epsilon)(\ln4-o(1))}{\delta}\right)
            \right).
~~~

When $D<\ln4$ choose $\epsilon$ small enough that this tends to zero, proving (10). In general take the upper limit and then let $\epsilon$ decrease to zero to get (11).

### The lower bound under failure of growth

It remains to handle $D>\ln4$. Take arbitrarily large $a$ with $p_a\ge4^{-a}$ as in (9). Choose $\epsilon>0$ with $D/(1+\epsilon)>\ln4$ and set $t$ by $\ln A_u(t)=Da/(1+\epsilon)$. Thus $\delta=(1+\epsilon)/a$. Inside $I_t$ take the smaller arc $|\theta-1/a|<1/(8a^2)$ about $\omega=e^{2\pi\mathrm i/a}$.

For every $b\le2a$ all $`b`$th roots of unity other than $\omega$ have angular distance at least $1/(2a^2)$ from $\omega$ by separation of fractions. The partial fraction formula preceding (6) therefore writes the terms of span at most $2a$, including their subtractions at one, as

~~~math
       \frac{P}{1-\bar\omega z}+O(a^2),\qquad
       P=\sum_{\substack{b\le2a\\a\mid b}}\frac{p_b}{b}
                                                  \ge\frac{4^{-a}}a
~~~

on the smaller arc. The error uses $\sum_b p_b=C$. On that arc with unnormalized angular measure, the norm of $(1-\bar\omega z)^{-1}$ is $\gg_u A_u(t)$. For $u>1$ integrate on angular distances below $1-t$ or take the central value for the supremum. For $u=1$ integrate from $1-t$ to $1/(8a^2)$, which loses only $O(\ln a)$ in the logarithmic lower bound. By (12) the tail of spans $b>2a$ has norm on the full circle at most $O_u(A_u(t)e^{-2a\ln4+o(a)})$. This and the bounded entire term and polynomial error are negligible compared with $4^{-a}A_u(t)/a$. The norm normalized on $I_t$ is at least the unnormalized norm on its subarc. We obtain a lower limit along these radii of at least $1-(1+\epsilon)\ln4/D$ for the ratio in (11). Letting $\epsilon$ tend to zero proves the assertion.

### A numerical estimate at the critical scale

For $n\to\infty$ put $t_n=1-4^{-n}$ and $z_n=t_n e^{2\pi\mathrm i/n}$. At exactly this angular distance we can isolate one span by taking the real part. We have

~~~math
                  \Re(F(z_n)-F(1))
                       =\frac{4^n p_n}{n}+O_L(n^{-2}).               \tag{13}
~~~

Indeed the real part of $H_b(z_n)-H_b(1)$ equals

~~~math
             \frac{1-t_n^{2b}}{2|1-z_n^b|^2}
                         -\frac{1-t_n^2}{2b|1-z_n|^2}.
~~~

For $b\le2n$ with $n\nmid b$ this is $O(n^3 4^{-n})$ by separation from one. For $b=n,2n$ the first term equals $4^n/b+O(1)$ by expansion at $t_n=1$. The $b=2n$ contribution and all $b>2n$ contribute $O(4^{-n+o(n)})$ by (12) and the supremum bound used above. Finally $E_L$ is entire with real Taylor coefficients, so the change in its real part is $O_L(n^{-2})$. This proves (13).

A bounded version of the same test has a numerical leading constant. In the finite definition of $V_L(r)$, group terms with the same $a=(r-1)/s$, cap the sum of the weights $(n/p)w(n/N)$ in each group at one, then multiply it by $4^{-a}$. Denote the resulting series and its pole subtraction by $\widehat{\mathcal V}_L$ and $\widehat F$. The proof of (3) applies with

~~~math
              \widehat p_a=4^{-a}\min(1,4^a p_a)
~~~

since taking the minimum with one is Lipschitz and the transfer controls the sum of absolute errors across the groups. Thus (13) holds with these new quantities. In particular

~~~math
                       \Re(\widehat F(z_n)-\widehat F(1))
                                  \le\frac1n+O_L(n^{-2}).             \tag{14}
~~~

Under failure of growth the coefficient of $1/n$ is attained up to $O_L(n^{-2})$ along infinitely many $n$ for every fixed $L\ge2$. Under uniform growth the left side is $O_L(n^{-2})$ for all sufficiently large fixed $L$. A uniform reduction of the leading constant below one at one $L\ge2$ remains open.
