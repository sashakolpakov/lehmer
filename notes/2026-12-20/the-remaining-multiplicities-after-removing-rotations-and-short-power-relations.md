# The remaining multiplicities after removing rotations and short power relations

## A bound for one multiplier

Use the [matching and marked polynomial](the-cost-of-a-matching-when-the-marked-height-is-small.md) at an $n$-bit prime $p$. Thus $x$ has order at least $n$ modulo $p$, $A$ consists of the subset sums of $1,x,\ldots,x^{n-1}$ and

~~~math
    |Y+A|\ge2|Y|\quad(\varnothing\ne Y\subseteq mA),\qquad
    m=\lfloor(1-\varepsilon)n/\ln n\rfloor .
~~~

Suppose $n$ is sufficiently large and $0\le\varepsilon\le\varepsilon_0$ for a sufficiently small absolute constant. Write

~~~math
   J=\ln n,\qquad L=\ln J,\qquad u=L/J,\qquad
   \xi=\varepsilon+u .
~~~

Let $F$ be the [optimal monic relation](randomly-removing-factors-from-an-optimal-relation.md#consequence-for-a-matching) and $P$ its unique monic irreducible factor vanishing at $x$. Put $d=\deg P$, $H=\ln M(P)$, and write $P(T)=P_0(T^a)$ with $a$ maximal. Write $f(z)$ for the multiplicity of $z$ in $F$, zero off its roots.

We count only the **nontorsion roots of $F/P$**. Choose an integer $K\ge1$ satisfying

~~~math
                  K^3\le cJ,\qquad K\xi\le c                          \tag{1}
~~~

with $c>0$ a sufficiently small absolute constant. For $2\le q\le K$ let $e_q$ be the number of roots of $P$ with the same $`q`$th power as any one of them, including that root itself. This is independent of the root by conjugacy. For a nonzero $z$ sort the $q$ numbers $f(w)$ with $w^q=z^q$ into decreasing order $f_{q,1}(z),\ldots,f_{q,q}(z)$, including zeros. For each counted root $z$ define

~~~math
    \begin{aligned}
     c_q(z)&=\sum_{l=1}^q
             \left| f_{q,l}(z)-1_{l\le e_q}f(z)\right|,
     \\ b(z)&=\left(f(z)
         -\sum_{\substack{1\le i,j\le K\\i\ne j}}
                           \sum_{w^j=z^i}f(w)
         -\sum_{q=2}^K c_q(z)\right)_+ .
    \end{aligned}
~~~

Here $t_+=\max(t,0)$ and the inner sums use all roots of $F$. Set $b(z)=0$ elsewhere. Use the finite sum

~~~math
           B_{a,K}=\frac1a\sum_y\left(\sum_{z^a=y}b(z)\right)^2 .
~~~

**Theorem.** Uniformly under (1),

~~~math
       \boxed{\displaystyle
           H\xi^2\min\{1,\ K^6\xi+B_{a,K}/d\}\gg u^3 .}              \tag{2}
~~~

For $K=1$ there is no subtraction. Even then

~~~math
          B_{a,1}\le\sum_{z\text{ nontorsion root of } F/P} f(z)^2
~~~

by Cauchy–Schwarz on each fiber. This removes every cyclotomic contribution from the [previous estimate (1)](the-cost-of-a-matching-when-the-marked-height-is-small.md), allowing unrestricted multiplicities on those factors. If a fiber meets at most $e$ surviving roots, the bound for its square gains a factor $e/a$ over the sum of individual squares. The subtraction at $q$ measures how closely the multiplicities over $z^q$ match $e_q$ copies of $f(z)$ and zeros elsewhere. A surviving $z$ needs at least $e_q$ roots over $z^q$. When $e_q=1$, $f(z)$ must exceed the sum of the multiplicities at all the other points of that fiber.

For example, assume $\xi=O(u^{3/4})$ and $H=O(u^{3/2})$. Take $K=\lfloor u^{-1/10}\rfloor$. Then (1) holds, $K^6\xi=o(1)$ and hence $B_{a,K}\gg d$. Let $r$ be the largest surviving $b(z)$ and $e$ the largest number of surviving roots on one fiber of the $`a`$th power map. The [distinct-factor estimate](randomly-removing-factors-from-an-optimal-relation.md#returning-to-the-prime-graph) gives at most $O(d\xi)$ such roots altogether. Consequently

~~~math
                    r\sqrt{e/a}\gg u^{-3/8}.                           \tag{3}
~~~

In particular even very large multiplicities on roots of unity cannot produce this behavior. When the nontorsion multiplicities are bounded, (2) with $K=1$ gives $H\gg u^3/\xi^3$. The bound leaves open the case of unrelated nontorsion factors with high multiplicities.

## The determinant estimate needed

For a monic integral polynomial $C$ of nonzero constant term write $d_C=\deg C$, $H_C=\ln M(C)$, and $E_C(v)=\ln T_C(v)-vH_C$, where $T_C(v)$ is the volume of its first $v$ coefficient shifts. Set $E_1=0$ for the constant polynomial one. The parameter $v$ counts shifts throughout. Use the width $w$ of the optimal relation and set

~~~math
       D=d_F,\qquad Z=L+E_F(w-D)/d,\qquad U=1+E_P(w-d)/d.
~~~

The [matching estimates (2)–(3)](the-cost-of-a-matching-when-the-marked-height-is-small.md#determinant-excess-of-the-relation-and-of-its-marked-factor) give

~~~math
      d\asymp n/J,\quad d\le D\le2d,\quad w\ge n-D,\quad
          H\le H_F\ll\xi,\quad Z\ll J\xi,\quad U\ll J.
~~~

In particular $E_F(n)\ll dZ$ by monotonicity and subadditivity in the number of shifts. These follow from orthogonalization and Jensen's inequality, and splitting a block of shifts in two.

We will prove

~~~math
                   E_P(n)\ll K^6 d Z+J B_{a,K}.                        \tag{4}
~~~

This implies $`U\ll J\min\{1,K^6\xi+B_{a,K}/d\}`$. When $H\le J^{-1/2}$ use the [mixed energy bound (5)](the-cost-of-a-matching-when-the-marked-height-is-small.md#pairing-the-full-relation-with-powers-of-the-marked-factor), $HZ^2U\gg L^3$, to obtain (2). When $H>J^{-1/2}$ the left side of (2) is at least $H\xi^3\gg H^4\ge J^{-2}\gg u^3$.

## Removing the short power relations

Use the [capped functional and quotient estimates (1)–(3)](../2026-12-18/separating-the-other-factors-of-a-binary-relation-by-their-short-powers.md#polynomial-estimates). We recall the notation for monic polynomials. Take $V(t)=-\ln|2\sin\pi t|$ on the circle of mass one, and write $\mu_C$ for the sum of the Poisson probabilities at its roots folded into the closed disk by $z\mapsto1/\bar z$ for $|z|>1$. A point on the circle gives a point mass. Write $`\mathcal E(v)=\int(V*v)v`$. With $s$ shifts and $s/d_C$ sufficiently large,

~~~math
 \begin{aligned}
 L_C(s)&=\sup_{0\le v\le s+d_C,\ \int v=d_C}
            \left(\int (V*\mu_C)v-\tfrac12\mathcal E(v)\right),
 \\ E_C(s)&\le L_C(s)\le E_C(s)+d_C/2 .
 \end{aligned}                                                       \tag{5}
~~~

Let $C_{[j]}$ raise the roots to the $`j`$th power with **summed** multiplicities. It is monic integral, with $d_{C_{[j]}}=d_C$ and $H_{C_{[j]}}=jH_C$. The [pushforward estimate (6)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#removing-any-number-of-full-substitutions-at-once) gives $L_{C_{[j]}}(s)\le j L_C(s)$. Substitution of $T^i$ for $T$ preserves the log measure and splits the shifts into $i$ orthogonal residue classes. In particular

~~~math
                E_{C(T^i)}(iv)=i E_C(v) .                            \tag{6}
~~~

For $2\le q\le K$ let $A_{q,l}$ be the monic polynomial with multiplicity $f_{q,l}(z)$ at $z^q$. This is well defined and integral by Galois invariance and integrality of the roots. Put

~~~math
     V_{q,l}(T)=A_{q,l}(T^q),\qquad
     R_{q,l}=\begin{cases}F,& l\le e_q,\\1,&l>e_q.\end{cases}
~~~

Form the monic integral polynomial

~~~math
     W(T)=\prod_{\substack{1\le i,j\le K\\i\ne j}} F_{[j]}(T^i)
        \prod_{q=2}^K\prod_{l=1}^q
        \frac{V_{q,l}R_{q,l}}{\gcd(V_{q,l},R_{q,l})^2}.
~~~

The last fraction is the product of the numerator and denominator of $V_{q,l}/R_{q,l}$ in lowest terms. Its multiplicities are absolute differences. At each nonzero $z$, the multiplicity in $F_{[j]}(T^i)$ is exactly $\sum_{w^j=z^i} f(w)$, since $T^i-z^i$ has simple roots. Thus $G=F/\gcd(F,W)$ has precisely the prescribed residual multiplicities $b(z)$ on the nontorsion roots of $F/P$.

We have $P\mid G$. Indeed a relation $z^i=w^j$ between roots of $P$ with $i\ne j$ contradicts the positive common absolute logarithmic height $H/d$. For $z$ a root of $P$ and $w$ any root of $F/P$, the equality would give

~~~math
                [\mathbb Q(w):\mathbb Q]\ge
                [\mathbb Q(z^i):\mathbb Q]\ge d/i .
~~~

This is impossible since each extra irreducible has degree $O(d\xi)$ and $K\xi\le c$. Thus over the $`q`$th power of a root of $P$ we have exactly $e_q$ entries equal to one, as $P$ occurs once in $F$, and the remaining entries equal to zero. This gives $c_q(z)=0$ there.

We bound the cost of the entire product. Both $d_W\ll K^3 D$ and $H_W\ll K^3 H_F$, since every original term has degree at most $KD$ and log measure at most $KH_F$ and there are $O(K^2)$ terms. By (1) with $c$ small, $n$ is sufficiently large compared with every degree used here. Each factor $C=F_{[j]}(T^i)$ satisfies

~~~math
              L_C(n)\ll K^2 d Z .
~~~

Indeed (6) and monotonicity bound $E_C(n)$ by $i E_{F_{[j]}}(n)\le ij L_F(n)$, and (5) absorbs the degree.

For the sorted terms the [interleaving estimate (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) at block width $2n$ gives

~~~math
       \sum_{l=1}^q E_{A_{q,l}}(n)
                 \le E_F(2qn)+D q H_F\ll q d Z .
~~~

Here $d_{A_{q,l}}\le D$ and $H_{A_{q,l}}\le qH_F$, and the last bound uses subadditivity. By (6), $E_{V_{q,l}}(n)\ll q^2dZ$. Apply the [quotient estimate (7)](../2026-12-19/the-nontorsion-factors-at-a-minimum-and-their-overlap-at-every-short-power.md#estimates-for-taking-a-quotient) to $V_{q,l},R_{q,l}$. The additional term is $O(qD(1+qH_F))$. Thus each reduced numerator or denominator $C$ in the second product also satisfies $L_C(n)\ll K^2dZ$.

The product defining $W$ has $O(K^2)$ terms, so the dependence on its length matters. The [mixed estimate (3)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials) for the optimizing density $\nu_W$ gives

~~~math
     \left|\int (V*\mu_C)\nu_W\right|
                   \le 2\sqrt{L_W(n)L_C(n)}+3 L_C(n).
~~~

Summing with absolute values and using additivity of the folded measures under products yields

~~~math
        L_W(n)\ll K^3\sqrt{L_W(n)d Z}+K^4 d Z
                      \quad\Longrightarrow\quad L_W(n)\ll K^6 d Z .
~~~

For $W=1$ this is automatic. Apply the [single quotient estimate (7)](../2026-12-19/the-nontorsion-factors-at-a-minimum-and-their-overlap-at-every-short-power.md#estimates-for-taking-a-quotient) to $F,W$ at $n$ shifts. Its additional term is at most

~~~math
     (D+d_W)(1+H_F+H_W)\ll K^6 d Z .
~~~

Thus $E_G(n)\ll K^6 d Z$.

## The power substitution and the remaining factors

Write $G=P C R$, with $C$ the entire cyclotomic part and $R$ the remaining nontorsion factors. The pushforward $B=G_{[a]}$ has the form

~~~math
                 B=P_0^a C_{[a]} R_{[a]},\qquad
                 L_B(n)\le a L_G(n)\ll a K^6 d Z .                    \tag{7}
~~~

Let $S=P_0^a C_{[a]}$. The polynomial $R_{[a]}$ has sum of squared root multiplicities exactly $aB_{a,K}$. It can share roots with $P_0$, so we use smoothing for this deletion.

Let $\sigma$ be obtained by multiplying each Poisson radius of $\mu_{R_{[a]}}$ by $e^{-1/(2n)}$. Then

~~~math
        \mathcal E(\sigma)\ll J a B_{a,K}+a d,\qquad
        \left|\int V*(\mu_{R_{[a]}}-\sigma)\,v\right|\ll d
                               \quad(0\le v\le 2n).                  \tag{8}
~~~

For the first inequality use the [diagonal and off-diagonal calculation (4)](the-cost-of-a-matching-when-the-marked-height-is-small.md#determinant-excess-of-the-relation-and-of-its-marked-factor). Coincident pairs cost at most $\ln(2n)$ each. The product of differences over noncoincident pairs is a nonzero rational algebraic integer by Galois invariance. Those pairs therefore cost at most $D^2/(2n)+2D H_{R_{[a]}}\ll a d$ since $H_{R_{[a]}}\le aH_F$. The second estimate follows from the [single-root smoothing bound (5)](randomly-removing-factors-from-an-optimal-relation.md#a-smoothed-norm-with-leading-constant-one).

For the optimizer $\nu_B$ at $n$ shifts the [potential identity (2)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials) gives

~~~math
    V*(\mu_B-\nu_B)=h-\bar h,\qquad h\ge0,\qquad
           L_B(n)=n\bar h+\mathcal E(\nu_B)/2,\qquad \bar h=\int h .
~~~

For each $v$ admissible in $L_S(n)$ we have $\int v(h-\bar h)\le n\bar h$ by its cap and mass. Subtract the smoothed contribution in (8), then complete the square. This gives

~~~math
         E_S(n)\le L_S(n)\le
                n\bar h+\tfrac12\mathcal E(\nu_B-\sigma)+O(d)
                   \ll a(K^6 d Z+J B_{a,K}).
~~~

## Removing all cyclotomic factors and returning to the original width

The polynomial $P_0$ is irreducible since $P=P_0(T^a)$ is irreducible. It is the minimal polynomial of a nontorsion unit. Also $C_{[a]}$ is still cyclotomic, allowing repetitions. Hence the [cyclotomic removal theorem (1)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#the-polynomial-comparison) applies to $S$. Since $d_S\le D$ and $H_S=aH$, it gives

~~~math
       E_{P_0^a}(n)\ll E_S(n)+D(1+aH)
                           \ll a(K^6 d Z+J B_{a,K}).
~~~

Finally put $v=\lfloor n/a\rfloor$. Here $n/a\to\infty$ since $a\le d\ll n/J$. In (5) the substitution $v_{\rm test}=a u_{\rm test}$ in the supremum gives **exactly**

~~~math
              L_{P_0^a}(av)=a^2 L_{P_0}(v).
~~~

The cap $av+d$ becomes $v+d/a$ and both energy terms scale quadratically. The shift volume comparison (5) and $n\le2av$ now give

~~~math
    E_P(n)\le 2 E_P(av)
             =2a E_{P_0}(v)
             \le \frac2a L_{P_0^a}(av)
             \le \frac2a\big(E_{P_0^a}(n)+d/2\big).
~~~

The first inequality uses subadditivity and monotonicity, and the equality is (6). This proves (4) and the theorem.
