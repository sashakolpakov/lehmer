# How many residue roots can follow one projective Frobenius map?

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit, $d=\deg P$ and $H=\log M(P)$. At a prime $q$ and $g\in\mathrm{PGL}_2(\mathbb F_q)$, count the distinct geometric roots $z$ of $P\bmod q$ with $z^q=g(z)$. Denote this number by $s$. The map and the prime may vary with the polynomial.

Fix $0<\delta\le1$ and $C\ge1$. On the class where some $q+1\le Cd$ and $s\ge\delta d$, there is an explicit positive margin above which only a finite degree list can fail. Put

~~~math
 L=\lceil4/\delta\rceil,\qquad K=(L+1)^2,\qquad
 Q=\max\{L+1,\lceil(3K)^{2/\delta}\rceil\},\qquad h_0=1/(64LCK^2).
~~~

Then

~~~math
                 d>(Q+1)/\delta\quad\Longrightarrow\quad H\ge h_0 .
~~~

This bound needs no assumption on reciprocity, factorization modulo $q$, or the integer size of a lift of the projective map. It supplies the same degree cutoff for failures of any rational determinant threshold $1<u<e^{2h_0}$, since every coefficient-shift Gram ratio is at least $M(P)^2$. Below that degree, a search at the chosen threshold can use $|P_i|\le\binom di\sqrt u$. Each nontorsion polynomial in the resulting finite search has measure strictly greater than one. A uniform proportion of matching roots remains a hypothesis. [Gram comparison](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)

For ordinary binary subset sums $Y_t(\alpha)$ of the first $t$ powers of a root, a proved $H\ge h_0$ gives $Y_t(\alpha)\ge\exp(t(1-e^{-2h_0})/2)$ for every $t$. This also bounds the modular count at a multiplier whose equality partition at this width lifts to the root. The auxiliary prime $q$ is independent of the modulus in which the binary words are counted. [Native support and an all-prime transfer at a short collision](an-explicit-all-prime-bound-for-ordinary-binary-words.md#transfer-from-a-short-collision)

## A finite inequality for each residue curve

More generally, let $A(U,V)\in\mathbb F_q[U,V]$ be nonzero, of degrees $a,b$ in its two variables. Count $s$ distinct roots of $P\bmod q$ at which $A(z,z^q)=0$. Take any integer $\max(a,b)\le L<q$ with $L\ge1$. Put $K=(L+1)^2$ and

~~~math
        r=K-(L+1-a)(L+1-b),\qquad \gamma=r/K,\qquad E=L(q+1).
~~~

If $s>0$, then

~~~math
 H\ge \frac{d}{E}\min\left\{
       \frac1{64K^2},\ \left(\frac{s}{d}-\gamma\right)\log q-\log K
                 \right\}.                                               \tag{1}
~~~

Indeed the space of bidegree at most $(L,L)$ has dimension $K$. Its subspace of multiples of $A$ has dimension at least $(L+1-a)(L+1-b)$, by multiplying $A$ by the fitting monomials. Evaluate the quotient map on polynomials with integral coefficients from zero through $\lfloor q^\gamma\rfloor$. Their number exceeds $q^r$, giving a nonzero difference whose reduction is a multiple of $A$. Specialize it at $(T,T^q)$. The exponents $i+qj$ for $0\le i,j\le L$ are distinct, so the resulting $F$ is nonzero, has degree at most $E$, and has at most $K$ terms of magnitudes at most $q^\gamma$.

If $P$ divides $F$ in characteristic zero, the coefficient correlation bound for a multiple gives $H\ge d/(64EK^2)$. One may also use Dobrowolski's published factor estimate $M(P)\ge1+0.31d/(K! E)$ at this branch. This handles the degrees below $q$ in which a genuine relation between a root and its $`q`$th power could survive the interpolation. [Coefficient correlation inequality (1)](../../research/lehmer-mahler-measure/a-coefficient-correlation-bound-for-every-multiple-of-a-small-measure-factor.md) · [Dobrowolski, Lemma 1](https://www.impan.pl/shop/publication/transaction/download/product/83526#page=3)

Otherwise the integer determinant of multiplication by $F$ on $\mathbb Z[T]/P$ is nonzero. Its reduction modulo $q$ has nullity $\deg\gcd(P\bmod q,F\bmod q)\ge s$, so the absolute determinant is at least $q^s$ by Smith normal form. It is at most $(Kq^\gamma)^d e^{EH}$ by evaluating at the conjugates. Rearranging gives the other branch in (1).

For a projective graph take $a=b=1$, with $\gamma=(2L+1)/(L+1)^2<2/(L+1)$. Also $s\le q+1$, since substituting $T^q$ in the projective graph gives a nonzero polynomial of degree at most $q+1$. If $d>(Q+1)/\delta$ then $q>Q$. The choice of $Q$ and $s/d\ge\delta$ make the second term in the minimum greater than one. This proves the degree cutoff. The same argument works at any fixed bidegree, with $\gamma\le(a+b)/(L+1)$ and $s\le a+bq$ when $q>a$.

In particular, along any sequence with $H\to0$, $d\to\infty$ and $q+1\le Cd$, the proportion of residue roots on a single projective Frobenius graph tends uniformly to zero. The quantitative statement covers primes growing faster than the degree. Put $v=(q+1)H/d$ and suppose $q\to\infty$, $v\to0$. At each fixed bidegree take

~~~math
        L=\left\lfloor\min\{(2048v)^{-1/5},\log q\}\right\rfloor .
~~~

Eventually this is an admissible index and $64L K^2 v\le1024L^5v\le1/2$. The first branch of (1) is impossible. The second yields $s/d\le\gamma+(\log K+Lv)/\log q$. Consequently, uniformly in the curve of that bidegree,

~~~math
       \frac{s}{d}=O_{a,b}\left(v^{1/5}+
                         \frac{\log\log q}{\log q}\right).
~~~

In particular a hypothetical sequence with $H\to0$ has $o(d)$ matched roots at all projective graphs even along sequences of primes $q=o(d/H)$.

There is a stronger estimate on the degree of a rational function that matches **all $d$ distinct roots**. Write $G$ for the larger degree of its coprime numerator and denominator over $\mathbb F_q$, assume $G\ge1$, and put $w=qH/d$. If $w<1/4$, then

~~~math
                    G\ge \frac1{320}\min\left\{\sqrt q,\frac1{\sqrt w}\right\}.
~~~

In particular an irreducible reduction needs just one matched point to apply this result. Suppose instead that $G<\sqrt q/60$ and $G<1/(320\sqrt w)$. Use the interpolation rectangle of bidegree $(4G,3)$, with $K'=4(4G+1)\le20G$. The rational graph has bidegree at most $(G,1)$. Its multiples that fit the rectangle give quotient dimension divided by $K'$ at most $G/(4G+1)+1/4<1/2$. Since $4G<q$, the specialization has distinct exponents and span $E'\le4G+3q<4q$. In the nonzero resultant case the norm bound would give $E'H/d\ge (\log q)/2-\log(20G)>\log3>1$, whereas $E'H/d<4w<1$. In the exact relation case one needs $64E'H(K')^2/d\ge1$, whereas $64E'H(K')^2/d<102400wG^2<1$. This rules out the two strict inequalities together and proves the stated bound. A constant function cannot match more than one distinct root.

## Combining partial congruences at different primes

The same proof works with one common list of exponent positions $0\le e_1<\cdots<e_k\le N$ and an arbitrary finite set of distinct primes $p$. At each prime choose a monic divisor $D_p$ of the reduction of $P$, of degree $s_p$. Repeated factors are allowed. Compute the dimension $r_p$ of the span of the residues of $T^{e_i}$ in $\mathbb F_p[T]/D_p$. Then

~~~math
    \frac{NH}{d}\ge\min\left\{\frac1{64k^2},
           \ \sum_p\left(\frac{s_p}{d}-\frac{r_p}{k}\right)\log p-\log k\right\}.
~~~

Indeed there are at most $\prod_p p^{r_p}$ joint images of the coefficient vectors. Take each coefficient between zero and the floor of $(\prod_p p^{r_p})^{1/k}$ and difference two vectors with the same image. The resulting integer polynomial has degree at most $N$, at most $k$ terms, and reduction divisible by $D_p$ at every marked prime. The exact relation branch is the same coefficient correlation inequality. In the nonzero resultant branch the compulsory divisor is now $\prod_p p^{s_p}$. This combines congruences on partial factors, each of which can supply too little rank loss by itself.

## A sharp-degree case with irreducible reduction

Suppose $q$ is odd, $P$ is reciprocal, and its reduction is irreducible of degree $d>2$. A single match now gives the entire Frobenius orbit because $g$ is defined over $\mathbb F_q$. It also forces $d\mid q-1$. More precisely the possible reductions are the monic normalizations of

~~~math
             (X-1)^d-\mu(X+1)^d,\quad
             \mu\in\mathbb F_q^\times,\qquad
             \mathop{\mathrm{ord}}(\mu^{(q-1)/d})=d.                       \tag{2}
~~~

To see this, let $I(z)=1/z$. Inversion preserves this orbit and commutes with Frobenius. The maps $gI$ and $Ig$ therefore agree at more than two distinct points and are identical. In the coordinate $w=(z-1)/(z+1)$, inversion acts as $w\mapsto-w$. Thus $g$ permutes the two fixed points zero and infinity. The branch interchanging them has the form $w\mapsto c/w$ of projective order at most two, incompatible with the orbit length. In the other branch we have $w^q=\lambda w$ with $\lambda\in\mathbb F_q^\times$. The orbit has $`d=\mathop{\mathrm{ord}}(\lambda)`$ distinct points, so $d\mid q-1$. Then $w^d=\mu\in\mathbb F_q^\times$, and $\mu^{(q-1)/d}=\lambda$. Conversely under (2), each root of $w^d=\mu$ has precisely this Frobenius orbit, and $\mu\ne1$. Changing coordinates gives (2). For reciprocal inputs $d$ is even, so negation preserves the $w$-orbit. The projective description concerns the residue polynomial only.

At the full degree $d=q-1$ an unconditional stronger estimate holds:

~~~math
    q\ge53,\quad d=q-1,\quad s>0,\quad P\bmod q\ \text{irreducible}
                      \quad\Longrightarrow\quad M(P)>3/2 .              \tag{3}
~~~

In the original $z$ coordinate the map in (2) is $(a z+b)/(b z+a)$, where $(a:b)=(1+\lambda:1-\lambda)$. Choose a simultaneous integral lift of the projective pair with both magnitudes at most $\lfloor\sqrt q\rfloor$. Indeed the integer square with both coordinates between zero and $\lfloor\sqrt q\rfloor$ contains more than $q$ points. Two have the same image modulo the prescribed line in $\mathbb F_q^2$. Their nonzero difference has the required bounds and reduces to a nonzero element of the line. At this degree $a,b\ne0$. Set $F=(bX+a)X^q-aX-b$. If $P$ does not divide $F$ then the norm bound gives

~~~math
             M(P)\ge (\sqrt q/4)^{(q-1)/(q+1)}>3/2,
~~~

using $\sqrt q\ge7$, $(q-1)/(q+1)\ge3/4$ and $(7/4)^3>(3/2)^4$. Otherwise $F/(X^2-1)$ has degree $q-1$ and must equal $bP$. Its even coefficients are $b$ and its odd coefficients are $a$. Thus $P$ has coefficient one at each even index and coefficient $c=a/b\in\mathbb Z$ at each odd index. For $c=0,1,-1$ all roots are torsion by the finite geometric series. For $|c|\ge2$, substitute $X=-\mathrm{sgn}(c)y$. At $y=3/2$ the numerator

~~~math
              y^{q+1}-|c|y^q+|c|y-1
                 \le -\tfrac12(3/2)^q+2<0
~~~

has positive sign for all sufficiently large $y$. The real root beyond $3/2$ gives (3).

These tests apply to admissible inputs in unbounded degree. For every prime $q\ge53$ choose $\lambda$ generating $\mathbb F_q^\times$ and an integer $2\le c\le q+1$ congruent to $(1+\lambda)/(1-\lambda)$. Use the alternating coefficient formula for $P$ in the previous paragraph. Modulo $q$ the projective fixed points $z=\pm1$ and the single orbit of length $q-1$ exhaust the $q+1$ roots of $(X+c)X^q-cX-1$. Removing $X^2-1$ leaves that irreducible orbit. In characteristic zero put $m=(q-1)/2$. On the unit circle $e^{-im\theta}P(e^{i\theta})$ equals $(\sin((m+1)\theta)+c\sin(m\theta))/\sin\theta$. At the $m$ midpoints $(j+1/2)\pi/m$, $0\le j<m$, its sign alternates. This gives at least $2m-2$ distinct circle roots. The exterior real root and its inverse account for the remaining pair. Uniqueness of the exterior conjugate excludes torsion quotients between distinct roots by Galois conjugation. The coefficients also satisfy the required degree bound. The unrestricted determinant series still permits inputs whose Frobenius graphs carry a vanishing proportion of the degree.

For example, at $q=53$ the generator $\lambda=2$ gives $c=50$ and degree 52. The following exact checks use PARI/GP.

~~~gp
q=53; g=2; c=lift(Mod(1+g,q)/Mod(1-g,q)); d=q-1;
P=sum(j=0,d,if(j%2,c,1)*x^j); F=(x+c)*x^q-c*x-1;
if(znorder(Mod(g,q))!=d || !polisirreducible(Mod(1,q)*P),error("orbit"));
if(F!=(x^2-1)*P || subst(P,x,-3/2)>=0,error("exterior root"));
~~~
