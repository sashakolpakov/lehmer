# Lifting a grid congruence to an equation on nearly the same grid

## Linear width for large primes

Let $\alpha$ be a nontorsion algebraic unit of degree $d$, with minimal polynomial $P$ and absolute logarithmic height $h$. Put $\mathcal O=\mathbb Z[\alpha]$. For a prime $\ell$ and integers $q\ge b\ge1$ write

~~~math
        A=1+\frac{\ln(2b)}{\ln\ell},\qquad
        z=(\alpha,\alpha^q).
~~~

Fix $k\ge2$ and $\epsilon>0$. There are positive constants $`C_*,c`$ depending only on $k,\epsilon$ such that the following holds if

~~~math
                     d\ge C_*b A^2,\qquad qh\le c.                    \tag{1}
~~~

Let $`\bar f\in\mathbb F_\ell[T,U]`$ be nonzero, of degrees less than $b,k$ respectively, with $\bar f(z)=0$ in $\mathcal O/\ell\mathcal O$. Divide out the gcd of its coefficients as a polynomial in $U$, writing $\bar f=\bar C(T)\bar g(T,U)$. There is a primitive irreducible $F\in\mathbb Z[T,U]$ such that

~~~math
   \boxed{F(z)=0,\qquad 1\le\deg_U F\le\deg_U\bar g,\qquad
                     \deg_T F\le\deg_T\bar g+\epsilon b.}           \tag{2}
~~~

The reduction $\bar F$ keeps its full $U$-degree. After dividing out its content in $`\mathbb F_\ell[T]`$, it divides $\bar g$.

In particular if $\ell\ge(2b)^\delta$ for fixed $\delta>0$, only $`d\ge C_{k,\epsilon,\delta}b`$ is needed for the degree condition. A dependence on $k$ intervals of length $b$ spaced $q$ apart then forces a rational dependence on the same number of intervals of length at most $b+\lfloor\epsilon b\rfloor$. The theorem makes no assertion of equality with the original coefficients.

We argue by contradiction on a sequence with $d/(b A^2)\to\infty$ and $qh\to0$. Use coefficient lifts $f,C,g$ of the indicated polynomials preserving their two degrees. Since $q\ge b$, the polynomial $\bar f(T,T^q)$ is nonzero and is a multiple of $\bar P$. Thus $`r=\deg_U f\ge1`$ and $q\ge d/k$. All asymptotic constants below may depend on $k$.

## Finding a factor of small measure

For the $N=XY$ monomials on $[0,X)\times[0,Y)$ put

~~~math
                  D(X,Y)=\tfrac12\ln N+(X+qY)h .
~~~

We use the [two determinant comparisons](a-uniform-height-gap-for-regular-grids-at-every-prime.md#two-determinant-comparisons). For any $R$ rationally independent readings in the rectangle, if their reductions modulo $\ell^a$ lie in the span of $s$ elements, then

~~~math
                        (1-s/R)a\ln\ell\le D(X,Y).                 \tag{3}
~~~

We also use (3) if the generator identities hold in the free algebra $\mathcal O[Z]/(Z^2-\ell)$ with coefficients in $\mathbb Z[\pi]$, where $\pi$ is the formal class of $Z$. Indeed form a nonzero determinant on the $R$ readings with $R$ embeddings. Each embedding extends from this algebra with a common choice of square root for $\pi$, even when $\sqrt\ell\in\mathbb Q(\alpha)$. Multilinearity gives divisibility by $\ell^{a(R-s)}$ in a ring of algebraic integers when $`s<R`$. Taking the norm and applying Hadamard over the conjugates gives (3).

Choose $a=\lceil B A\rceil$ for a sufficiently large constant $B=B(k)$. First use $`X_0=16ab`$, $`Y_0=16ar`$, $`N_0=X_0Y_0`$. The translates of $f^a$ fitting here vanish modulo $\ell^a$ and their coefficient vectors are independent modulo $\ell$, by multiplication in the polynomial ring. Thus at most $`N_0/8`$ generators suffice, by a minor invertible modulo $\ell^a$. We have $`D(X_0,Y_0)<a\ln\ell/4`$ for large inputs. Indeed the log term is at most $`\tfrac12\ln b+O_k(1+\ln a)`$ and the height term is $o(a)$. Hence (3) gives a rational relation. Take a primitive irreducible integral factor $F$ vanishing at $z$, with

~~~math
                w=\deg_T F\lt X_0,\qquad 1\le m=\deg_U F\lt Y_0 .
~~~

The lower bound uses $`X_0<d`$. Whenever $`Xm+Yw<d`$, every rational relation in that rectangle is divisible by $F$, by taking the resultant in $U$ at $\alpha$. Thus for $X\ge w$, $Y\ge m$ the reading rank is

~~~math
                        R=wY+mX-wm.                                 \tag{4}
~~~

In this case the [covolume comparison with the translates of the factor](a-uniform-height-gap-for-regular-grids-at-every-prime.md#a-larger-rectangle-gives-the-contradiction) gives $(N-R)m(F)\le R D(X,Y)$ for $X>w,Y>m$, where $m(F)$ denotes logarithmic Mahler measure. Indeed the translates form a lattice basis by Gauss's lemma, and each Gram–Schmidt distance is at least $\exp m(F)$ by Jensen and Parseval.

For a fixed large $K$ take $L=\lceil K(1+A/m)\rceil$, $X=L(w+1)$ and $Y=Lm$. Then $`Xm+Yw=O_{k,K}(bA^2)`$ and $R\le 2N/L$. It follows that

~~~math
       m(F)\le \frac{2\ln N}{L}+4(w+1+qm)h,\qquad m(F)=o(m\ln\ell).             \tag{5}
~~~

The second assertion follows by first taking the upper limit after division by $m\ln\ell$ and then letting $K\to\infty$. Indeed $`\ln N\le\ln b+O_k(1+\ln A+\ln K)`$ and $Lm\ge K A$.

## Bounding the second degree

The following argument uses the [discriminant comparison for integral branches](a-uniform-height-gap-for-regular-grids-at-every-prime.md#a-discriminant-with-quadratic-divisibility). We include the elimination because the scale in (1) and the prime can vary.

Write $\gamma=\pi(f(z)/\ell)$ in the free algebra above. Then $\gamma^{2a}=0$ modulo $\ell^a$. Form

~~~math
        G(T,V)=\pi^{-c_0}\mathop{\mathrm{Res}}_U(F(T,U),\pi V-f(T,U))
~~~

with $`c_0`$ maximal giving coefficients in $\mathbb Z[\pi]$. The resultant is nonzero of $V$-degree $m$. We have $G(\alpha,\gamma)=0$ since multiplication by $\pi$ is injective. Put $`L_0=\deg_T G\le rw+mb`$ and $`e=\deg_V(G\bmod\pi)`$.

Take $Y=m$ and $`X=\lceil 1000r(a L_0/m+bm+b)\rceil`$. Then $`Xm+Yw=O_k(ba^2)`$, so all readings are independent. As above $`D(X,m)<a\ln\ell/4`$ for $B$ chosen sufficiently large. For $`v=jr+i<m`$, $`0\le i<r`$, replace the columns of $U$-degree $v$ by

~~~math
                   T^u U^i f^j,\qquad 0\le u\lt X-jb ,
~~~

and complete with at most $bm^2$ original columns in total. This is invertible modulo $\ell^a$ by distinct leading monomials in the order comparing $U$-degree first, since the leading coefficient is a unit.

The new readings are $\pi^j\alpha^u(\alpha^q)^i\gamma^j$. Let $`c_1`$ be the highest $T$-degree at $V^e$ in $G\bmod\pi$. For fixed $i$ eliminate $\alpha^u\gamma^j$ by $G$ at this pivot while $`c_1\le u<X`$ and $`e\le j<2a`$. The pivot coefficient is invertible modulo $\pi^{2a}$. Each substitution either decreases $(j,u)$ lexicographically or costs a factor of $\pi$, so it terminates modulo $\pi^{2a}$. Stop at the first exit. Exponents $j\ge 2a$ give zero. The other terminals have either $`j<e`$, $`0\le u<X`$, or $`j<2a`$ with $`u<c_1`$ or $`X\le u<X+L_0`$. The total number of generators is at most

~~~math
                   reX+4ra L_0+bm^2 .
~~~

By (3) this forces $e\ge m/(2r)$.

Over the $\ell$-adic Gauss field, $e$ counts roots $`u_i`$ of $F(T,U)$ with $`|f(T,u_i)|_\ell\le\ell^{-1/2}`$, by reducing the normalized linear factors of $G$. Each such root lies within $\ell^{-1/(2r)}$ of a root of $f$, whose leading coefficient has Gauss norm one. Grouping them by such a root and taking the discriminant as in the cited comparison gives

~~~math
       \frac{e^2/r-e}{2r}\ln\ell
         \le m(\mathop{\mathrm{disc}}_U F)
         \le m\ln m+2(m-1)m(F).
~~~

Together with (5) this implies $`m=O_k(1)`$. Moreover $\ell\to\infty$. Otherwise along a bounded-prime subsequence (5) gives $m(F)\to0$, so the [one-variable lower bound](../2026-12-22/a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md) forces a cyclotomic equation in a monomial. For a nontorsion $\alpha$ this is impossible since $`w<q`$ and $m>0$.

Now $`m(\mathop{\mathrm{disc}}_U F)=o(\ln\ell)`$, so this discriminant is nonzero modulo $\ell$. Indeed a nonzero integral polynomial divisible by $\ell$ has log measure at least $\ln\ell$. Therefore $\bar F$ has no repeated factor of positive $U$-degree. This follows from the discriminant of the homogeneous binary form of degree $m$ over $`\mathbb F_\ell(T)`$, even if the degree in the affine coordinate drops. For $m=1$ the assertion is automatic.

## Counting the two systems of translates together

Let $M$ be an arbitrarily large fixed integer. Use

~~~math
     a'=\lceil M A\rceil,\quad W=\max(b,w),\quad
     X=M a' W,\qquad Y=M a' .
~~~

Here $`Xm+Yw=O_{k,M}(bA^2)`$, so (4) applies. The readings of all translates of $g^{a'}$ lie modulo $\ell^{a'}$ in the kernel of multiplication by $C(\alpha)^{a'}$, since $Cg$ vanishes modulo $\ell$ at the mark. This kernel needs at most $a'b$ generators. Indeed by the Smith form on the full order its generator count is at most the nullity modulo $\ell$, equal to the degree of $\gcd(\bar P,\bar C^{a'})$. Thus removing the content has a cost independent of the size of the rectangle.

Put $`s=\deg_T g^{a'}`$, $`t=\deg_U g^{a'}`$, and let $u,v$ be the two degrees of $`D_0=\gcd(\bar F,\bar g^{a'})`$. Since $\bar g$ has no $T$-only factor and all positive-$`U`$ factors of $\bar F$ are simple, $`D_0`$ divides $\bar g$.

Modulo $\ell$, the translates of $F$ and $g^{a'}$ fitting in the rectangle span spaces of dimensions $(X-w)(Y-m)$ and $(X-s)(Y-t)$. Their intersection has dimension at most

~~~math
                       (X-w-s+u)(Y-m-t+v).
~~~

In fact a multiplier of $\bar F$ in this intersection must be divisible by $`\bar g^{a'}/D_0`$, and its degrees are strictly below $X-w,Y-m$. This uses the original shift ranges even if a degree of $F$ falls on reduction. The two spaces together thus have codimension at most

~~~math
                        uY+vX+wt+ms .
~~~

Choose independent translates modulo $\ell$ and complete to a basis with that many or fewer monomial columns. The basis change is invertible modulo $\ell^{a'}$. The $F$ translates read zero and the other translates require at most $a'b$ generators as above. Applying (3) on $R$ independent readings gives

~~~math
          R\left(1-\frac{D(X,Y)}{a'\ln\ell}\right)
                     \le uY+vX+wt+ms+a'b .
~~~

Now $`R\ll_k X`$, $`wt+ms+a'b\ll_k X/M`$ and $`wm\ll_k X/M`$. Also $`\ln(XY)\le\ln b+O_k(1+\ln A+\ln M)`$ while $`(X+qY)h=o_M(a')`$. Thus

~~~math
            0\le\frac{w-u}{W}+m-v
                    \ll_k \frac{1+\ln M}{M}+o_M(1).
~~~

Let $M$ tend to infinity after taking the upper limit along the sequence. We get $v=m$ eventually and $w-u=o(W)$. Since $`u\le\deg_T\bar g<b`$, we have $W=O(b)$ and hence $`w\le\deg_T\bar g+o(b)`$. This proves (2). Moreover $v=m$ implies $`\deg_U\bar F=m`$, and every positive-$`U`$ factor of $\bar F$ occurs in $`D_0`$, giving the asserted divisibility.
