# One common center and the ratios of a shorter binary word

## A matching lower bound

Let $\alpha$ be a nontorsion algebraic unit of degree $d$ with no quotient of distinct conjugates a root of unity. Assume the leading rate

~~~math
    J=\ln d\longrightarrow\infty,\quad \ell=\ln J,\quad
    H=\ln M(\alpha)\sim\frac94(\ell/J)^3,\quad X=dJ/2 .
~~~

Take integers $m\le n$ with $\ln n\sim J$ and $m/(X(\ell/\ln\ell)^4)\to\infty$. Suppose $\alpha$ reduces to $x$ in the field of an $n$-bit prime $p$. Put

~~~math
 B_j=\sum_{0\le i\lt j}\{0,x^i\},\qquad S=\ln |B_n|,\quad
 t=\ln |B_m|,\qquad T=(B_m\setminus\{0\})/(B_m\setminus\{0\}).
~~~

For independent uniform draws $a,b$ from the **distinct** elements of $`B_n`$, exclude $b=v$ in the event below. Then

~~~math
 \boxed{\begin{aligned}
     \ln |T|&=2t+o(X),
     \\ \ln\max_{v\in\mathbb F_p}
           \Pr\left(\frac{a-v}{b-v}\in T\right)
       &=t-S+o(X)=-(n-m)H+o(X).
 \end{aligned}}                                                       \tag{1}
~~~

In fact at least $\exp(S-o(X))$ centers attain this precision. The upper bound holds for every center. This gives the same power $1/2$ of the target size as the [ratio estimate (2)](../2026-12-23/ratios-of-products-of-affine-forms-at-an-ordinary-decrease.md#a-restriction-on-concentration) at $k=2$. Here we allow arbitrary centers and assume the leading rate in place of the selection of minimizing inputs. When $(n-m)H\asymp X$ the error is smaller than the exponent being measured. Attainability of the leading rate remains open.

## The upper bound and two large subsets

Let $K=\mathbb Q(\alpha)$. Nonzero differences of bounded-digit readings through $2n$ places have log absolute norm at most $2nH+O(d\ln n)=o(n)$. Thus binary partitions lift exactly, and $x$ has order at least $n$. By the [full excess theorem (1)](../2026-12-23/the-full-excess-at-shorter-lengths-at-the-leading-rate.md#the-range-of-lengths) with one simple factor, for $j=m,n,2n$,

~~~math
            \ln|B_j|=jH+X+o(X).
~~~

In particular $`Q=2S-\ln|B_{2n}|\sim X`$, $S/n\to0$ and $\ln(1+S)=o(X)$. At any center the sum of squares of the nonzero ratio multiplicities is at most $\exp(2S+o(X))$ by cross multiplication and the [translated product bound (4)](../2026-12-23/multiplicative-energy-and-rich-lines-at-every-prime.md#the-maximum-on-each-direction). Cauchy–Schwarz and $`|T|\le e^{2t}`$ prove the upper bound in (1).

Use the same notation for the lifted sets. For $j=m,n$ retain the nonzero readings in the box of embedding radii

~~~math
  R_{\sigma,j}=C\sqrt{j\ln d}\,
               \max(1,|\sigma\alpha|)^j
                       (1+|1-\sigma\alpha|^{-1}).
~~~

Denote the retained sets by $U$ at $m$ and $B$ at $n$. A fair binary word is in the box with probability at least $3/4$. Indeed its mean is half a geometric sum, and for the centered sum the real and imaginary parts have tails at $`C\sqrt{j\ln d}\max(1,|\sigma\alpha|)^j/2`$ bounded by $2\exp(-c C^2\ln d)$ by Hoeffding's inequality. Take $C$ large and sum over the embeddings. The largest-atom assertion of the same full excess theorem therefore gives

~~~math
      \ln|U|=t+o(X),\qquad \ln|B|=S+o(X),\qquad
      \sum_\sigma\ln R_{\sigma,j}=jH+X+o(X).                         \tag{2}
~~~

For the last formula count conjugate embeddings separately. The extra factor involving $1-\sigma\alpha$ costs $O(d+H)$ in logs since the absolute norm of $1-\alpha$ is at least one and $`\sum_\sigma\ln^+|1-\sigma\alpha|\le d\ln2+H`$.

## Multiplicities of the shorter ratios

Write $`P=\sum_\sigma\ln R_{\sigma,m}=t+o(X)`$ and let $r(y)$ count ordered pairs from $U$ of ratio $y$ in $K$. We claim

~~~math
                       \sum_y r(y)^2\le \exp(2t+o(X)).                \tag{3}
~~~

For $y\ne0$ put $`\mathfrak b=\{z\in\mathcal O_K:yz\in\mathcal O_K\}`$ and $`h(y)=\ln N\mathfrak b+\sum_\sigma\ln^+|\sigma y|`$. A possible denominator belongs to $\mathfrak b$ in radii $`R_{\sigma,m}/\max(1,|\sigma y|)`$. Its absolute norm is at least $N\mathfrak b$, and the same holds for nonzero differences. Hence $h(y)\le P$ for occupied ratios and

~~~math
                           r(y)\le 3^d e^{P-h(y)} .
~~~

Indeed after dividing by the radii the maximum-norm separation is at least $\exp((h(y)-P)/d)$. Pack disjoint balls of half this separation in real dimension $d$.

There are at most $\exp(2u+O(d\ln(2+u/d)))$ elements of height $h(y)\le u$. For $u>0$ count denominator ideals by $`e^{u+d}\zeta_K(1+d/u)\le e^{u+d}(1+u/d)^d`$ using the Euler product, with only the unit ideal at zero. For each ideal round the nonnegative log radii $`\ln^+|\sigma y|`$ up to integers. Their sum is at most $u-\ln N\mathfrak b+d$, so stars and bars costs $O(d\ln(2+u/d))$ in logs. In each box the nonzero differences have absolute norm at least $1/N\mathfrak b$ by membership in $\mathfrak b^{-1}$. The same packing gives at most $\exp(u+O(d))$ choices.

Sum the squared bound for $r$ in unit height intervals. The error is $O(d\ln(2+P/d)+\ln(2+P))=o(X)$ since $n=d^{1+o(1)}$. This proves (3). All ratio equalities agree after reduction by cross multiplication, since the log norm of any nonzero difference of the products is at most $2P+O(d)=o(n)$. Thus Cauchy–Schwarz gives the first line of (1).

## Counting simultaneous scales and centers

Put $`D_\sigma=\max(1,|\sigma\alpha|)^{n-m}`$. Partition the box for $B$ into pieces with differences in radii $`D_\sigma`$, by a rectangular grid in real and complex coordinates. The number of pieces is at most

~~~math
                 \exp(O(d))\prod_\sigma (R_{\sigma,n}/D_\sigma)
                                  =\exp(t+o(X)).
~~~

Subtract one point of a largest piece from all the others and adjoin one. This gives a set $F$ of nonzero integral scales in the radii $`D_\sigma`$ with $`|F|\ge\exp(S-t-o(X))`$. We may thin to $`\ln|F|=S-t+o(X)`$.

All possible centers $v=a-fu$ with $a\in B$, $u\in U$ and $f\in F$ lie in the box of radii $`2R_{\sigma,n}`$ since $`D_\sigma R_{\sigma,m}\le R_{\sigma,n}`$. Write $V$ for their set. Norm packing as in (3) gives $`|V|\le\exp(S+o(X))`$, and distinct centers remain distinct on reduction since $S=o(n)$. Likewise each scale and each $fu$ remains nonzero.

For $v\in V$ and $a,b\in B$ let $N(v,a,b)$ count $f\in F$ for which both $a-v,b-v$ belong to $fU$. For each fixed scale, summing $`|B\cap(v+fU)|`$ over centers gives $`|B||U|`$. Thus

~~~math
           \sum N\ge |F|\,|B|^2|U|^2/|V|
                                    \ge\exp(2S+t-o(X)).
~~~

To count repeated representations, fix $v$, the first scale $f$, and two ordered pairs $`(u_1,u_2),(u'_1,u'_2)`$ in $U^2$ of the same ratio. The first pair determines $a,b$, and the second scale must equal $`f u_1/u'_1`$. By (3),

~~~math
            \sum N^2\le |V|\,|F|\sum_y r(y)^2
                                    \le\exp(2S+t+o(X)).
~~~

Consequently at least $\exp(2S+t-o(X))$ distinct triples have $N>0$, and every one gives the required ratio after reduction. At most $\exp(S+o(X))$ centers occur and each accounts for at most $\exp(S+t+o(X))$ pairs by the upper bound. Discard centers with fewer than half the mean number of pairs. The remaining centers prove both assertions.
