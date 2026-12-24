# Reciprocals in affine images of binary words

## One intersection in the prime cycle

Let $p$ be an $n$-bit prime and let $x$ have order at least $n$ in its multiplicative group. Write

~~~math
   A=\sum_{i=0}^{n-1}\{0,x^i\},\qquad N=|A|,\qquad
             S=\ln N,\qquad g=\frac{\ln p}{S}.
~~~

For any pole $c$ and any coefficients $`b,u_1,\ldots,u_r`$ in the prime field put

~~~math
   I_r(c,b,u)=
    \left|\left\{\frac1{y-c}:y\in A,\ y\ne c\right\}
              \cap (b+u_1 A+\cdots+u_r A)\right|.
~~~

Count distinct residues, allowing any number of representations on the right.

Use the [retained near-minima of vanishing rate](the-affine-minimum-at-logarithmic-precision.md#the-uniform-estimate). They supply a nontorsion algebraic unit $\alpha$ reducing to $x$ at a prime of $K=\mathbb Q(\alpha)$ above $p$. With $d=[K:\mathbb Q]$ and $H$ the log Mahler measure of $\alpha$, we use only

~~~math
      T=nH+d\ln n\sim S,\qquad d\ln n=o(S),\qquad
                 g\longrightarrow\infty,\qquad \ln g=o(\ln S).
~~~

The last condition follows from the [degree bound used for reciprocal coverage](covering-the-prime-cycle-by-reciprocals-alone.md#a-multiplication-table-inside-the-binary-set).

**Theorem.** Fix $0\lt\epsilon\lt1$. Uniformly in the coefficients and in integers $r\ge1$,

~~~math
  \boxed{\displaystyle
      \ln(1+I_r(c,b,u))\ll d\ln(2+S/d)+\frac{S\ln(2r)}{\ln S}=o(S)}
                                                                  \tag{1}
~~~

in either of the following ranges.

* Allow every $c$ if $4r^2\le(1-\epsilon)g$.
* Allow $c\in A-A$ if $2r\le(1-\epsilon)g$.

In particular one may replace the reciprocals by the image of $A$ under any non-affine invertible fractional linear map, omitting its pole, in the first range. Its constant and nonzero scale can be absorbed into $b,u$.

The [translated product estimate](../2026-12-16/products-after-arbitrary-translations-of-ordinary-binary-sums.md#lifting-all-the-incidence-relations) treats a single dilate by interpolating a conic. Here the right side can use many independent words. Interpolation gives one common denominator ideal for all the incidences. For a free pole it can live in an extension of degree as large as $r$. We count the necessary congruences back in $K$.

## A fixed number of words

At every dyadic bit length $n=2^j$ choose one input minimizing $N$. Uniform exponential binary growth is equivalent to the following assertion. There exists a fixed positive integer $r$ such that, at every sufficiently late chosen input, some $c,b,u$ satisfy

~~~math
              \boxed{\displaystyle
                I_r(c,b,u)\ge \exp\left(S\frac{\ln\ln S}{\ln S}\right).}
                                                                    \tag{2}
~~~

One can also insist on $c=0$, or increase the threshold to $N^\delta$ for any fixed $0\lt\delta\lt1$.

Indeed, for any $A$ choose $r=\lceil g\rceil+1$ and take $`b,u_1,\ldots,u_r`$ independently uniform. The values of the affine form at two distinct points of $A^r$ are independent uniform residues, by the two independent rows with leading coordinate one. For each target the number of hits has mean $N^r/p$ and variance at most its mean. The expected number of missed members of the reciprocal set at $c=0$ is at most $(N-1)p/N^r\lt1$. Thus some affine image covers the entire reciprocal set. Under uniform growth $g$ is bounded, so one fixed $r$ works by padding with zero coefficients.

Conversely, failure of growth gives [arbitrarily late retained minimizing inputs of vanishing rate](../2026-12-23/doubling-near-the-smallest-ordinary-binary-count.md#lifting-a-choice-near-the-minimum). There $S/d$ divided by $\ln S$ tends to infinity, so $d\ln(2+S/d)=o(S\ln\ln S/\ln S)$. For fixed $r$ the second term of (1) has the same little-oh bound. This contradicts (2).

In fact (2) would suffice even for $r=(\ln S)^{o(1)}$ satisfying $4r^2\le(1-\epsilon)g$ along every sequence with $g\to\infty$. For $c=0$ one may use $2r\le(1-\epsilon)g$ instead. Establishing the required intersection remains open.

## Interpolating the reciprocals

Lift each ordinary sum to its binary reading in $K$. At every embedding $\sigma$ its modulus is at most

~~~math
               W_\sigma=n\max(1,|\sigma\alpha|)^n,\qquad
                        \sum_\sigma\ln W_\sigma=T ,
~~~

counting conjugate embeddings separately. The lifts agree on all representations since the absolute norm of a nonzero difference is at most $2^d e^T\lt p$.

For each incidence choose one row $`Y_y=(1,a_1,\ldots,a_r)`$ with $`a_i\in A`$ representing $1/(y-c)$ under the affine form. Take $q\le r+1$ independent rows spanning these rows modulo $p$, indexed by $`y_1,\ldots,y_q`$. We may assume there are more than $q$ incidences, since otherwise (1) follows at once. Choose $q$ columns giving a nonzero minor and including the first column, which is nonzero and can be extended to a basis.

Write $D$ for this determinant on the lifted rows and $`D_j(y)`$ for its version with row $j$ replaced by $`Y_y`$. Then $`\sum_j D_j(y)=D`$ by expansion in the selected columns, using the coordinate one. In the prime field we have

~~~math
                  \frac D{y-c}=\sum_{j=1}^q\frac{D_j(y)}{y_j-c} .
~~~

In particular all the polynomials

~~~math
    f_y(Z)=D\prod_{j=1}^q(y_j-Z)
          -(y-Z)\sum_{j=1}^qD_j(y)\prod_{i\ne j}(y_i-Z)
                                                                  \tag{3}
~~~

vanish at $c$ on reduction. Their degrees are at most $q-1\le r$. For every nonbasis incidence the value at $Z=y$ is nonzero even on reduction. At each embedding the coefficient one-norm is bounded by

~~~math
             B_\sigma=(q+1)!\,2^q W_\sigma^{2q-1}.
~~~

Indeed the determinants use one constant column. Put $`L=\sum_\sigma\ln B_\sigma`$, so $L\le(2r+1)T+O(dr\ln(2r))$.

If $c\in A-A$, lift it to the corresponding difference $\zeta\in K$. Evaluating the products in (3) directly, the bound on $`|f_y(\zeta)|`$ at $\sigma$ is $`(q+1)!\,3^q W_\sigma^{2q-1}`$. The resulting log norm bound is less than $\ln p$ in the second range of (1). Indeed $T\sim S$, $d\ln(2r)=o(S)$ and $g\to\infty$. All (3) therefore vanish at this same $\zeta$.

## Lifting a free pole

In the first range $2rL\lt \ln p$ eventually. We detail the [common root argument](ordinary-integer-relations-at-every-translated-center.md#lifting-one-common-center) since the coefficients now include determinants. The degrees of the nonzero polynomials are preserved on reduction by the norm bound. Let $m\le r$ be their maximum degree, positive since they vanish at $c$ modulo $p$. Form the matrix of coefficients of all $`Z^j f_y`$ for $0\le j\lt m$ in degrees below $2m$. Hadamard's inequality bounds the log absolute norm of each nonzero minor by $2mL\lt \ln p$. The rank is unchanged.

Over either field this rank is $2m$ minus the degree of the common monic gcd. In fact the shifts of one degree-$`m`$ polynomial span its multiples in degrees below $2m$. Modulo that polynomial the remaining rows span the ideal generated by the other polynomials, since all multipliers can be reduced to degrees below $m$. The gcd over $K$ is integral at the chosen prime because it divides a polynomial with unit leading coefficient there. Its reduction divides all the reduced polynomials and has the full gcd degree. Hence a root $\zeta$ of the gcd reduces to $c$ at a place above the chosen prime, by factoring the monic gcd in a splitting field.

In both ranges use $F=K(\zeta)$ and $e=[F:K]\le r$. For each incidence $y-\zeta$ is nonzero, as it remains nonzero on reduction. In $F$ we now have

~~~math
                  \frac D{y-\zeta}=
                  \sum_{j=1}^q\frac{D_j(y)}{y_j-\zeta}.             \tag{4}
~~~

## A common ideal

Write $`\mathfrak a_y`$ for the numerator ideal of $y-\zeta$ in the maximal order of $F$, with exponents $`\max(0,v_{\mathfrak q}(y-\zeta))`$ at prime ideals $\mathfrak q$. Equation (4) and integrality of the minors give

~~~math
           \mathfrak a_y\mid\mathfrak M:=(D)
                               \prod_{j=1}^q\mathfrak a_{y_j},
              \qquad \ln\mathrm N\mathfrak M\ll r^3 T .             \tag{5}
~~~

Here $\mathrm N$ denotes absolute ideal norm. For the size bound, take the leading coefficient $a$ of one degree-$`m`$ polynomial in the free-pole case. Then $a\zeta$ is integral and at each $\tau$ extending $\sigma$ the root bound gives $`|\tau(a\zeta)|\le2B_\sigma`$. For an ordinary difference take $a=1$ and use $`|\sigma\zeta|\le2W_\sigma`$. Thus $a(y-\zeta)$ is integral with log absolute norm $O(erT)$ and its principal ideal is divisible by $`\mathfrak a_y`$. The determinant $D$ has log absolute norm $O(erT)$ as well. This proves (5).

## Recording congruences in the original field

We encode a single incident $y$ with (5) fixed. For a prime $\mathfrak p$ of $K$ put

~~~math
 t_{\mathfrak p}(y)=
    \max_{\mathfrak q\mid\mathfrak p}
       \left\lceil\frac{v_{\mathfrak q}(\mathfrak a_y)}
                          {e(\mathfrak q/\mathfrak p)}\right\rceil,
         \qquad A_y=\frac1e\ln\mathrm N\mathfrak a_y ,
~~~

where $e(\mathfrak q/\mathfrak p)$ is the ramification index. The sum of ramification index times residue degree above each base prime is $e$, so

~~~math
              \sum_{\mathfrak p}t_{\mathfrak p}(y)
                                   \ln\mathrm N\mathfrak p\ge A_y .
~~~

Record primes with positive exponents, their exponents and one witnessing $\mathfrak q$ each. Stop once the recorded sum $M$ reaches $T$, or when the list is exhausted. Thus $`M\ge\min(T,A_y)`$. Two entries with the same record have difference in $K$ divisible by every recorded $`\mathfrak p^{t_{\mathfrak p}}`$. Indeed both valuations upstairs at the common witness are strictly greater than $`(t_{\mathfrak p}-1)e(\mathfrak q/\mathfrak p)`$.

The [small-prime estimate](../2026-12-16/products-after-arbitrary-translations-of-ordinary-binary-sums.md#small-prime-ideals-in-the-field-generated-by-a-unit) gives $O(d+T^{3/4})$ base primes of norm at most $T^{1/4}$. Use it when $d\ge\sqrt T$ and otherwise count at most $d$ primes over each rational prime. By (5) the exponents on all these primes have sum $O(r^3 T)$, since each is at most the sum of the exponents above it. There are at most $e$ witnesses per prime. Counting nonnegative integer vectors by stars and bars costs

~~~math
             O\big(d\ln(2+T/d)+d\ln(2r)+T^{3/4}\ln T\big)
~~~

in logarithms, including the witnesses.

The larger base primes lie below the support of $\mathfrak M$, so their pool has size $O(r^3 T/\ln T)$. Before the last recorded prime we use at most $4T/\ln T$ occurrences including multiplicities. Choosing this multiset costs $O(T\ln(2r)/\ln T)$ by the binomial bound, and specifying the witnesses fits the same estimate. The possible last prime and its whole exponent cost $O(\ln T)$ more.

For each $\sigma$ also record a minimizing extension $\tau$ and the integer part of the logarithm of

~~~math
        R_\sigma(y)=\min\big(W_\sigma,\min_{\tau\mid\sigma}
                                          |\tau(y-\zeta)|\big).
~~~

The sum over $\tau$ of the absolute values of the embedding logs of $y-\zeta$ is $O(erT)$. Indeed both $a$ and $a(y-\zeta)$ are nonzero integral elements with positive log parts summing to $O(erT)$ by the bounds used in (5), so their negative parts obey the same bound. The floors of $`\ln R_\sigma(y)`$ therefore have sum of absolute values $O(erT+d)$. Recording their signs, magnitudes and the chosen extensions costs $O(d\ln(2+T/d)+d\ln(2r))$ by the same binomial estimate. The product formula gives

~~~math
      \sum_\sigma\ln R_\sigma(y)
          \le\min\left(T,\frac1e\ln|\mathrm N_{F/\mathbb Q}(y-\zeta)|\right)
          \le\min(T,A_y)\le M.
~~~

Fix one entry in a record class. At each embedding all pairwise differences in the class are bounded by $2\mathrm e$ times its radius $`R_\sigma(y)`$. Indeed the common minimizing extension gives this bound when the other radii in the same bin are below $`W_\sigma`$. If one reaches $`W_\sigma`$, use the original bound on both entries. After division by these radii the points have bounded diameter in the maximum norm. Their mutual distances are at least one because every nonzero difference in $K$ has absolute norm at least $\exp M$. Packing in real dimension $d$ costs $O(d)$ in logarithms. Since $d=o(T/\ln T)$ and $T\sim S$, adding the record costs proves (1).
