# One undecided stride in the entire two-count test

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$, and $x$ a residue of multiplicative order at least $n$. For integers $q\ge1$ let $K_q$ be the number of distinct residues
~~~math
          \sum_{i=0}^{n-1} a_i x^{qi},\qquad 0\le a_i\le n^2,
                 \qquad a_i\in\mathbb Z .
~~~
Write $L=\ln K_1$ and $Q=\ln p$. We study the [two-count test](the-exact-stride-profile-and-its-abel-sum-in-a-prime-cycle.md)
~~~math
                          K_q\le K_1^{q-1}\qquad(q\ge2).                 \tag{1}
~~~
Only the range $31L<Q$ is needed for the unresolved uniform bound, since otherwise every $q\ge32$ passes. Suppose $31L<Q$ and $n\ge64$.

There is a nontorsion algebraic unit $\alpha$ whose minimal polynomial vanishes modulo $p$ at $x$. Write
~~~math
  d=\deg\alpha,\quad H=\ln M(\alpha),\quad
  e_q=d/\deg(\alpha^q),\quad D=L-nH,\quad
  E_-=d(2\ln n-1),\quad E_+=d(3\ln n+2).
~~~
The same unit works for every stride. We prove
~~~math
             E_-\le D\le E_+<2E_- ,
             \qquad
             \ln\frac{K_1^q}{K_q}\ge qD-E_+\quad(q\ge 1).              \tag{2}
~~~
In particular there is a strict saving $K_2<K_1^2$ already at $q=2$. Define one integer
~~~math
      b=\min\left\{\lfloor Q/L\rfloor+1,
                         \left\lceil\frac{L+E_-}{D}\right\rceil\right\}.
                                                                         \tag{3}
~~~
Then the outcome of (1) at every stride except possibly $b$ is as follows.

* For $2\le q<b$, (1) holds exactly when $e_q>1$.
* For every $q>b$, (1) holds.
* Even at $q=b$, a degree drop $e_q>1$ suffices.

In the first range the degree condition means that some two distinct conjugates of $\alpha$ have quotient a root of unity of order dividing $q$. In particular, if $m$ is the least such order, with $m=+\infty$ for no such pair, the first stride passing (1) is $m$ when $m\le b$ and otherwise is either $b$ or $b+1$. The threshold beyond which all strides pass is between $b$ and $b+1$ when there are no torsion quotients.

There is also a numerical bound for all the counts up to the first possible saturation, even if the strides grow with $n$. At every $1\le q\le Q/L$ the entire partition of the digit words is preserved under reduction from $\alpha^q$ to $x^q$, and
~~~math
                  qnH+E_-\le e_q\ln K_q\le qnH+E_+ .                  \tag{3a}
~~~
Consequently $e_q\ln K_q$ is strictly increasing in this interval whenever $nH>E_+-E_-$. This covers, in particular, $L/(d\ln n)\to\infty$.

The estimate leaves a uniform bound on $b$ open. Both $Q/L$ and $L/(d\ln n)$ may be large in the bounds proved here. The conclusion separates this obstruction from the individual degree drops at early strides.

## Retaining the dimension of the quotient

Let $\Lambda\subseteq\mathbb Z^n$ have rank $n-d$ and suppose each rank-$`j`$ sublattice has Euclidean covolume at least $t^j$. For any nonnegative integer $M$ with $M+1>tn^{3/2}$ we claim
~~~math
        \#(\{0,\ldots,M\}^n\bmod\Lambda)
              \ge t^{n-d}(M+1-tn^{3/2})^d .                            \tag{4}
~~~
In the span $V$ of $\Lambda$, the image of the ball of radius $tn^{3/2}/2$ has volume at least $t^{n-d}$ by the [ball estimate preceding (3)](the-exact-stride-profile-and-its-abel-sum-in-a-prime-cycle.md#an-exact-lower-bound-for-a-finite-sumset). The sum of this ball and a concentric ambient cube of side $M+1-tn^{3/2}$ fits inside a cube of side $M+1$. Above each point of the projection of the smaller cube onto $V^\perp$ we get a translate of that ball. Different projected points remain distinct modulo $\Lambda$. The projected volume of a unit cube is at least one, since the volume is the sum of the absolute maximal minors of the orthogonal projection in orthonormal coordinates, and their squares sum to one by Cauchy–Binet. See the [projected cube formula](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#counting-the-projected-cube). Integration over $V^\perp$ thus gives the right side of (4) as a lower bound for the quotient volume of the large cube. This volume equals the count in (4) by subdividing its translate $[0,M+1)^n$ into half-open unit cubes, whose images are disjoint or identical up to null sets.

For an algebraic unit $\beta$ of degree $a\le n$ with $h=\ln M(\beta)\le\ln 2$, take the lattice of integer relations on its first $n$ powers. It has rank $n-a$ by monic division and satisfies the hypothesis at $t=e^h$. Indeed a basis of any sublattice can be ordered by strictly increasing last nonzero positions using integral row operations. Each orthogonalized row is still divisible over the reals by the minimal polynomial of $\beta$ and has a nonzero integral leading coefficient. Its coefficient norm is at least $e^h$ by Jensen and Parseval. Multiply these lengths.

Write $K(\beta)$ for the count with the same width and digits as $K_1$, evaluating in the number field at $\beta$. At $M=n^2$ the estimate (4) yields
~~~math
             \ln K(\beta)\ge nh+a(2\ln n-1).                           \tag{5}
~~~
In fact $M+1-tn^{3/2}\ge 3n^2/4$ for $n\ge64$, and $\ln(3/4)-h\ge\ln(3/8)>-1$. This estimate is uniform even when the coefficients of the minimal polynomial are much larger than the digit alphabet.

## The same unit before the first possible saturation

Take the factor furnished by [the extraction leading to (10)](the-exact-stride-profile-and-its-abel-sum-in-a-prime-cycle.md#extracting-a-common-factor) using $q=32$ and $31L<Q$. This gives $H\le L/n$ and $d\le 2L/\ln n<n$. Hence
~~~math
                      nH+3d\ln n\le7L\lt Q .
~~~
Every test for equality of two digit words at $x$ is therefore the same as at $\alpha$. Indeed a difference has coefficient one-norm at most $n^3$. If its value at $\alpha$ is nonzero, the absolute norm of that value is at most $n^{3d}e^{nH}<p$. A zero after reduction would make that nonzero integer divisible by $p$. Thus (5) gives $D\ge E_-$.

For every $q$, $\ln M(\alpha^q)=qH/e_q$ since each conjugate of $\alpha^q$ comes from exactly $e_q$ conjugates of $\alpha$. The [packing bound (11)](the-exact-stride-profile-and-its-abel-sum-in-a-prime-cycle.md#counting-the-powered-word) gives
~~~math
              \ln K_q\le \frac{qnH+d\ln(1+2n^3)}{e_q}
                        \le\frac{q(L-D)+E_+}{e_q}.                     \tag{6}
~~~
At $q=1$ this implies $D\le E_+$. Since $\ln n>4$, we have $E_+<2E_-$. This proves (2). If $q\ge2$ and $e_q\ge2$, then (6) is strictly below $qL/2\le(q-1)L$, proving (1).

Suppose $2\le q\le Q/L$. The inequalities
~~~math
          \frac{qnH+3d\ln n}{e_q}\le qL-qD+3d\ln n\lt Q
~~~
hold since $qD\ge2E_->3d\ln n$. Thus the entire digit partition at $x^q$ agrees with that at $\alpha^q$, by the same norm test. Also $qH/e_q\le Q/n<\ln 2$, so (5) and (6) give (3a). The case $q=1$ follows from the initial transfer.

Now suppose $2\le q<b$ and $e_q=1$. By (3), $qL\le Q$ and $qD<L+E_-$. Therefore
~~~math
                \ln K_q\ge qnH+E_-=qL-qD+E_->(q-1)L.
~~~
This proves failure in exactly the claimed early cases.

Finally let $q\ge b+1$. If the first entry in (3) attains the minimum, then $(q-1)L\ge Q$, which proves (1). Otherwise $qD\ge L+E_-+D\ge L+2E_->L+E_+$, and (2) proves (1). This completes the classification.
