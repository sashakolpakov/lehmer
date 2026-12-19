# Selecting an irreducible polynomial at the original prime width

We select decreases bounded above and below on a relative scale. This gives one irreducible polynomial for the entire nontorsion part of the relation lattice, even if the rate tends to zero arbitrarily slowly. On these widths we can count the enlarged digit sets with their actual dimension and an error independent of the alphabet up to polynomial size.

## The conclusion at one prime

Write $n=2^j$. Minimize the size of $B$, the set of ordinary binary sums on the first $n$ powers of $x$ starting at one, over primes $p$ of bit length exactly $n$ and multipliers $x$ of order at least $n$. Put

~~~math
 C=B+x^n\cdot B,\qquad S=\ln|B|,\qquad \rho=S/n,\qquad
 T=\ln(1/\rho),\qquad Q=2S-\ln|C|.
~~~

Here a dot means scalar multiplication and $LC$ means the sum of $L$ copies.

**Theorem.** Suppose uniform exponential growth fails. There are infinitely many indices $j$ along which $\rho\to0$ and, for **every** minimizing pair,

~~~math
       \max\left(\frac{S}{j(\ln j)^2},\frac{n(\ln j)^3}{j^4}\right)
                   \ll Q\ll S/j .                                     \tag{1}
~~~

There is a nontorsion algebraic unit $\alpha$ reducing to $x$ at which the width-$`n`$ log count equals $S$. Its minimal polynomial $P$ of degree $d$ is the whole nontorsion part of the full gcd at threshold $\ln\sqrt2$, with multiplicity one. Write $H=\ln M(P)$ and $X=S-nH$. Then

~~~math
 \boxed{\displaystyle
     X=(1+o(1))Q,\qquad
     d\ll Q\,\rho^{1/3}/T,\qquad
     d\ln n=o(S).}                                                    \tag{2}
~~~

For each fixed $A\ge1$ all polynomial equalities of degree at most $An$ and coefficient one-norm at most $n^A$ hold at $\alpha$ exactly when they hold at $x$. The least degree of a nonzero binary difference vanishing at $x$ need not be assumed equal to $d$.

For $1\le L\le n^A$ we have, uniformly,

~~~math
 \boxed{\begin{aligned}
     \ln |LB|&=S+d\ln L+o(Q),
     \\ \ln |LC|&=2S-Q+d\ln L+o(Q).
 \end{aligned}}                                                       \tag{3}
~~~

In particular the dimension can be read with relative error $o(1)$ from the change in either log count between $L=1$ and $L=n$.

## A relative upper cutoff on a substantial decrease

Use the native dyadic rates $s_i$ from the [selection argument at the original width](how-often-a-product-fits-in-a-longer-word-at-the-original-prime-width.md#selecting-a-decrease-with-control-of-its-entire-future), and write $d_i=s_i-s_{i+1}$, $a_i=d_i/s_i$. The notation $d_i$ in this section denotes a rate decrease. The facts we need are

~~~math
     s_i\downarrow0,\qquad s_i\gg(\ln i/i)^3,\qquad
     d_{i+1}\ge c_0 d_i,\qquad
     \sum_{i=i_0}^{J} a_i\le \ln(s_{i_0}/s_{J+1})\le3\ln J+O(1)
~~~

for fixed sufficiently large $i_0$ and an absolute $0<c_0<1$. The last bound is the reason to work with relative decreases.

There are infinitely many $i$ satisfying

~~~math
 \begin{aligned}
 d_i&\ge l_i=\max\left\{\frac{s_i}{i(\ln i)^2},
                        c_1\frac{(\ln i)^3}{i^4}\right\},
      &i a_i&\le C_0,\qquad d_{i+t}\le t d_i\quad(t\ge1) .
 \end{aligned} \tag{4}
~~~

Choose $c_1$ small enough that $\sum_{k\ge i}l_k\le s_i/2$ eventually as in the cited selection argument, and take $C_0>4/c_0$. Suppose (4) fails at all sufficiently late indices. Start at such an index with $d_i\ge l_i$, which exists by summing the decreases. At a visited index do the following.

* If $i a_i>C_0$, advance by one. Then $d_{i+1}\ge c_0 C_0 s_i/i\ge l_{i+1}$ for sufficiently small $c_1$ by the degree bound on $s_i$.
* Otherwise jump to an $i+t$ with $d_{i+t}>t d_i$. This preserves the lower threshold by monotonicity of $l_i$.

The first kind of step must occur since repeated jumps of the second kind would keep $d_i$ bounded away from zero. After that first unit step, $i a_i\ge c_0 C_0$ at every visited index. Accordingly each subsequent step of either kind satisfies

~~~math
                  a_{i+t}\ge c_0 C_0\,t/i
                           \ge c_0 C_0\ln((i+t)/i).
~~~

Sum over the distinct endpoints through a visited index $J$. The logarithms telescope and contradict the upper bound $3\ln J+O(1)$, proving (4).


## One nontorsion factor

Take $j=i+1$ in (4). Then $s_i/s_j=1+O(1/j)$ and $s_j-s_{j+A}=O_A(s_j/j)$ for every fixed positive integer $A$. The argument for [using the actual bit length](how-often-a-product-fits-in-a-longer-word-at-the-original-prime-width.md#using-the-actual-bit-length) gives $\rho=s_j$, the stated lift at every minimizing pair, and

~~~math
                  n d_i\ll Q\le 2n d_{i+1}\le 2n d_i .
~~~

This proves (1). The rate at $4n$ is within a factor $1+O(1/j)$ of that at $n$, using the minima for the lower bound and concatenation for the upper bound.

Let $F$ be the full gcd at the native word and temporarily put $X_0=S-n\ln M(F)$. The [two-block bound (3) at nearby rates](the-same-excess-at-the-previous-width-and-the-cost-of-changing-minimizers.md#the-same-excess-at-the-previous-width-and-the-cost-of-changing-minimizers) gives $X_0=(1+o(1))Q$. Every nontorsion irreducible factor of $F$ has degree

~~~math
               e\ll X_0\,\rho^{1/3}/T
~~~

by the [shorter-width determinant bound (6)](long-blocks-and-all-prime-strides-outside-sparse-drop-windows.md#every-factor-is-charged-to-the-short-excess), using the full gcd as in [the factor argument](abelian-subfields-and-the-relations-at-all-later-powers.md#all-exponents-at-the-lower-rate-scale). Thus $e\ln(2n)\ll S\rho^{1/3}/T=o(S)$ by (1).

If $\beta$ is any root of such a factor, its native binary log count in width $n$ is at least $S$ by minimality and at most $n\ln M(\beta)+e\ln(2n)$ by [embedding and packing](a-binary-count-at-the-first-doubling-of-the-relation-length.md#why-the-length-in-the-test-is-exact). Thus each such log measure is at least $(1-o(1))\rho$. Their sum with multiplicities is at most $\rho$. The minimal polynomial of $\alpha$ is one of the factors, so it is the only one and occurs once. We have $X=X_0$, proving (2).

For the stronger lifting assertion, any polynomial in the indicated range that is nonzero at $\alpha$ has log absolute norm at most $A d\ln n+AnH=O_A(S)=o(\ln p)$. A zero reduction would force divisibility by $p$. Conversely all equalities at $\alpha$ reduce. Increasing $A$ by a fixed amount allows differences and any bounded number of products of such polynomials.


## Volumes at both widths

Use the power basis of $O=\mathbb Z[\alpha]$ and let $\mathcal Z_w$ be the image of the centered unit cube on the first $w$ powers. Equip the real space of $O$ with the [Lewis norm](lifting-masks-at-the-actual-log-support.md#a-metric-for-the-entire-word) at width $w$ and denote minus log covolume of $O$ by $D_w$. We claim that, uniformly for $n\le w\le 2n+2d$,

~~~math
             D_w=\ln\mathop{\mathrm{vol}}\mathcal Z_w+O(d)
                    =wH+X+o(Q) .                                     \tag{5}
~~~

Volumes of zonotopes use Lebesgue measure giving the power basis covolume one. The first equality is [the Lewis volume comparison (5)](all-ideals-at-a-single-slow-binary-word.md#volume-after-identifying-native-readings). At $w=n$, $D_n\le(n-d)H+X+o(X)$ by [the bound (7) after removing the cyclotomic factors](lifting-masks-at-the-actual-log-support.md#a-metric-for-the-entire-word). Conversely thicken the distinct binary points by the centered half-open power basis cell. This puts disjoint cells in a translate of $2\mathcal Z_n$, giving $D_n\ge S-O(d)$.

For the upper bound at later widths the same volume proof bounds $`\ln\mathop{\mathrm{vol}}\mathcal Z_w`$ by

~~~math
        (w-d)H+E_P(w-d)+U_w(P)
                 +O(d(1+H+\ln(1+E_P(w-d)/d))) .
~~~

Here $E_P(k)$ is the log shift volume at $k$ shifts minus $kH$, and $U_w(P)$ is the radial term of [formula (4)](lifting-masks-at-the-actual-log-support.md#estimates-from-the-minimum). We have $E_P(n)+U_n(P)=X+o(X)$. Also $U_w(P)-U_n(P)=O(d)$, and
$E_P(w-d)\le E_P(n)+o(X)$ by [the shift-width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error), since $w/n$ is bounded, $d=o(X)$ and $n/d\to\infty$. These prove the upper bound in (5).

For the lower bound both the identity and multiplication by $\alpha^{w-n}$ contract from $n$ to $w$. On the invariant real space associated to the expanding embeddings the latter map has absolute determinant $\exp((w-n)H)$ in any one metric. Thus the identity between the metrics shrinks volume on that space by at least that factor. The induced identity on the quotient contracts as well. Multiplying gives $D_w-D_n\ge(w-n)H$, proving (5).

## Extra digits

For $w=n,2n$, let $A_w$ be the native binary set. Thickening the integral points of $LA_w$ by one power basis cell gives
$`\ln|LA_w|\le\ln\mathop{\mathrm{vol}}\mathcal Z_w+d\ln(L+1)`$. Conversely, take $q=\lfloor(L+1)/2\rfloor$. Multiply any native binary sum by $q$ and insert arbitrary digits below $q$ in the first $d$ sites. Reduction modulo $qO$ recovers those digits, and then the original reading is determined. The output digits are at most $2q-1\le L$. Hence

~~~math
                 \ln|LA_w|\ge\ln|A_w|+d\ln q .
~~~

Use $d=o(Q)$, (5), $S=nH+X$ and $2S-Q=2nH+X+o(Q)$. Lifting transfers the result to the prime for $L\le n^A$, proving (3).

Finally $Q\ll d\ln(2n)$ by the embedding upper bound applied to $\alpha$ and (2). Thus the error in (3) is $o(d\ln n)$ and the two dimension readings asserted after (3) follow. These conclusions impose no assumption on how close the rate is to the current lower bound in terms of degree.
