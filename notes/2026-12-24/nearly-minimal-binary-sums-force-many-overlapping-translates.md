# Nearly minimal binary sums force many overlapping translates

## A boundary estimate at each length

Take a nontorsion algebraic unit $\beta$ of sufficiently small positive log measure $H$. For a finite set $A$ of integer positions let $C(A)$ be the collision probability of the sum of a uniform subset of the powers there. The conclusions also apply in any reduction preserving the binary equalities on the set in question. For $`m=|A|>0`$ put

~~~math
        \mathcal E(H)=\sqrt H\,e^{-\pi^2/(8H)},\qquad
        D_A=-\ln C(A)-mH+C_0 m\mathcal E(H)
~~~

with a sufficiently large absolute constant $`C_0`$. There is a **common** probability law $\nu$ on positive integer shifts depending only on $\beta$ with

~~~math
      \boxed{\displaystyle
         \|\nu\|_\infty\ll H,\qquad
         H\sum_{j\ge1}\nu(j)\,|A\mathbin\triangle(A+j)|\ll D_A .}    \tag{1}
~~~

In particular $`D_A\ge0`$. Any upper bound on the Shannon entropy or log number of sums can replace $-\ln C(A)$ on the right. The comparison is uniform in the degree, the length and the positions.

**Packing consequence.** Let $A$ range through a family of $m$-subsets of $[0,n)$ with $`D_A\le D`$. Fix $`0<v<1`$ and suppose $`|A\cap A'|\le v m`$ for distinct members. Provided $`D\le c_v mH`$ for a sufficiently small constant $`c_v>0`$, its cardinality $N$ satisfies

~~~math
                      \boxed{\ln N\ll_v D\ln(n/m).}                 \tag{2}
~~~

In particular the entropy budget in this estimate is the excess above $mH$, with an exponentially small allowance per position. For a set with a small excess, (1) also gives many shifts with unusually large overlaps. The shifts can be chosen in common for an entire family in the sense of averages.

## From the projection to the collision probability

Use the [normalized projection coefficients](predicting-the-positions-of-a-small-binary-sumset-in-reverse-order.md#coefficients-for-the-prime-cycle) for all nonnegative offsets,

~~~math
         u_0=1,\quad |u_j|\le1,\qquad
            W=\sum_{j\ge1}u_j^2=\frac1{e^{2H}-1}.
~~~

For $i\in A$ put $`Z_i=\sum_{j\ge1:i+j\in A}u_j^2`$. Order the integral power-basis columns of the chosen powers by decreasing exponent. Negative powers are integral in this basis by the unit condition. In the [truncated Gaussian estimate (1)–(2)](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#a-bound-for-every-ordering-of-an-integer-list), the determinant increment at $i$ is at least

~~~math
                        \tfrac12\ln(1+1/Z_i).
~~~

Indeed there is a real linear functional on the power-basis vectors that takes value one on $\beta^i$ and $`u_j`$ on $\beta^{i+j}$ for $j\ge1$. Use the linear combination of real and imaginary parts of contracting embeddings giving $`u_j`$, after division by $\beta^i$. The sum of squares of this functional on the earlier columns of the ordering is $`Z_i`$. The minimum such sum is zero at a rank increase and otherwise the reciprocal of the quadratic form inside that determinant increment. Use the infinite increment at zero.

With $c=\pi^2$, define

~~~math
  J(s)=\int_{-1/2}^{1/2}e^{-s x^2}\,dx,\qquad
  F(t)=\ln\frac{J(ct)}{J(c(t+1))}.
~~~

The collision estimate gives $`-\ln C(A)\ge\sum_{i\in A} F(Z_i)`$. The function $F$ is decreasing by log convexity of $J$. We have

~~~math
  F(W)\ge H-O(\mathcal E(H)),\qquad
  F(t)-F(W)\gg (W-t)/W^2\quad(0\le t\le W).
~~~

The first estimate is the [Gaussian truncation error](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#how-much-the-truncation-costs). For the second, $-F'(t)$ is $c^2$ times the integral from $t$ to $t+1$ of the variance of $x^2$ under density proportional to $e^{-cs x^2}$ on the indicated interval. This variance is $\gg(1+s)^{-2}$ by scaling, since after scaling by $\sqrt{1+s}$ the two fixed regions $`|x|\le1/10`$ and $`1/4\le |x|\le1/3`$ each have uniformly positive probability. Finally put $`\nu(j)=u_j^2/W`$ for $j>0$. Summing the second bound and using

~~~math
      \sum_{i\in A}(W-Z_i)
         =\tfrac W2\sum_{j\ge1}\nu(j)|A\mathbin\triangle(A+j)|
~~~

proves (1).

## Recovering the set from few of its positions

It suffices to consider $N\ge2$, so $n/m\ge 2-v$. Work with the uniform law on the family. By (1) and Markov, a set $P$ of at least $`c_1/H`$ distinct positive shifts satisfies

~~~math
       \mathbb E_A |A\mathbin\triangle(A+j)|\le C_1D/H
                         \quad(j\in P).
~~~

Indeed at least half the shift mass satisfies this bound. Take a finite such set. Fix a sufficiently small constant $\delta>0$ depending only on $v$. We have $D>0$ by (1), since no nonempty finite set is invariant under a positive shift. Choose $`c_v`$ small enough that $`k=\lfloor\delta m H/(C_1 D)\rfloor\ge1`$. Each shift in the sum of $k$ copies of $P$ has mean symmetric difference at most $\delta m$ by the triangle inequality. Write $Q=kP$ for this sumset. Addition on the integer line gives

~~~math
              |Q|\ge1+k(|P|-1)\gg_\delta m/D .
~~~

For these same shifts $`\sum_{j\in Q}|A\cap(A+j)|\le m^2`$, so $`|Q|\le m/(1-\delta/2)`$ on averaging. In particular $`D\gg_\delta1`$.

Take $`r=\lceil m/(\delta |Q|)\rceil=O_\delta(D)`$. For each $A$ draw $r$ independent uniform positions $`X_1,\ldots,X_r`$ in $A$. Form the function on $\mathbb Z$

~~~math
                  G(i)=\frac{m}{r|Q|}\sum_{\ell=1}^r
                                1_Q(i-X_\ell).
~~~

Its conditional mean $`g_A`$ is the average of the translates $`1_{A+j}`$ over $j\in Q$. Jensen gives $`\mathbb E_A\|g_A-1_A\|_2^2\le\delta m`$ using the ordinary counting norm. Also $`\mathbb E[\|G-g_A\|_2^2\mid A]\le m^2/(r|Q|)\le\delta m`$ by independence. Thresholding $G$ at $1/2$ therefore gives mean symmetric difference at most $8\delta m$. Take $`16\delta<1-v`$. With probability at least $1/2$ the result determines $A$ uniquely by nearest neighbor, since distinct members differ at $2(1-v)m$ or more sites.

The decoder is common to all members. Among the $N m^r$ equiprobable input pairs consisting of a member and an ordered sample from it, at most $n^r$ can be decoded correctly. Hence $N\le2(n/m)^r$, proving (2) in the claimed range.

## One set or a separated family in the original prime

Use the original minimizing pair $(p,x)$ at bit length $n$ on the [retained bands](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands) under failure of uniform growth. Let $s$ be the minimum log binary count per position and put $L=\ln(1/s)$. Take $m=\lfloor n/2\rfloor$. We may use either

~~~math
            y=x,\quad\text{or}\quad
            y=x^r\quad\text{with }r\text{ prime},\quad
                   1/(sL^{100})\le r\le 2/(sL^{100}).
~~~

Call an $m$-set $A\subset[0,n)$ admissible when its binary sums at $y$ satisfy

~~~math
          C(A)\ge \frac{1}{|\sum_{i=0}^{m-1}\{0,y^i\}|}.
~~~

In particular every $m$-set with at most as many sums as the initial $m$ positions qualifies. Then, writing $`h_y=n^{-1}\ln|\sum_{i<n}\{0,y^i\}|`$,

~~~math
 \boxed{\begin{aligned}
       \min_{1\le j\lt n}|A\mathbin\triangle(A+j)|
                   &\ll n s^{13/12}/(L h_y),
       \\ \ln N&\ll_v n s^{13/12}/L.
 \end{aligned}}                                                       \tag{3}
~~~

Here $N$ counts any family of admissible sets with pairwise intersection at most $vm$ for fixed $`0<v<1`$. All shifts of index sets are on the integer line without wraparound.

Indeed the [lift and prime-stride calculation](exponential-accuracy-for-predicting-a-bit-of-a-binary-sum.md#a-test-in-the-prime-cycle-involving-only-the-first-bit) supplies an algebraic unit with the same binary equalities, log measure $H\sim s$ or $H\asymp L^{-100}$ respectively and degree $d$ with $d\ln(6n)\ll n s^{13/12}/L$. Thus $\mathcal E(H)=o(s^{13/12}/L)$. The embedding box bounds the log count on the interval by $mH+d\ln(6n)$. Applying the same bound at $n$ and (1) to the full list gives $`h_y\sim H`$. We can take $D=O(ns^{13/12}/L)=o(mH)$ in (1)–(2), proving (3). A shift giving the first bound must be smaller than $n$ since otherwise the symmetric difference is $2m$.

In fact for every fixed $\delta>0$, each admissible set has at least $`c_\delta L s^{-13/12}`$ distinct positive shifts $`j<n`$ with $`|A\mathbin\triangle(A+j)|\le\delta m`$. Use the sumset of shifts in the proof of (2) for the one-member family, decreasing $\delta$ below one if necessary.

As in the [dyadic test](the-number-of-small-binary-sumsets-below-the-growth-scale.md#a-sufficient-inequality-entirely-in-the-prime-cycle), seek a set of indices of divergent reciprocal sum. At bit length $n=2^l$ for each sufficiently large such index $l$, allow either the usual fixed positive lower bound on $s$ or a choice of one minimizing pair and permitted $y$ exhibiting one of the following.

* One admissible $A$ has **every** positive shift differing on at least $`n s^{25/24}/h_y`$ sites.
* At least $\exp(n s^{25/24})$ admissible sets have pairwise intersection at most $3m/4$.

Either assertion on its own would suffice for uniform growth since $s^{25/24}/s^{13/12}\to\infty$ under failure and the omitted indices have finite reciprocal sum. With $y=x$ the first target is simply $n s^{1/24}$. The finite constructions remain open.

## A smaller threshold on average over widths

There is a stronger test if one can exhibit a set at many widths. For each $j$ take $n=2^j$. Minimize the log binary count per position $s$ over $n$-bit primes and multipliers of order at least $n$ as above, and set $L=\ln(1/s)$. Form $`R_j`$ as the maximum over the minimizing pairs and the allowed $y$ of the following three nonnegative quantities.

* Take the maximum over admissible $A$ of $`h_y\min_{1\le k<n}|A\mathbin\triangle(A+k)|/n`$.
* Use $(\ln N)/n$ for the largest family in (3) with $v=3/4$.
* For the prime strides only, take the least squared error in predicting the conditional mean of the first sign by a polynomial of degree at most $2\lceil L/\ln L\rceil$ constant on the fibers, as in the [first-bit test](exponential-accuracy-for-predicting-a-bit-of-a-binary-sum.md#a-test-in-the-prime-cycle-involving-only-the-first-bit).

When $L\le 2$, use just $y=x$ and the first two quantities. These tests involve only the finite binary partitions at the chosen prime. Set

~~~math
             b_j=\min\left(1,\frac{\sqrt L\,R_j}{s^{4/3}}\right).
~~~

**Claim.** Under failure of uniform exponential growth,

~~~math
 \boxed{\displaystyle
     \sum_{j\le J}\frac{b_j}j=o(\ln J),\qquad
     \lim_{t\uparrow1}
          \frac{\sum_{j\ge1}b_j t^j/j}{\ln(1/(1-t))}=0.}             \tag{4}
~~~

In particular, using only $y=x$, it would suffice on a set of indices of positive upper logarithmic density to find a single admissible set all of whose positive shifts differ on at least

~~~math
                          \frac{n s^{1/3}}{\sqrt L}
~~~

sites. Indeed $`h_x=s`$ so such a set makes $`b_j=1`$. As before, the alternative $`s\ge s_0`$ for fixed $`s_0>0`$ may be allowed on the same indices, since under failure these indices have finite reciprocal sum. Alternatively a positive upper limit in the Abel test would suffice. The lower bounds are open.

**Proof.** In the [degree estimate (4)](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands) keep the actual drop. Write $`\sigma_j`$ for the algebraic minimum at width $2^j$, $`\ell_j=\ln(1/\sigma_j)`$ and $`z_j=1-\sigma_{j+a}/\sigma_j`$ for the fixed integer $a$ in that estimate. Off a set of indices of finite reciprocal sum, $`s\sim\sigma_j`$ and

~~~math
        \frac{d\ln(6n)}n \ll s^{4/3}\frac{j z_j}{L}.
~~~

The truncation error for both kinds of multipliers is $O(s^2)$, as is the polynomial approximation term at the specified prime strides. Thus the proofs of (3) and of the first-bit test give

~~~math
           R_j\ll s^{4/3} jz_j/L+s^2,\qquad
           b_j/j\ll z_j/\sqrt{\ell_j}+\sqrt L\,s^{2/3}/j .
~~~

The last term sums to $o(\ln J)$ since $s\to0$ on these indices. For the first term use $`z_j\le\ell_{j+a}-\ell_j`$ and $`\ell_{j+a}/\ell_j\to1`$ on the retained indices since there $`z_j\le\sigma_j^{33/100}`$. Therefore

~~~math
 \sum_{\substack{j\le J\\j\ {\rm retained}}}
             \frac{z_j}{\sqrt{\ell_j}}
     \ll\sum_{j\le J}(\sqrt{\ell_{j+a}}-\sqrt{\ell_j})
     \ll_a \sqrt{\ln J},
~~~

omitting a fixed initial segment and using eventual monotonicity and $`\sigma_j\gg(\ln j/j)^3`$ from the same estimate. This proves the first part of (4). For the second put $J=\lfloor1/(1-t)\rfloor$. The numerator through $J$ is bounded by the first sum in (4), and the remaining tail is at most $t^{J+1}/((J+1)(1-t))\le1$.

The same proof allows $L^{1-\eta}$ in place of $\sqrt L$ in $`b_j`$ for any fixed $`0<\eta<1`$. The telescoping sum then costs $`O_\eta((\ln J)^\eta)`$ by using $`\ell_j^\eta`$.
